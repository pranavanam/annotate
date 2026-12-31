"""Ingest the ClinVar GRCh38 VCF into a Parquet bundle.

Keeps germline classification, review status and star rating, and the somatic
fields ClinVar added in 2024: oncogenicity (ONC*) and somatic clinical
impact (SCI*).
"""
from __future__ import annotations

from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..normalize import is_canonical, normalize
from ..registry import load_registry
from ..vcf import header_meta, read_vcf

STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
}

SCHEMA = pa.schema(
    [
        ("chrom", pa.string()),
        ("pos", pa.int32()),
        ("ref", pa.string()),
        ("alt", pa.string()),
        ("variation_id", pa.string()),
        ("allele_id", pa.string()),
        ("gene", pa.string()),
        ("clnsig", pa.string()),
        ("clnsigconf", pa.string()),
        ("review_status", pa.string()),
        ("stars", pa.int8()),
        ("condition", pa.string()),
        ("consequence", pa.string()),
        ("hgvs_g", pa.string()),
        ("origin", pa.string()),
        ("oncogenicity", pa.string()),
        ("onc_review_status", pa.string()),
        ("somatic_impact", pa.string()),
        ("sci_review_status", pa.string()),
    ]
)


def stars_for(review_status: str | None) -> int:
    return STARS.get(review_status or "", 0)


def _row(rec) -> dict | None:
    if not is_canonical(rec.chrom):
        return None
    chrom, pos, ref, alt = normalize(rec.chrom, rec.pos, rec.ref, rec.alt)
    i = rec.info
    gene = i.get("GENEINFO")
    if gene:
        gene = "|".join(g.split(":")[0] for g in gene.split("|"))
    mc = i.get("MC")
    if mc:
        mc = "|".join(sorted({m.split("|", 1)[1] for m in mc.split(",") if "|" in m}))
    rs = i.get("CLNREVSTAT")
    return {
        "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
        "variation_id": rec.id if rec.id != "." else None,
        "allele_id": i.get("ALLELEID"),
        "gene": gene,
        "clnsig": i.get("CLNSIG"),
        "clnsigconf": i.get("CLNSIGCONF"),
        "review_status": rs,
        "stars": stars_for(rs),
        "condition": i.get("CLNDN"),
        "consequence": mc,
        "hgvs_g": i.get("CLNHGVS"),
        "origin": i.get("ORIGIN"),
        "oncogenicity": i.get("ONC"),
        "onc_review_status": i.get("ONCREVSTAT"),
        "somatic_impact": i.get("SCI"),
        "sci_review_status": i.get("SCIREVSTAT"),
    }


def ingest(vcf_path: str | Path, bundle_root: str | Path, version: str | None = None, batch: int = 200_000) -> dict:
    meta = header_meta(vcf_path)
    version = version or meta.get("fileDate") or "unversioned"
    folder = Path(bundle_root) / "clinvar" / version
    folder.mkdir(parents=True, exist_ok=True)
    out = folder / "data.parquet"
    rows = skipped = 0
    buf: list[dict] = []
    with pq.ParquetWriter(out, SCHEMA, compression="zstd") as w:
        def flush():
            nonlocal buf
            if buf:
                w.write_table(pa.Table.from_pylist(buf, schema=SCHEMA))
                buf = []
        for rec in read_vcf(vcf_path):
            r = _row(rec)
            if r is None:
                skipped += 1
                continue
            buf.append(r)
            rows += 1
            if len(buf) >= batch:
                flush()
        flush()
    src = load_registry()["clinvar"]
    return write_manifest(folder, src, version, vcf_path, rows,
                          {"skipped_noncanonical": skipped, "reference": meta.get("reference")})
