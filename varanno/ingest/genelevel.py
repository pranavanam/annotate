"""Gene-level curation bundles: ClinGen dosage sensitivity and GenCC validity.

Both are keyed by gene symbol, one row per gene, and are joined to variants
through the gene assigned by the consequence step.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..registry import load_registry

csv.field_size_limit(1 << 30)

# GenCC classification terms, strongest first
GENCC_RANK = ["Definitive", "Strong", "Moderate", "Supportive", "Limited",
              "Disputed Evidence", "Refuted Evidence", "No Known Disease Relationship"]


def _write(rows, schema, bundle_root, source, version, input_path, extra=None):
    folder = Path(bundle_root) / source / version
    folder.mkdir(parents=True, exist_ok=True)
    rows.sort(key=lambda r: r["gene"])
    pq.write_table(pa.Table.from_pylist(rows, schema=schema), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()[source], version, input_path, len(rows), {"key": "gene", **(extra or {})})


def ingest_clingen_dosage(tsv_path, bundle_root, version: str | None = None) -> dict:
    """ClinGen_gene_curation_list_GRCh38.tsv from ftp.clinicalgenome.org.

    Haploinsufficiency score: 3 sufficient, 2 emerging, 1 little, 0 none,
    30 autosomal recessive, 40 dosage sensitivity unlikely.
    """
    rows, header, date = [], None, None
    with open(tsv_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#Gene Symbol"):
                    header = line[1:].rstrip("\n").split("\t")
                m = re.match(r"#(\d{1,2}) (\w{3}),(\d{4})", line)
                if m:
                    mon = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split().index(m.group(2)) + 1
                    date = f"{m.group(3)}-{mon:02d}-{int(m.group(1)):02d}"
                continue
            f = dict(zip(header, line.rstrip("\n").split("\t")))
            num = lambda v: int(v) if v and v.strip().isdigit() else None
            rows.append({"gene": f["Gene Symbol"], "hi_score": num(f.get("Haploinsufficiency Score")),
                         "ts_score": num(f.get("Triplosensitivity Score")),
                         "hi_disease": f.get("Haploinsufficiency Disease ID") or None,
                         "evaluated": f.get("Date Last Evaluated") or None})
    schema = pa.schema([("gene", pa.string()), ("hi_score", pa.int16()), ("ts_score", pa.int16()),
                        ("hi_disease", pa.string()), ("evaluated", pa.string())])
    return _write(rows, schema, bundle_root, "clingen", version or date or "unversioned", tsv_path, {"content": "dosage sensitivity"})


def ingest_gencc(tsv_path, bundle_root, version: str) -> dict:
    """GenCC submissions export. Keeps, per gene, the strongest classification
    and the inheritance modes asserted at Definitive, Strong or Moderate."""
    best: dict[str, dict] = {}
    with open(tsv_path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g, c = r.get("gene_symbol"), r.get("classification_title")
            if not g or c not in GENCC_RANK:
                continue
            b = best.setdefault(g, {"gene": g, "rank": 99, "moi": set(), "diseases": set()})
            k = GENCC_RANK.index(c)
            b["rank"] = min(b["rank"], k)
            if k <= 2:
                b["moi"].add(r.get("moi_title") or "")
                b["diseases"].add(r.get("disease_title") or "")
    rows = [{"gene": b["gene"], "best_classification": GENCC_RANK[b["rank"]],
             "moi": "|".join(sorted(m for m in b["moi"] if m)) or None,
             "diseases": "|".join(sorted(d for d in b["diseases"] if d))[:500] or None} for b in best.values()]
    schema = pa.schema([("gene", pa.string()), ("best_classification", pa.string()), ("moi", pa.string()), ("diseases", pa.string())])
    return _write(rows, schema, bundle_root, "gencc", version, tsv_path)


def ingest_clingen_regions(tsv_path, bundle_root, version: str | None = None) -> dict:
    """ClinGen_region_curation_list_GRCh38.tsv from ftp.clinicalgenome.org: recurrent
    deletion and duplication regions with the same scores as the gene list
    (3 sufficient evidence, 40 dosage sensitivity unlikely)."""
    rows, header, date = [], None, None
    with open(tsv_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#ISCA ID"):
                    header = line[1:].rstrip("\n").split("\t")
                m = re.match(r"#(\d{1,2}) (\w{3}),(\d{4})", line)
                if m:
                    mon = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split().index(m.group(2)) + 1
                    date = f"{m.group(3)}-{mon:02d}-{int(m.group(1)):02d}"
                continue
            f = dict(zip(header, line.rstrip("\n").split("\t")))
            m = re.match(r"(?:chr)?([0-9XYM]+):(\d+)-(\d+)", f.get("Genomic Location") or "")
            if not m:
                continue                     # a region without a GRCh38 position
            num = lambda v: int(v) if v and v.strip().isdigit() else None
            rows.append({"region": f["ISCA ID"], "name": f["ISCA Region Name"], "chrom": m.group(1), "start": int(m.group(2)), "end": int(m.group(3)),
                         "hi_score": num(f.get("Haploinsufficiency Score")), "ts_score": num(f.get("Triplosensitivity Score")),
                         "evaluated": f.get("Date Last Evaluated") or None})
    schema = pa.schema([("region", pa.string()), ("name", pa.string()), ("chrom", pa.string()), ("start", pa.int32()), ("end", pa.int32()),
                        ("hi_score", pa.int16()), ("ts_score", pa.int16()), ("evaluated", pa.string())])
    folder = Path(bundle_root) / "clingen_regions" / (version or date or "unversioned")
    folder.mkdir(parents=True, exist_ok=True)
    rows.sort(key=lambda r: (r["chrom"], r["start"]))
    pq.write_table(pa.Table.from_pylist(rows, schema=schema), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["clingen_regions"], version or date or "unversioned", tsv_path, len(rows), {"key": "region", "content": "dosage sensitivity of regions"})


def ingest_constraint(tsv_path, bundle_root, version: str) -> dict:
    """gnomAD gene constraint metrics (v4.1 TSV). One row per gene, from its
    MANE Select transcript: missense Z, LOEUF and pLI."""
    rows = {}
    num = lambda v: None if v in (None, "", "NA", "NaN", "nan") else float(v)
    with open(tsv_path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("mane_select") != "true" or not r.get("gene") or not (r.get("transcript") or "").startswith("ENST"):
                continue
            rows[r["gene"]] = {"gene": r["gene"], "mis_z": num(r.get("mis.z_score")), "loeuf": num(r.get("lof.oe_ci.upper")), "pli": num(r.get("lof.pLI"))}
    schema = pa.schema([("gene", pa.string()), ("mis_z", pa.float32()), ("loeuf", pa.float32()), ("pli", pa.float32())])
    return _write(list(rows.values()), schema, bundle_root, "gnomad_constraint", version, tsv_path)
