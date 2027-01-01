"""Ingest Ensembl gene models into a transcript bundle.

Inputs are the Ensembl GFF3 (chromosomes only) and the matching CDS FASTA.
Only MANE Select transcripts are kept by default: one clinically agreed
transcript per protein-coding gene, identical between Ensembl and RefSeq.
MANE Plus Clinical transcripts can be added with plus_clinical=True.

One row per transcript. Coordinates are GRCh38, 1-based, inclusive, and the
exon and CDS lists are in ascending genomic order whatever the strand. The
CDS sequence is in transcript order (ATG first).
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..normalize import is_canonical, norm_chrom
from ..registry import load_registry

SCHEMA = pa.schema(
    [
        ("transcript", pa.string()),
        ("gene", pa.string()),
        ("gene_id", pa.string()),
        ("chrom", pa.string()),
        ("strand", pa.string()),
        ("tx_start", pa.int32()),
        ("tx_end", pa.int32()),
        ("exon_starts", pa.list_(pa.int32())),
        ("exon_ends", pa.list_(pa.int32())),
        ("cds_starts", pa.list_(pa.int32())),
        ("cds_ends", pa.list_(pa.int32())),
        ("cds_seq", pa.string()),
        ("tag", pa.string()),
        # forward-strand reference for each exon plus FLANK bases either side;
        # null when no genome FASTA was given at ingest
        ("exon_window_seqs", pa.list_(pa.string())),
    ]
)


def _open(path):
    p = str(path)
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "rt")


def _attrs(s: str) -> dict[str, str]:
    return dict(kv.split("=", 1) for kv in s.rstrip("\n").split(";") if "=" in kv)


def read_cds_fasta(path, wanted: set[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    name, parts = None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    out[name] = "".join(parts)
                name, parts = line[1:].split()[0].split(".")[0], []
            elif name in wanted:
                parts.append(line.strip().upper())
    if name in wanted:
        out[name] = "".join(parts)
    return out


FLANK = 60


def read_genome(path):
    """Yield (chromosome, sequence) for the canonical chromosomes of a FASTA."""
    name, parts = None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and is_canonical(name):
                    yield norm_chrom(name), "".join(parts)
                name, parts = line[1:].split()[0], []
            elif is_canonical(name):
                parts.append(line.strip())
    if name is not None and is_canonical(name):
        yield norm_chrom(name), "".join(parts)


# Coding sequence of every other protein-coding transcript, as merged regions
# widened by the two splice-site bases. A variant that is intronic on the kept
# transcript but inside one of these may change a protein all the same.
OTHER_FILE, OTHER_PAD = "other_cds.parquet", 2
OTHER_SCHEMA = pa.schema([("chrom", pa.string()), ("start", pa.int32()), ("end", pa.int32())])


def merge_regions(by_chrom: dict[str, list[tuple[int, int]]], pad: int = 0) -> list[dict]:
    out: list[dict] = []
    for chrom in sorted(by_chrom):
        cur = None
        for s, e in sorted(by_chrom[chrom]):
            s, e = max(1, s - pad), e + pad
            if cur is not None and s <= cur["end"] + 1:
                cur["end"] = max(cur["end"], e)
            else:
                cur = {"chrom": chrom, "start": s, "end": e}
                out.append(cur)
    return out


def ingest(gff3_path, bundle_root, cds_fasta, version: str | None = None, plus_clinical: bool = False,
           genome_fasta=None) -> dict:
    genes: dict[str, str] = {}          # gene id -> symbol
    tx: dict[str, dict] = {}
    other_ids: set[str] = set()         # coding transcripts that are not kept
    other_cds: dict[str, list[tuple[int, int]]] = {}
    with _open(gff3_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or not is_canonical(f[0]):
                continue
            kind = f[2]
            if kind in ("gene", "ncRNA_gene", "pseudogene"):
                a = _attrs(f[8])
                genes[a.get("gene_id", "")] = a.get("Name", a.get("gene_id", ""))
            elif kind == "mRNA":
                a = _attrs(f[8])
                tags = a.get("tag", "").split(",")
                keep = "MANE_Select" in tags or (plus_clinical and "MANE_Plus_Clinical" in tags)
                if keep:
                    tx[a["transcript_id"]] = {
                        "transcript": a["transcript_id"], "gene_id": a["Parent"].split(":")[1],
                        "chrom": norm_chrom(f[0]), "strand": f[6], "tx_start": int(f[3]), "tx_end": int(f[4]),
                        "exons": [], "cds": [],
                        "tag": "MANE_Select" if "MANE_Select" in tags else "MANE_Plus_Clinical",
                    }
                else:
                    other_ids.add(a["transcript_id"])
            elif kind in ("exon", "CDS"):
                m = re.search(r"Parent=transcript:([^;\n]+)", f[8])
                t = tx.get(m.group(1)) if m else None
                if t is not None:
                    t["exons" if kind == "exon" else "cds"].append((int(f[3]), int(f[4])))
                elif kind == "CDS" and m and m.group(1) in other_ids:
                    other_cds.setdefault(norm_chrom(f[0]), []).append((int(f[3]), int(f[4])))
    seqs = read_cds_fasta(cds_fasta, set(tx))
    rows, dropped = [], 0
    for t in tx.values():
        ex, cds = sorted(t["exons"]), sorted(t["cds"])
        seq = seqs.get(t["transcript"])
        # A model whose sequence does not match its coordinates would give
        # silently wrong consequences, so it is dropped and counted.
        if not seq or not cds or sum(e - s + 1 for s, e in cds) != len(seq):
            dropped += 1
            continue
        rows.append({
            "transcript": t["transcript"], "gene": genes.get(t["gene_id"], t["gene_id"]), "gene_id": t["gene_id"],
            "chrom": t["chrom"], "strand": t["strand"], "tx_start": t["tx_start"], "tx_end": t["tx_end"],
            "exon_starts": [s for s, _ in ex], "exon_ends": [e for _, e in ex],
            "cds_starts": [s for s, _ in cds], "cds_ends": [e for _, e in cds],
            "cds_seq": seq, "tag": t["tag"], "exon_window_seqs": None,
        })
    if genome_fasta:
        by_chrom: dict[str, list[dict]] = {}
        for r in rows:
            by_chrom.setdefault(r["chrom"], []).append(r)
        for chrom, seq in read_genome(genome_fasta):
            for r in by_chrom.get(chrom, []):
                r["exon_window_seqs"] = [seq[max(0, s - 1 - FLANK):e + FLANK].upper()
                                         for s, e in zip(r["exon_starts"], r["exon_ends"])]
    rows.sort(key=lambda r: (r["chrom"], r["tx_start"]))
    if version is None:
        m = re.search(r"GRCh38\.(\d+)\.", Path(gff3_path).name)
        version = f"ensembl-{m.group(1)}" if m else "unversioned"
    folder = Path(bundle_root) / "genemodels" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), folder / "data.parquet", compression="zstd")
    mito = add_mito(bundle_root, gff3_path, cds_fasta, version)
    regions = merge_regions(other_cds, OTHER_PAD)
    pq.write_table(pa.Table.from_pylist(regions, schema=OTHER_SCHEMA), folder / OTHER_FILE, compression="zstd")
    return write_manifest(folder, load_registry()["ensembl"], version, gff3_path, len(rows),
                          {"key": "transcript", "dropped_sequence_mismatch": dropped, **mito,
                           "cds_fasta": Path(cds_fasta).name,
                           "genome_fasta": Path(genome_fasta).name if genome_fasta else None, "flank": FLANK,
                           "other_coding_regions": len(regions), "transcript_set": "MANE Select" + (" + Plus Clinical" if plus_clinical else "")})


MITO_SCHEMA = pa.schema([("gene", pa.string()), ("gene_id", pa.string()), ("transcript", pa.string()), ("biotype", pa.string()),
                         ("strand", pa.string()), ("start", pa.int32()), ("end", pa.int32()), ("cds_seq", pa.string())])


def add_mito(bundle_root, gff3_path, cds_fasta, version: str) -> dict:
    """Write the mitochondrial genes beside the gene models (mito.parquet).

    MANE has no mitochondrial transcripts, so the 13 protein genes, 22
    transfer RNA genes and 2 ribosomal RNA genes are taken from Ensembl's own
    records. A protein gene whose coding sequence does not match its
    coordinates is left out and counted."""
    from ..mito import MITO_FILE
    genes, rows = {}, []
    with _open(gff3_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or norm_chrom(f[0]) != "MT":
                continue
            a = _attrs(f[8])
            if f[2] in ("gene", "ncRNA_gene"):
                genes[a.get("gene_id", "")] = a.get("Name", a.get("gene_id", ""))
            elif f[2] in ("mRNA", "tRNA", "rRNA"):
                gid = a["Parent"].split(":")[1]
                rows.append({"gene": genes.get(gid, gid), "gene_id": gid, "transcript": a["transcript_id"],
                             "biotype": a.get("biotype"), "strand": f[6], "start": int(f[3]), "end": int(f[4]), "cds_seq": None})
    seqs = read_cds_fasta(cds_fasta, {r["transcript"] for r in rows if r["biotype"] == "protein_coding"})
    kept, dropped = [], 0
    for r in rows:
        if r["biotype"] == "protein_coding":
            r["cds_seq"] = seqs.get(r["transcript"])
            if not r["cds_seq"] or len(r["cds_seq"]) != r["end"] - r["start"] + 1:
                dropped += 1
                continue
        kept.append(r)
    folder = Path(bundle_root) / "genemodels" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(kept, schema=MITO_SCHEMA), folder / MITO_FILE, compression="zstd")
    return {"mitochondrial_genes": len(kept), "mitochondrial_dropped": dropped}


REFSEQ_FILE = "refseq.parquet"


def add_refseq(bundle_root, mane_json, version: str, gff3_path=None) -> dict:
    """Pair each loaded transcript with its MANE RefSeq transcript (NM number).

    mane_json is the MANE list from Ensembl Tark (tark.ensembl.org/api/transcript/manelist/).
    MANE pairs are identical in sequence only for one version of each transcript,
    so with the GFF3 given a pair is kept only when the Ensembl version is the one loaded.
    """
    import json
    folder = Path(bundle_root) / "genemodels" / version
    loaded = set(pq.read_table(folder / "data.parquet", columns=["transcript"]).column("transcript").to_pylist())
    versions: dict[str, str] = {}
    if gff3_path:
        with _open(gff3_path) as fh:
            for line in fh:
                if "\ttranscript_id=" in line or ";transcript_id=" in line:
                    a = dict(kv.split("=", 1) for kv in line.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
                    if a.get("transcript_id") in loaded and "version" in a:
                        versions[a["transcript_id"]] = a["version"]
    rows, other_version = [], 0
    for r in json.load(open(mane_json)):
        t = r["ens_stable_id"]
        if t not in loaded or r.get("mane_type") != "MANE SELECT":
            continue
        if versions and versions.get(t) != str(r["ens_stable_id_version"]):
            other_version += 1
            continue
        rows.append({"transcript": t, "transcript_version": str(r["ens_stable_id_version"]),
                     "refseq": f'{r["refseq_stable_id"]}.{r["refseq_stable_id_version"]}'})
    pq.write_table(pa.Table.from_pylist(rows, schema=pa.schema([("transcript", pa.string()), ("transcript_version", pa.string()), ("refseq", pa.string())])),
                   folder / REFSEQ_FILE, compression="zstd")
    m = json.loads((folder / "manifest.json").read_text())
    m.update({"refseq_pairs": len(rows), "refseq_pairs_left_out_other_version": other_version, "refseq_source": Path(mane_json).name,
              "refseq_versions_checked": bool(versions)})
    (folder / "manifest.json").write_text(json.dumps(m, indent=2) + "\n")
    return m
