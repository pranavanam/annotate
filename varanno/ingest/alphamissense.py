"""Ingest AlphaMissense predictions (AlphaMissense_hg38.tsv.gz) into a Parquet bundle.

File layout: leading '#' comment lines, then a '#CHROM' header line, then
tab-separated rows: CHROM POS REF ALT genome uniprot_id transcript_id
protein_variant am_pathogenicity am_class.

One row is kept per variant. Where a variant falls in more than one
transcript, the highest score wins, so the join never multiplies rows.
"""
from __future__ import annotations

from pathlib import Path

import duckdb

from ..bundle import write_manifest
from ..registry import load_registry
from ..vcf import open_text

COLUMNS = ["chrom", "pos", "ref", "alt", "genome", "uniprot_id", "transcript_id",
           "protein_variant", "am_pathogenicity", "am_class"]


def _leading_hash_lines(path) -> int:
    n = 0
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            n += 1
    return n


def ingest(tsv_path: str | Path, bundle_root: str | Path, version: str = "2023-09-19") -> dict:
    folder = Path(bundle_root) / "alphamissense" / version
    folder.mkdir(parents=True, exist_ok=True)
    out = str(folder / "data.parquet").replace("'", "''")
    src = str(tsv_path).replace("'", "''")
    skip = _leading_hash_lines(tsv_path)
    types = {c: "VARCHAR" for c in COLUMNS} | {"pos": "INTEGER", "am_pathogenicity": "DOUBLE"}
    con = duckdb.connect()
    con.execute(
        f"""
        COPY (
          SELECT
            CASE WHEN c IN ('M', 'MT') THEN 'MT' ELSE c END AS chrom,
            pos, upper(ref) AS ref, upper(alt) AS alt,
            max(am_pathogenicity) AS am_pathogenicity,
            arg_max(am_class, am_pathogenicity) AS am_class,
            arg_max(transcript_id, am_pathogenicity) AS transcript_id,
            arg_max(uniprot_id, am_pathogenicity) AS uniprot_id,
            arg_max(protein_variant, am_pathogenicity) AS protein_variant
          FROM (
            SELECT regexp_replace(chrom, '^chr', '') AS c, *
            FROM read_csv('{src}', delim='\t', header=false, skip={skip}, columns={types!r})
          )
          GROUP BY ALL
          ORDER BY chrom, pos
        ) TO '{out}' (FORMAT PARQUET, COMPRESSION ZSTD)
        """
    )
    rows = con.execute(f"SELECT count(*) FROM read_parquet('{out}')").fetchone()[0]
    return write_manifest(folder, load_registry()["alphamissense"], version, tsv_path, rows)
