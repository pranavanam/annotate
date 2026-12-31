"""Ingest splice-change scores into a variant-keyed bundle.

Input: the Parquet file written by tools/splice_openspliceai.py (or any
predictor that gives the same columns): chrom, pos, ref, alt, ds_ag, ds_al,
ds_dg, ds_dl, ds_max. The predictor runs outside varanno, in its own
environment, because OpenSpliceAI is GPL-3.0.
"""
from __future__ import annotations

from pathlib import Path

import duckdb

from ..bundle import write_manifest
from ..registry import load_registry

SCORES = ["ds_ag", "ds_al", "ds_dg", "ds_dl", "ds_max"]


def ingest(scores_path: str | Path, bundle_root: str | Path, version: str, source: str = "openspliceai") -> dict:
    folder = Path(bundle_root) / source / version
    folder.mkdir(parents=True, exist_ok=True)
    out = str(folder / "data.parquet").replace("'", "''")
    src = str(scores_path).replace("'", "''")
    con = duckdb.connect()
    cols = ", ".join(f"max({c})::FLOAT AS {c}" for c in SCORES)
    con.execute(f"""COPY (SELECT chrom, pos::INTEGER AS pos, upper(ref) AS ref, upper(alt) AS alt, {cols}
                    FROM read_parquet('{src}') WHERE ds_max IS NOT NULL
                    GROUP BY chrom, pos, upper(ref), upper(alt) ORDER BY chrom, pos)
                    TO '{out}' (FORMAT PARQUET, COMPRESSION ZSTD)""")
    n = con.execute(f"SELECT count(*) FROM read_parquet('{out}')").fetchone()[0]
    return write_manifest(folder, load_registry()[source], version, scores_path, n,
                          {"content": "splice change scores, largest change within 50 bases"})
