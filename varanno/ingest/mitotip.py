"""Ingest MITOMAP's MitoTIP scores for transfer RNA variants.

MitoTIP (Sonney et al. 2017) scores every possible single-base change in
the 22 mitochondrial transfer RNA genes from conservation, position in the
folded molecule and what is known at that position. MITOMAP publishes the
whole table (mitomap.org/downloads/mitotip_scores.txt) and licenses its
content CC BY 3.0, stating it is free for clinical labs and commercial
services; reports that use it must credit MITOMAP.

Kept: the score and MITOMAP's quartile (Q1 likely pathogenic, Q2 possibly
pathogenic, Q3 possibly benign, Q4 likely benign). Single-base deletions
(written ":" in the file) are left out: their position in a variant file
depends on left-alignment, which needs the reference sequence.
"""
from __future__ import annotations

from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..registry import load_registry

SCHEMA = pa.schema([("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()),
                    ("score", pa.float32()), ("quartile", pa.string())])


def ingest(path, bundle_root, version: str) -> dict:
    rows, skipped = [], 0
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        col = {n: i for i, n in enumerate(head)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(head):
                continue
            ref, alt = f[col["rCRS"]].upper(), f[col["Alt"]].upper()
            if len(ref) != 1 or alt not in ("A", "C", "G", "T"):
                skipped += 1
                continue
            rows.append({"chrom": "MT", "pos": int(f[col["Position"]]), "ref": ref, "alt": alt,
                         "score": float(f[col["MitoTIP_Score"]]), "quartile": f[col["Quartile"]]})
    folder = Path(bundle_root) / "mitotip" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["mitotip"], version, path, len(rows), {"key": "variant", "deletions_left_out": skipped})
