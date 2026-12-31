"""Ingest per-gene somatic recurrence counts from a tumour cohort.

Input is JSON lines, one gene per line:
  {"gene": "BRAF", "changes": [["V600E", "Missense_Mutation", 600, 804], ...]}
where each change is protein change, mutation type, protein position and the
number of tumour samples carrying it. Only counts are stored, never samples.

Used for the hotspot criteria of the oncogenicity standard. Cohort numbering
follows the cohort's own transcript choice, which for a few genes differs
from MANE Select.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..registry import load_registry

SCHEMA = pa.schema([("gene", pa.string()), ("protein_pos", pa.int32()), ("aa_change", pa.string()),
                    ("mutation_type", pa.string()), ("samples", pa.int32())])
KEEP = ("Missense_Mutation", "In_Frame_Del", "In_Frame_Ins")


def ingest(jsonl_path, bundle_root, source: str, version: str, cohort_samples: int) -> dict:
    rows, genes = [], 0
    with open(jsonl_path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            g = json.loads(line)
            genes += bool(g.get("changes"))
            for change, mtype, ppos, n in g.get("changes", []):
                if mtype not in KEEP or ppos is None or ppos < 1:
                    continue
                rows.append({"gene": g["gene"], "protein_pos": int(ppos), "aa_change": re.sub(r"^p\.", "", change),
                             "mutation_type": mtype, "samples": int(n)})
    folder = Path(bundle_root) / source / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()[source], version, jsonl_path, len(rows),
                          {"key": "knowledge", "content": "recurrence", "cohort_samples": cohort_samples, "genes_with_mutations": genes})
