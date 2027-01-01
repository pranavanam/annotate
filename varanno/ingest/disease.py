"""Disease Ontology (CC0) -> the tumour type hierarchy.

CIViC names every disease by its Disease Ontology id, so the same hierarchy
tells whether evidence in "lung non-small cell carcinoma" speaks for a patient
with "lung adenocarcinoma". Input is doid.obo from the ontology's releases.
"""
from __future__ import annotations

from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..registry import load_registry

SCHEMA = pa.schema([("doid", pa.string()), ("name", pa.string()), ("synonyms", pa.list_(pa.string())), ("parents", pa.list_(pa.string()))])


def read_obo(path) -> tuple[list[dict], str | None]:
    rows, cur, release = [], None, None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("data-version:") and release is None:
                release = line.split(":", 1)[1].strip()
            if line.startswith("["):
                if cur and cur.get("doid") and not cur.get("obsolete"):
                    rows.append(cur)
                cur = {"synonyms": [], "parents": []} if line == "[Term]" else None
                continue
            if cur is None or ": " not in line:
                continue
            key, val = line.split(": ", 1)
            if key == "id" and val.startswith("DOID:"):
                cur["doid"] = val[5:]
            elif key == "name":
                cur["name"] = val
            elif key == "synonym" and '" EXACT' in val:
                cur["synonyms"].append(val.split('"')[1])
            elif key == "is_a" and val.startswith("DOID:"):
                cur["parents"].append(val[5:].split(" ")[0])
            elif key == "is_obsolete" and val.startswith("true"):
                cur["obsolete"] = True
    if cur and cur.get("doid") and not cur.get("obsolete"):
        rows.append(cur)
    return [{k: r.get(k) for k in ("doid", "name", "synonyms", "parents")} for r in rows], release


def ingest(obo_path, bundle_root, version: str | None = None) -> dict:
    rows, release = read_obo(obo_path)
    version = version or (release or "unknown").replace("releases/", "").split("/")[0]
    folder = Path(bundle_root) / "doid" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["doid"], version, obo_path, len(rows), {"key": "knowledge", "release": release})
