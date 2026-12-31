"""Versioned source bundles.

A bundle is a folder:  <root>/<source>/<version>/{data.parquet, manifest.json}
The manifest pins what was ingested, so every annotation run can record the
exact release of every source it used.
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

from .registry import Source


def sha256_file(path: str | Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while b := fh.read(chunk):
            h.update(b)
    return h.hexdigest()


def write_manifest(folder: Path, source: Source, version: str, input_path: str | Path, rows: int, extra: dict | None = None) -> dict:
    m = {
        "source": source.name,
        "version": version,
        "layer": source.layer,
        "licence": source.licence,
        "commercial_use": source.commercial_use,
        "url": source.url,
        "input_file": Path(input_path).name,
        "input_sha256": sha256_file(input_path),
        "rows": rows,
        "ingested_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "genome_build": "GRCh38",
    }
    if extra:
        m.update(extra)
    (folder / "manifest.json").write_text(json.dumps(m, indent=2) + "\n")
    return m


def find_bundles(root: str | Path) -> list[dict]:
    """Return the manifest of the newest version of every source under root."""
    out = []
    root = Path(root)
    if not root.is_dir():
        return out
    for src in sorted(p for p in root.iterdir() if p.is_dir()):
        versions = sorted(v for v in src.iterdir() if (v / "manifest.json").exists())
        if not versions:
            continue
        latest = versions[-1]
        m = json.loads((latest / "manifest.json").read_text())
        m["path"] = str(latest / m.get("data_glob", "data.parquet"))
        out.append(m)
    return out
