"""Ingest gnomAD sites VCFs (v4 exomes or genomes) into a trimmed Parquet bundle.

The sites files are hundreds of gigabytes because each row carries thousands
of INFO fields. Only the fields classification needs are kept, so the bundle
is a small fraction of the source. Input may be a path or "-" for stdin, so a
chromosome can be streamed straight from the download without touching disk:

    curl -s <url> | varanno ingest gnomad - --version v4.1-exomes --part chr21

Each chromosome is written as its own part file under the same version.
"""
from __future__ import annotations

import fcntl
import gzip
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..normalize import is_canonical, norm_chrom
from ..registry import load_registry

POPS = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")
# gnomAD v4 names the highest filtering frequency fafmax_faf95_max; faf95_max is kept for older files
FLOATS = {"AF": "af", "AF_grpmax": "af_grpmax", "faf95_max": "faf95_max", "fafmax_faf95_max": "faf95_max"} | {f"AF_{p}": f"af_{p}" for p in POPS}
INTS = {"AC": "ac", "AN": "an", "nhomalt": "nhomalt"}
# How well each population was looked at: alleles examined and people carrying
# two copies. A frequency of zero among 90,000 South Asian alleles and one
# among 40 are different statements, and the report says which it is.
INTS |= {f"AN_{p}": f"an_{p}" for p in POPS} | {f"nhomalt_{p}": f"nhomalt_{p}" for p in POPS}
STRS = {"grpmax": "grpmax"}
WANTED = set(FLOATS) | set(INTS) | set(STRS)

SCHEMA = pa.schema(
    [("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()), ("filter", pa.string())]
    + [(v, pa.int32()) for v in INTS.values()]
    + [(v, pa.float32()) for v in dict.fromkeys(FLOATS.values())]
    + [(v, pa.string()) for v in STRS.values()]
)


class _HashingReader:
    """Pass-through reader that hashes the compressed bytes it hands on."""

    def __init__(self, raw):
        self.raw, self.h, self.n = raw, hashlib.sha256(), 0

    def read(self, size=-1):
        b = self.raw.read(size)
        self.h.update(b)
        self.n += len(b)
        return b


def _parse_line(line: str) -> dict | None:
    f = line.split("\t", 8)
    if len(f) < 8 or not is_canonical(f[0]):
        return None
    row = {"chrom": norm_chrom(f[0]), "pos": int(f[1]), "ref": f[3].upper(), "alt": f[4].upper(), "filter": f[6]}
    for item in f[7].split(";"):
        k, sep, v = item.partition("=")
        if not sep or k not in WANTED:
            continue
        v = v.strip()
        if v in (".", ""):
            continue
        if k in FLOATS:
            row[FLOATS[k]] = float(v)
        elif k in INTS:
            row[INTS[k]] = int(v)
        else:
            row[STRS[k]] = v
    if not row.get("ac"):  # sites with no called alternate allele carry no frequency information
        return None
    return row


def ingest(path: str | Path, bundle_root: str | Path, version: str, part: str = "all", batch: int = 100_000) -> dict:
    folder = Path(bundle_root) / "gnomad" / version
    (folder / "parts").mkdir(parents=True, exist_ok=True)
    out = folder / "parts" / f"{part}.parquet"
    # written under another name first, so a reader never sees a half-written part
    tmp = folder / "parts" / f"{part}.partial"
    raw = sys.stdin.buffer if str(path) == "-" else open(path, "rb")
    hr = _HashingReader(raw)
    rows = kept_pass = 0
    buf: list[dict] = []
    try:
        with gzip.open(hr, "rt", encoding="utf-8") as fh, pq.ParquetWriter(tmp, SCHEMA, compression="zstd") as w:
            for line in fh:
                if line.startswith("#"):
                    continue
                r = _parse_line(line.rstrip("\n"))
                if r is None:
                    continue
                buf.append(r)
                rows += 1
                kept_pass += r["filter"] == "PASS"
                if len(buf) >= batch:
                    w.write_table(pa.Table.from_pylist(buf, schema=SCHEMA))
                    buf = []
            if buf:
                w.write_table(pa.Table.from_pylist(buf, schema=SCHEMA))
    finally:
        if raw is not sys.stdin.buffer:
            raw.close()
    tmp.replace(out)
    src = load_registry()["gnomad"]
    mpath = folder / "manifest.json"
    # chromosomes are ingested in parallel: take a lock so no part is lost from the manifest
    lock = open(folder / ".manifest.lock", "w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    m = json.loads(mpath.read_text()) if mpath.exists() else {
        "source": "gnomad", "version": version, "layer": src.layer, "licence": src.licence,
        "commercial_use": src.commercial_use, "url": src.url, "genome_build": "GRCh38", "parts": {},
    }
    m["parts"][part] = {"rows": rows, "pass_rows": kept_pass, "input_sha256": hr.h.hexdigest(), "input_bytes": hr.n,
                        "ingested_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    m["rows"] = sum(p["rows"] for p in m["parts"].values())
    m["data_glob"] = "parts/*.parquet"
    mpath.write_text(json.dumps(m, indent=2) + "\n")
    lock.close()
    return m
