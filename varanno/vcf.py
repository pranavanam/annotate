"""Minimal streaming VCF reader. Splits multi-allelic records."""
from __future__ import annotations

import gzip
from pathlib import Path
from typing import Iterator, NamedTuple


class Record(NamedTuple):
    chrom: str
    pos: int
    id: str
    ref: str
    alt: str
    info: dict[str, str]


def open_text(path: str | Path):
    p = str(path)
    return gzip.open(p, "rt", encoding="utf-8") if p.endswith((".gz", ".bgz")) else open(p, "rt", encoding="utf-8")


def parse_info(s: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if s in (".", ""):
        return out
    for item in s.split(";"):
        if not item:
            continue
        k, sep, v = item.partition("=")
        out[k] = v if sep else "1"
    return out


def header_meta(path: str | Path) -> dict[str, str]:
    """Return ##key=value header lines (simple ones only), e.g. fileDate, reference."""
    meta: dict[str, str] = {}
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            k, sep, v = line[2:].rstrip("\n").partition("=")
            if sep and not v.startswith("<"):
                meta[k] = v
    return meta


def read_vcf(path: str | Path) -> Iterator[Record]:
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                raise ValueError(f"malformed VCF line: {line[:80]!r}")
            info = parse_info(f[7]) if len(f) > 7 else {}
            for alt in f[4].split(","):
                if alt in (".", ""):
                    continue
                yield Record(f[0], int(f[1]), f[2], f[3], alt, info)
