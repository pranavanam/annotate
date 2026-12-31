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


def sample_names(path: str | Path) -> list[str]:
    """Sample columns named on the #CHROM line, in file order."""
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    return []


def _call(fmt: list[str], value: str, allele: int) -> dict:
    """Genotype, depth, alternate reads and allele fraction of one sample for
    one alternate allele (1-based index). Missing values stay None."""
    d = dict(zip(fmt, value.split(":")))
    num = lambda v: None if v in (None, "", ".") else float(v)
    out = {"gt": None, "dp": None, "alt_reads": None, "vaf": None}
    gt = d.get("GT")
    if gt and gt not in (".", "./.", ".|."):
        idx = [a for a in gt.replace("|", "/").split("/")]
        n_alt = sum(a == str(allele) for a in idx)
        other = any(a not in ("0", ".", str(allele)) for a in idx)
        out["gt"] = ("hom" if n_alt == len(idx) and len(idx) > 1 else "hemi" if n_alt == 1 and len(idx) == 1
                     else "het" if n_alt else "other_allele" if other else "ref")
    ad = [num(x) for x in d["AD"].split(",")] if d.get("AD") not in (None, ".", "") else None
    if ad and allele < len(ad) and ad[allele] is not None:
        out["alt_reads"] = int(ad[allele])
        total = sum(x for x in ad if x is not None)
        if total:
            out["dp"], out["vaf"] = int(total), ad[allele] / total
    if d.get("DP") not in (None, ".", ""):
        out["dp"] = int(float(d["DP"])) if out["dp"] is None else out["dp"]
    af = d.get("AF")
    if out["vaf"] is None and af not in (None, ".", ""):
        parts = af.split(",")
        if allele - 1 < len(parts) and parts[allele - 1] not in (".", ""):
            out["vaf"] = float(parts[allele - 1])
    return out


def read_vcf_calls(path: str | Path, samples: list[str]) -> Iterator[tuple[Record, dict[str, dict]]]:
    """Like read_vcf, with each named sample's call for the alternate allele.

    Reads GT, AD, DP and AF, the fields GATK, DeepVariant and Mutect2 write.
    """
    cols: dict[str, int] = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                missing = [x for x in samples if x not in names]
                if missing:
                    raise ValueError(f"sample(s) {missing} not in the VCF; it has {names}")
                cols = {x: 9 + names.index(x) for x in samples}
                continue
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                raise ValueError(f"VCF line has no sample columns: {line[:80]!r}")
            info, fmt = parse_info(f[7]), f[8].split(":")
            for n, alt in enumerate(f[4].split(","), 1):
                if alt in (".", "", "*"):
                    continue
                yield Record(f[0], int(f[1]), f[2], f[3], alt, info), {x: _call(fmt, f[i], n) for x, i in cols.items()}
