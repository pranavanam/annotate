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
    filter: str = "."


def open_text(path: str | Path):
    """Open a VCF as text. Whether it is compressed is read from the file's
    first two bytes, not from its name: public caller output exists that is
    plain text under a .gz name, and compressed files without the suffix."""
    p = str(path)
    with open(p, "rb") as fh:
        packed = fh.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt", encoding="utf-8") if packed else open(p, "rt", encoding="utf-8")


def passed(filter_value: str) -> bool:
    """True when the caller let the record through: FILTER is PASS, or empty
    (a caller that applied no filters writes "."). A truth set may write PASS
    together with a confidence label (PASS;HighConf)."""
    f = (filter_value or ".").strip()
    return f in (".", "", "PASS") or "PASS" in f.split(";")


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
                yield Record(f[0], int(f[1]), f[2], f[3], alt, info, f[6] if len(f) > 6 else ".")


def sample_names(path: str | Path) -> list[str]:
    """Sample columns named on the #CHROM line, in file order."""
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    return []


def _own_counts(d: dict, ref: str, alt: str) -> tuple[int, int] | None:
    """(reference reads, alternate reads) from the fields of callers that do
    not write AD, or None.

    Strelka somatic, single bases: AU, CU, GU, TU hold the reads showing each
    base as "tier 1,tier 2"; tier 1 is the count the caller's own allele
    fraction uses. Strelka somatic, insertions and deletions: TAR (reference
    allele) and TIR (the indel), same two tiers. SomaticSniper: BCOUNT holds
    the reads showing A, C, G and T."""
    first = lambda v: int(v.split(",")[0])
    try:
        if ref and alt and len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
            if all(b + "U" in d for b in "ACGT"):
                return first(d[ref + "U"]), first(d[alt + "U"])
            if d.get("BCOUNT") not in (None, ".", ""):
                n = dict(zip("ACGT", (int(x) for x in d["BCOUNT"].split(","))))
                return n[ref], n[alt]
        elif d.get("TAR") not in (None, ".", "") and d.get("TIR") not in (None, ".", ""):
            return first(d["TAR"]), first(d["TIR"])
    except (ValueError, KeyError, IndexError):
        return None
    return None


def _phase(d: dict, allele: int) -> str | None:
    """Which copy of the chromosome a heterozygous allele is on, as
    "<phase set>|<0 or 1>", when the caller says: PS with a phased GT
    (Strelka2, Octopus, WhatsHap), or PGT with PID (GATK, Mutect2). Two
    calls with the same phase set and the same copy are on one molecule."""
    for gt, ps in ((d.get("GT"), d.get("PS")), (d.get("PGT"), d.get("PID"))):
        if gt and "|" in gt and ps not in (None, "", "."):
            sides = gt.split("|")
            if len(sides) == 2 and sides.count(str(allele)) == 1:
                return f"{ps}|{sides.index(str(allele))}"
    return None


def _call(fmt: list[str], value: str, allele: int, ref: str = "", alt: str = "", phase: bool = False) -> dict:
    """Genotype, depth, alternate reads and allele fraction of one sample for
    one alternate allele (1-based index). Missing values stay None. ref and
    alt are the record's alleles, needed for callers that count reads per
    base instead of per allele."""
    d = dict(zip(fmt, value.split(":")))
    num = lambda v: None if v in (None, "", ".") else float(v)
    out = {"gt": None, "dp": None, "alt_reads": None, "vaf": None}
    gt = d.get("GT")
    if phase:
        out["phase"] = _phase(d, allele)
    if gt and gt not in (".", "./.", ".|."):
        idx = [a for a in gt.replace("|", "/").split("/")]
        n_alt = sum(a == str(allele) for a in idx)
        other = any(a not in ("0", ".", str(allele)) for a in idx)
        out["gt"] = ("hom" if n_alt == len(idx) and len(idx) > 1 else "hemi" if n_alt == 1 and len(idx) == 1
                     else "het" if n_alt else "other_allele" if other else "ref")
    ad = [num(x) for x in d["AD"].split(",")] if d.get("AD") not in (None, ".", "") else None
    if ad is not None and len(ad) == 1 and d.get("RD") not in (None, ".", ""):
        # VarScan: AD is one number, the reads showing the variant, and RD the
        # reads showing the reference. It counts for the first alternate allele.
        ad = [num(d["RD"]), ad[0]] if allele == 1 else None
    if ad is None:
        # FreeBayes without AD, and Ion Torrent's caller: RO and AO (one AO per
        # alternate allele); Ion Torrent's flow-corrected FRO and FAO come first.
        for r_key, a_key in (("FRO", "FAO"), ("RO", "AO")):
            if d.get(r_key) not in (None, ".", "") and d.get(a_key) not in (None, ".", ""):
                try:
                    ad = [num(d[r_key])] + [num(x) for x in d[a_key].split(",")]
                except ValueError:
                    ad = None
                break
    if ad and allele < len(ad) and ad[allele] is not None:
        out["alt_reads"] = int(ad[allele])
        total = sum(x for x in ad if x is not None)
        if total:
            out["dp"], out["vaf"] = int(total), ad[allele] / total
    own = _own_counts(d, ref.upper(), alt.upper()) if ad is None else None
    if own is not None:
        out["alt_reads"] = own[1]
        if own[0] + own[1]:
            out["dp"], out["vaf"] = own[0] + own[1], own[1] / (own[0] + own[1])
    if d.get("DP") not in (None, ".", ""):
        out["dp"] = int(float(d["DP"])) if out["dp"] is None else out["dp"]
    af = d.get("AF") if d.get("AF") not in (None, ".", "") else d.get("VAF")    # DeepVariant writes VAF
    if af in (None, ".", "") and allele == 1 and str(d.get("FREQ", "")).endswith("%"):
        try:
            af = str(float(d["FREQ"].rstrip("%").replace(",", ".")) / 100)      # VarScan writes 6.06%
        except ValueError:
            af = None
    if out["vaf"] is None and af not in (None, ".", ""):
        parts = af.split(",")
        if allele - 1 < len(parts) and parts[allele - 1] not in (".", ""):
            out["vaf"] = float(parts[allele - 1])
    return out


def read_vcf_calls(path: str | Path, samples: list[str]) -> Iterator[tuple[Record, dict[str, dict]]]:
    """Like read_vcf, with each named sample's call for the alternate allele.

    Reads GT, AD, DP and AF (or VAF), the fields GATK, DeepVariant and
    Mutect2 write, the per-base and per-indel read counts of Strelka's
    somatic caller and of SomaticSniper (see _own_counts), VarScan's RD, AD
    and FREQ, and the RO and AO of FreeBayes and Ion Torrent's caller.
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
                yield Record(f[0], int(f[1]), f[2], f[3], alt, info, f[6]), {x: _call(fmt, f[i], n, f[3], alt, phase=True) for x, i in cols.items()}
