"""Variant normalisation.

A variant is (chrom, pos, ref, alt) on GRCh38, 1-based, VCF-style.
Normalisation follows Tan, Abecasis and Kang (2015): trim shared bases and,
when a reference fetcher is supplied, left-align indels. The result is the
same minimal representation `bcftools norm` produces.

The variant key is the plain string chrom-pos-ref-alt. GA4GH VRS identifiers
are planned and will be added alongside this key, not instead of it.
"""
from __future__ import annotations

from typing import Callable, Optional

# ref_fetch(chrom, pos) -> the reference base at 1-based position pos
RefFetch = Callable[[str, int], str]

_CANON = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}


def norm_chrom(chrom: str) -> str:
    """Return the chromosome name without 'chr', with the mitochondrion as MT."""
    c = chrom.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c in ("M", "m", "mt", "Mt"):
        c = "MT"
    if c in ("x", "y"):
        c = c.upper()
    return c


def is_canonical(chrom: str) -> bool:
    return norm_chrom(chrom) in _CANON


def normalize(
    chrom: str, pos: int, ref: str, alt: str, ref_fetch: Optional[RefFetch] = None
) -> tuple[str, int, str, str]:
    chrom = norm_chrom(chrom)
    ref, alt = ref.upper(), alt.upper()
    if not ref or not alt:
        raise ValueError("ref and alt must be non-empty")
    if ref == alt:
        return chrom, pos, ref, alt
    if not (set(ref) <= set("ACGTN") and set(alt) <= set("ACGTN")):
        # Symbolic or breakend alleles (<DEL>, *, ]1:5]N) are passed through.
        return chrom, pos, ref, alt

    # 1. Right-trim, extending left through the reference when an allele empties.
    while True:
        if ref and alt and ref[-1] == alt[-1] and (len(ref) > 1 and len(alt) > 1):
            ref, alt = ref[:-1], alt[:-1]
            continue
        if ref and alt and ref[-1] == alt[-1] and ref_fetch is not None and pos > 1:
            # One allele has length 1 and they share the last base: an indel
            # that can shift left. Drop the base and prepend the previous one.
            base = (ref_fetch(chrom, pos - 1) or "").upper()
            if base not in ("A", "C", "G", "T"):
                break                              # the reference is not known here: leave the indel where it is
            ref, alt = base + ref[:-1], base + alt[:-1]
            pos -= 1
            continue
        break
    # 2. Left-trim while both alleles keep at least one base.
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return chrom, pos, ref, alt


def variant_key(chrom: str, pos: int, ref: str, alt: str) -> str:
    return f"{norm_chrom(chrom)}-{pos}-{ref.upper()}-{alt.upper()}"
