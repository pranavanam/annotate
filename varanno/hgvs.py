"""HGVS names on the transcript: coding (c.) and protein (p.).

Names follow the HGVS rules that matter for matching other sources: the
transcript strand, intron offsets from the nearer exon, and the most 3'
position for insertions and deletions in repeats, with duplications named as
such. Shifting needs the reference sequence, which the gene models hold for
every exon and 60 bases either side; an insertion or deletion deeper in an
intron is named where it was called.
"""
from __future__ import annotations

from typing import Optional

AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
       "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
       "*": "Ter", "X": "Xaa", "U": "Sec"}
_COMP = str.maketrans("ACGTN", "TGCAN")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _three(s: str) -> str:
    return "".join(AA3.get(a, "Xaa") for a in s)


def _ref_at(t, g: int) -> Optional[str]:
    for w0, w in t.windows or []:
        if w0 <= g < w0 + len(w):
            return w[g - w0]
    return None


def c_position(t, g: int) -> Optional[str]:
    """Coding-DNA position of genomic base g: 76, -14, *32, 88+5, 89-12."""
    ex = t.tx_exons()
    plus = t.strand == "+"
    cds_len = len(t.seq)

    def label(idx: int) -> str:
        n = idx - t._utr5
        return str(n - 0) if n < 0 else str(n + 1) if n < cds_len else f"*{n - cds_len + 1}"

    off = 0
    for i, (s, e) in enumerate(ex):
        if s <= g <= e:
            return label(off + (g - s if plus else e - g))
        nxt = ex[i + 1] if i + 1 < len(ex) else None
        if nxt is not None:
            # intron between this exon and the next one in transcript order
            lo, hi = (e + 1, nxt[0] - 1) if plus else (nxt[1] + 1, s - 1)
            if lo <= g <= hi:
                up = g - e if plus else s - g            # bases after the upstream exon
                down = nxt[0] - g if plus else g - nxt[1]  # bases before the downstream exon
                last_of_exon = off + (e - s)
                if up <= down:
                    return f"{label(last_of_exon)}+{up}"
                return f"{label(last_of_exon + 1)}-{down}"
        off += e - s + 1
    return None


def _shift_3prime(t, pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Move a pure insertion or deletion to its most 3' spelling on the transcript."""
    if (ref and alt) or not t.windows:
        return pos, ref, alt
    right = t.strand == "+"
    exonic = lambda g: t.exon_number(g) is not None
    inside = lambda lo, hi: exonic(lo) and t.exon_number(lo) == t.exon_number(hi)
    if ref:
        L = len(ref)
        while True:
            a, b = (_ref_at(t, pos), _ref_at(t, pos + L)) if right else (_ref_at(t, pos - 1), _ref_at(t, pos + L - 1))
            if a is None or b is None or a != b:
                break
            # HGVS exception to the 3' rule: a change that can be written in
            # the exon is not moved across the boundary into the intron
            n_pos = pos + (1 if right else -1)
            if inside(pos, pos + L - 1) and not inside(n_pos, n_pos + L - 1):
                break
            pos = n_pos
            ref = ref[1:] + ref[0] if right else ref[-1] + ref[:-1]
    else:
        while True:
            nxt = _ref_at(t, pos) if right else _ref_at(t, pos - 1)
            if nxt is None or nxt != (alt[0] if right else alt[-1]):
                break
            # the base before the insertion (on the transcript) stays exonic
            if exonic(pos - 1 if right else pos) and not exonic(pos if right else pos - 1):
                break
            pos += 1 if right else -1
            alt = alt[1:] + alt[0] if right else alt[-1] + alt[:-1]
    return pos, ref, alt


def coding_name(t, pos: int, ref: str, alt: str) -> Optional[str]:
    """c. name for trimmed alleles (one may be empty; an insertion sits between pos-1 and pos)."""
    pos, ref, alt = _shift_3prime(t, pos, ref, alt)
    plus = t.strand == "+"
    tx = (lambda s: s) if plus else _rc
    span = lambda lo, hi: (c_position(t, lo), c_position(t, hi)) if plus else (c_position(t, hi), c_position(t, lo))
    if not ref:                                   # insertion between pos-1 and pos
        L = len(alt)
        # duplication: the inserted bases repeat the reference just 5' of them on the transcript
        dup_lo, dup_hi = (pos - L, pos - 1) if plus else (pos, pos + L - 1)
        before = [_ref_at(t, g) for g in range(dup_lo, dup_hi + 1)]
        if None not in before and "".join(before) == alt:
            a, b = span(dup_lo, dup_hi)
            if a is None or b is None:
                return None
            return f"c.{a}dup" if L == 1 else f"c.{a}_{b}dup"
        a, b = span(pos - 1, pos)
        return None if a is None or b is None else f"c.{a}_{b}ins{tx(alt)}"
    lo, hi = pos, pos + len(ref) - 1
    a, b = span(lo, hi)
    if a is None or b is None:
        return None
    where = a if lo == hi else f"{a}_{b}"
    if not alt:
        return f"c.{where}del"
    if len(ref) == 1 and len(alt) == 1:
        return f"c.{a}{tx(ref)}>{tx(alt)}"
    if len(ref) == len(alt) and alt == _rc(ref):
        return f"c.{where}inv"
    return f"c.{where}delins{tx(alt)}"


def protein_name(t, pos: int, ref: str, alt: str, translate) -> Optional[str]:
    """p. name when the change lies wholly inside the coding sequence, else None."""
    plus = t.strand == "+"
    seq = t.seq
    if ref:
        idx = [t.cds_index(g) for g in range(pos, pos + len(ref))]
        if any(i is None for i in idx):
            return None
        at, del_len = min(idx), len(idx)
    else:
        a, b = t.cds_index(pos - 1), t.cds_index(pos)
        if a is None and b is None:
            return None
        if a is None or b is None:
            # between a coding exon and its intron: the exon is lengthened
            # (same reading as the consequence step); not at the very ends
            if t.exon_number(pos - 1 if a is None else pos) is not None:
                return None
            at = (b if b is not None else a + 1) if plus else (a if a is not None else b + 1)
            if not 0 < at < len(seq):
                return None
            del_len = 0
        else:
            at, del_len = (b if plus else a), 0
    new = alt if plus else _rc(alt)
    mut = seq[:at] + new + seq[at + del_len:]
    from .consequence import translate_changed
    old_p = translate(seq)
    new_p = translate_changed(seq, mut, at, del_len, len(new))
    stop = new_p.find("*")
    new_t = new_p if stop < 0 else new_p[:stop + 1]
    if new_t == old_p:
        k = at // 3
        return f"p.{_three(old_p[k])}{k + 1}="
    # everything before the changed codon is the reference protein by construction
    i, lim = min(at // 3, len(old_p), len(new_t)), min(len(old_p), len(new_t))
    while i < lim and old_p[i] == new_t[i]:
        i += 1
    if i == 0:
        return "p.Met1?"
    if i >= len(old_p):
        return None
    if old_p[i] == "*":                                     # the stop codon is changed: the protein runs on
        return f"p.Ter{i + 1}{_three(new_t[i])}ext*?" if i < len(new_t) else None
    if i < len(new_t) and new_t[i] == "*":                  # a new stop, whatever made it
        return f"p.{_three(old_p[i])}{i + 1}Ter"
    if (len(new) - del_len) % 3 != 0:                       # frameshift
        if i >= len(old_p):
            return None
        if i >= len(new_t):                                 # the shift starts in the last codons read
            return f"p.{_three(old_p[i])}{i + 1}fs"
        length = f"{stop - i + 1}" if stop >= 0 else "?"
        return f"p.{_three(old_p[i])}{i + 1}{_three(new_t[i])}fsTer{length}"
    s, lim = 0, min(len(old_p), len(new_t)) - i
    if len(new) == del_len and len(new_t) == len(old_p):
        s = max(0, min(lim, len(old_p) - (at + del_len + 2) // 3))      # an equal-length change leaves the rest as it was
    while s < lim and old_p[-1 - s] == new_t[-1 - s]:
        s += 1
    o, n = old_p[i:len(old_p) - s], new_t[i:len(new_t) - s]
    if n.startswith("*"):
        return f"p.{_three(old_p[i])}{i + 1}Ter"
    if "*" in o:                                            # the stop codon itself is changed
        return f"p.Ter{len(old_p)}{_three(n[:1])}ext*?" if n else None
    first, last = i + 1, i + len(o)
    rng = lambda: f"{_three(o[0])}{first}" if len(o) == 1 else f"{_three(o[0])}{first}_{_three(o[-1])}{last}"
    if len(o) == 1 and len(n) == 1:
        return f"p.{_three(o)}{first}{_three(n)}"
    if not n:
        return f"p.{rng()}del"
    if not o:
        L = len(n)
        if i >= L and old_p[i - L:i] == n:
            return f"p.{_three(n)}{i}dup" if L == 1 else f"p.{_three(n[0])}{i - L + 1}_{_three(n[-1])}{i}dup"
        return f"p.{_three(old_p[i - 1])}{i}_{_three(old_p[i])}{i + 1}ins{_three(n)}"
    return f"p.{rng()}delins{_three(n)}"
