"""Transcript consequences on MANE Select transcripts.

A small, dependency-free consequence caller. It answers what the classifier
needs: which gene, what the variant does to the coding sequence, and for
loss-of-function candidates, whether the truncated transcript is expected to
be removed by nonsense-mediated decay (NMD) and how much protein is lost.

It works from the coding sequence stored in the gene-model bundle, so no
genome FASTA is needed. It does not model UTR, regulatory or deep-intronic
effects; those come out as "other".
"""
from __future__ import annotations

from bisect import bisect_right
from functools import lru_cache
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Optional

import pyarrow.parquet as pq

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[16 * i + 4 * j + k] for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}
_COMP = str.maketrans("ACGTN", "TGCAN")
FLANK = 60            # reference bases stored either side of each exon (set at ingest)
NMD_BOUNDARY_NT = 50  # a stop more than this far before the last junction triggers NMD


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _aa(codon: str) -> str:
    a = CODON.get(codon)
    if a is not None:
        return a
    # "tga" in lower case marks a selenocysteine codon of the reference
    # (see Transcript); any other mix of cases is read as ordinary bases
    return "U" if codon == "tga" else CODON.get(codon.upper(), "X")


def _translate(seq: str) -> str:
    get = CODON.get
    out = [get(seq[i:i + 3]) for i in range(0, len(seq) - len(seq) % 3, 3)]
    if None in out:                                   # lower case or an unknown base: the careful path
        return "".join(_aa(seq[i:i + 3]) for i in range(0, len(seq) - len(seq) % 3, 3))
    return "".join(out)


_translate_cached = lru_cache(maxsize=4096)(_translate)


def translate(seq: str) -> str:
    # whole coding sequences are translated again for every variant in the
    # gene, so those are remembered; short pieces are not worth the look-up
    return _translate_cached(seq) if len(seq) > 60 else _translate(seq)


def translate_changed(seq: str, mut: str, at: int, del_len: int, new_len: int) -> str:
    """Protein of `mut`, which is `seq` with del_len bases at `at` replaced by
    new_len bases. The part before the change is taken from the reference
    protein, and for an equal-length change the part after it as well."""
    ref = translate(seq)
    k = at // 3
    if new_len == del_len:
        k2 = (at + del_len + 2) // 3
        return ref[:k] + _translate(mut[3 * k:3 * k2]) + ref[k2:]
    return ref[:k] + _translate(mut[3 * k:])


def mark_selenocysteine(cds: str) -> str:
    """Lower-case every in-frame TGA before the last codon.

    Twenty-five human genes (SELENON, GPX4, TXNRD1 ...) read an internal TGA
    as selenocysteine. Read as a stop it would end the protein there: every
    later change would be misnamed and decay wrongly predicted. The marked
    codon translates to U (Sec) while it is intact and in frame; once a
    variant changes it or shifts the frame it is read as ordinary bases."""
    out = []
    last = len(cds) - len(cds) % 3 - 3
    for i in range(0, len(cds), 3):
        c = cds[i:i + 3]
        out.append(c.lower() if c == "TGA" and i < last else c)
    return "".join(out)


# How far before a transcript's first base a variant is still given that gene,
# as "upstream". Covers core promoters (the TERT promoter hotspots are 66 and
# 88 bases out); nothing is predicted about the effect.
UPSTREAM_WINDOW = 500
_SITE = ("splice_donor", "splice_acceptor")
_COMP = str.maketrans("ACGT", "TGCA")


@dataclass
class Consequence:
    gene: Optional[str] = None
    transcript: Optional[str] = None
    consequence: str = "intergenic"
    cds_pos: Optional[int] = None       # 1-based position of the first changed coding base
    protein_pos: Optional[int] = None   # 1-based codon number
    protein_len: Optional[int] = None
    aa_change: Optional[str] = None     # e.g. V600E, R213*, for single-codon substitutions
    lof_type: Optional[str] = None      # nonsense | frameshift | splice | start_loss
    nmd: Optional[str] = None           # predicted | escape
    frac_lost: Optional[float] = None   # fraction of the protein removed or altered
    exon: Optional[str] = None          # "3/11", coding and non-coding exons counted
    intron_offset: Optional[int] = None  # intronic: +n bases after the donor exon, -n before the acceptor exon
    exon_edge: Optional[int] = None      # exonic: +n = n-th base from the donor end, -n = n-th from the acceptor end
    refseq: Optional[str] = None         # the MANE RefSeq transcript identical to `transcript`, NM_004333.6
    hgvs_c: Optional[str] = None         # c.1799T>A, on `transcript`
    hgvs_p: Optional[str] = None         # p.Val600Glu
    other_coding: Optional[bool] = None  # not coding here, but inside the coding sequence of another transcript
    repeat_copies: Optional[int] = None  # in-frame indel: tandem copies of the inserted or deleted sequence already in the reference
    note: Optional[str] = None

    def to_dict(self) -> dict:
        return asdict(self)


class Transcript:
    __slots__ = ("id", "gene", "chrom", "strand", "start", "end", "exons", "cds", "seq", "windows", "_utr5")

    def __init__(self, r: dict):
        self.id, self.gene, self.chrom, self.strand = r["transcript"], r["gene"], r["chrom"], r["strand"]
        self.start, self.end = r["tx_start"], r["tx_end"]
        self.exons = list(zip(r["exon_starts"], r["exon_ends"]))
        self.cds = list(zip(r["cds_starts"], r["cds_ends"]))
        self.seq = mark_selenocysteine(r["cds_seq"])
        w = r.get("exon_window_seqs")
        # (genomic position of the first base, sequence) per exon, or None
        self.windows = None
        if w:
            # (genomic position of the first base, sequence) per exon
            self.windows = [(max(1, s - FLANK), x) for (s, _), x in zip(self.exons, w)]
        # exons and CDS in transcript order
        ex = self.exons if self.strand == "+" else self.exons[::-1]
        first_cds = self.cds[0] if self.strand == "+" else self.cds[-1]
        utr5 = 0
        for s, e in ex:
            if s <= (first_cds[0] if self.strand == "+" else first_cds[1]) <= e:
                utr5 += (first_cds[0] - s) if self.strand == "+" else (e - first_cds[1])
                break
            utr5 += e - s + 1
        self._utr5 = utr5

    # --- coordinate helpers -------------------------------------------------
    def cds_index(self, pos: int) -> Optional[int]:
        """0-based index into the CDS sequence for a genomic position, or None."""
        off = 0
        segs = self.cds if self.strand == "+" else self.cds[::-1]
        for s, e in segs:
            if s <= pos <= e:
                return off + (pos - s if self.strand == "+" else e - pos)
            off += e - s + 1
        return None

    def tx_exons(self) -> list[tuple[int, int]]:
        return self.exons if self.strand == "+" else self.exons[::-1]

    def splice_position(self, lo: int, hi: int) -> tuple[Optional[int], Optional[int]]:
        """(intron_offset, exon_edge) of the bases lo..hi against the nearest exon junction.

        Written as in HGVS: an intronic base is +n after the exon before it
        (donor side) or -n before the exon after it (acceptor side). For an
        exonic change, exon_edge is +n when its nearest base is the n-th from
        the donor end of the exon and -n when it is the n-th from the acceptor
        end. The outer ends of the first and last exon are not junctions.
        """
        last = len(self.exons) - 1
        exonic, intronic = [], []
        for i, (s, e) in enumerate(self.exons):
            left_donor, right_donor = self.strand == "-", self.strand == "+"
            if lo <= e and hi >= s:
                if i > 0:
                    exonic.append((max(lo, s) - s + 1, left_donor))
                if i < last:
                    exonic.append((e - min(hi, e) + 1, right_donor))
            else:
                if i > 0 and hi < s:
                    intronic.append((s - hi, left_donor))
                if i < last and lo > e:
                    intronic.append((lo - e, right_donor))
        if any(lo <= e and hi >= s for s, e in self.exons):
            if not exonic:
                return None, None
            d, donor = min(exonic)
            return None, d if donor else -d
        if not intronic:
            return None, None
        d, donor = min(intronic)
        return (d if donor else -d), None

    def exon_number(self, pos: int) -> Optional[int]:
        for n, (s, e) in enumerate(self.tx_exons(), 1):
            if s <= pos <= e:
                return n
        return None

    def last_junction_cds(self) -> Optional[int]:
        """CDS offset (0-based, may exceed the CDS) of the last exon-exon junction."""
        ex = self.tx_exons()
        if len(ex) < 2:
            return None
        return sum(e - s + 1 for s, e in ex[:-1]) - self._utr5

    def exon_cds_span(self, n: int) -> Optional[tuple[int, int]]:
        """Half-open CDS range covered by transcript exon n (1-based), or None."""
        s, e = self.tx_exons()[n - 1]
        idx = [i for i in (self._first_cds_in(s, e), self._last_cds_in(s, e)) if i is not None]
        if len(idx) < 2:
            return None
        return min(idx), max(idx) + 1

    def _first_cds_in(self, s, e):
        for cs, ce in self.cds:
            lo, hi = max(s, cs), min(e, ce)
            if lo <= hi:
                return self.cds_index(lo)
        return None

    def _last_cds_in(self, s, e):
        for cs, ce in self.cds:
            lo, hi = max(s, cs), min(e, ce)
            if lo <= hi:
                return self.cds_index(hi)
        return None


class GeneModels:
    """Transcripts indexed by chromosome for overlap queries."""

    def __init__(self, rows: list[dict], other_cds: Optional[list[dict]] = None):
        self.refseq: dict[str, str] = {}
        self.path: Optional[str] = None
        self.mito = None                            # varanno.mito.Mito, when the bundle holds the mitochondrial genes
        # merged coding regions of the transcripts that are not loaded, per chromosome
        self._other: Optional[dict[str, tuple[list[int], list[int]]]] = None
        if other_cds is not None:
            self._other = {}
            for r in sorted(other_cds, key=lambda r: (r["chrom"], r["start"])):
                st, en = self._other.setdefault(r["chrom"], ([], []))
                st.append(r["start"])
                en.append(r["end"])
        self.by_chrom: dict[str, list[Transcript]] = {}
        for r in rows:
            self.by_chrom.setdefault(r["chrom"], []).append(Transcript(r))
        self._starts, self._maxlen = {}, {}
        for c, ts in self.by_chrom.items():
            ts.sort(key=lambda t: t.start)
            self._starts[c] = [t.start for t in ts]
            self._maxlen[c] = max(t.end - t.start for t in ts)

    @classmethod
    def load(cls, parquet_path: str | Path) -> "GeneModels":
        other = Path(parquet_path).with_name("other_cds.parquet")
        gm = cls(pq.read_table(parquet_path).to_pylist(), pq.read_table(other).to_pylist() if other.exists() else None)
        pairs = Path(parquet_path).with_name("refseq.parquet")
        if pairs.exists():                          # MANE RefSeq transcript for each Ensembl one
            gm.refseq = {r["transcript"]: r["refseq"] for r in pq.read_table(pairs).to_pylist()}
        mito = Path(parquet_path).with_name("mito.parquet")
        if mito.exists():                           # the mitochondrial genome has its own genetic code
            from .mito import Mito
            gm.mito = Mito.load(mito)
        gm.path = str(parquet_path)                 # lets worker processes load their own copy
        return gm

    def in_other_coding(self, chrom: str, lo: int, hi: int) -> Optional[bool]:
        """True if lo..hi touches coding sequence of a transcript that is not loaded; None if unknown."""
        if self._other is None:
            return None
        st, en = self._other.get(chrom, ([], []))
        i = bisect_right(st, hi) - 1
        return i >= 0 and en[i] >= lo

    def overlapping(self, chrom: str, start: int, end: int) -> list[Transcript]:
        ts = self.by_chrom.get(chrom)
        if not ts:
            return []
        starts = self._starts[chrom]
        hi = bisect_right(starts, end)
        lo = bisect_right(starts, start - self._maxlen[chrom] - 1)
        return [t for t in ts[lo:hi] if t.end >= start]

    def upstream_of(self, chrom: str, start: int, end: int) -> Optional[tuple[Transcript, int]]:
        """The transcript whose start lies within UPSTREAM_WINDOW bases after
        this stretch on its own strand, with the distance to it. Only asked for
        variants that no transcript overlaps."""
        best = None
        for t in self.overlapping(chrom, start - UPSTREAM_WINDOW, end + UPSTREAM_WINDOW):
            dist = t.start - end if t.strand == "+" else start - t.end
            if 0 < dist <= UPSTREAM_WINDOW and (best is None or dist < best[1]):
                best = (t, dist)
        return best

    def annotate(self, chrom: str, pos: int, ref: str, alt: str) -> Consequence:
        """Most severe consequence across the overlapping transcripts."""
        # strip the shared leading bases (the VCF anchor base of an indel)
        while ref and alt and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
        while ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        end = pos + len(ref) - 1 if ref else pos  # insertion sits between pos-1 and pos
        best, best_t = Consequence(), None
        if not ref and not alt:
            return best                           # reference and alternate are the same: nothing changes
        if set(ref + alt) - set("ACGT"):
            # <DEL>, <NON_REF>, *, a breakend or an N: not a sequence that can
            # be translated. Reading it as bases would invent a frameshift.
            hit = self.overlapping(chrom, pos, max(pos, end))
            best.consequence = "other"
            best.gene = hit[0].gene if hit else None
            best.transcript = hit[0].id if hit else None
            best.note = "symbolic or ambiguous allele: not interpreted"
            return best
        if chrom == "MT" and self.mito is not None:
            return self.mito.annotate(pos, ref, alt)
        for t in self.overlapping(chrom, pos - (0 if ref else 1), end):
            c, spell = _one(t, pos, ref, alt), (pos, ref, alt)
            if (not ref or not alt) and SEVERITY[c.consequence] >= SEVERITY["splice_region"]:
                # An indel in a repeat has several equivalent spellings. If one
                # of them leaves the exon and its splice site untouched, the
                # sequence is untouched there, so the mildest spelling is right.
                # A spelling that leaves the splice site alone shows its two
                # bases are still there, so a splice-site reading of the same
                # change is never kept, even when the other reading (a
                # frameshift in the exon) ranks as more severe.
                for p2, r2, a2 in equivalents(t, pos, ref, alt):
                    c2 = _one(t, p2, r2, a2)
                    was_site, is_site = c.consequence in _SITE, c2.consequence in _SITE
                    if (was_site and not is_site) or (was_site == is_site and SEVERITY[c2.consequence] < SEVERITY[c.consequence]):
                        why = ("indel in a repeat beside a splice site: the site's two bases are kept, so it is read inside the exon"
                               if was_site and not is_site else "indel in a repeat, read at its mildest equivalent position")
                        c, spell = c2, (p2, r2, a2)
                        c.note = (c.note + "; " if c.note else "") + why
            c.intron_offset, c.exon_edge = t.splice_position(pos - (0 if ref else 1), end)
            if SEVERITY.get(c.consequence, 0) > SEVERITY.get(best.consequence, -1):
                best, best_t, best_spell = c, t, spell
        if best_t is None and best.consequence == "intergenic":
            up = self.upstream_of(chrom, pos - (0 if ref else 1), end)
            if up is not None:
                t, dist = up
                best = Consequence(gene=t.gene, transcript=t.id, consequence="upstream", refseq=self.refseq.get(t.id),
                                   note=f"{dist} bases before the start of the transcript: promoter region, effect not predicted")
                if len(ref) == 1 and len(alt) == 1:
                    comp = (lambda b: b) if t.strand == "+" else (lambda b: b.translate(_COMP))
                    best.hgvs_c = f"c.-{t._utr5 + dist}{comp(ref)}>{comp(alt)}"
        if best_t is not None:
            from .hgvs import coding_name, protein_name
            best.refseq = self.refseq.get(best_t.id)
            best.hgvs_c = coding_name(best_t, *best_spell)
            if best.consequence not in ("splice_donor", "splice_acceptor"):
                best.hgvs_p = protein_name(best_t, *best_spell, translate)
            if best.consequence in ("inframe_insertion", "inframe_deletion") and (not ref or not alt) and best_t.windows:
                # every unit of length L the indel can slide by is one more copy beside it
                L = len(ref) or len(alt)
                best.repeat_copies = len(equivalents(best_t, pos, ref, alt)) // L + (1 if ref else 0)
        # asked only where this transcript is not coding; a shared coding exon
        # read in another frame by another transcript is not looked for
        if best.consequence in ("intergenic", "other", "intron", "utr") or (best.consequence == "splice_region" and best.intron_offset is not None):
            best.other_coding = self.in_other_coding(chrom, pos - (0 if ref else 1), end)
        return best


def equivalents(t: "Transcript", pos: int, ref: str, alt: str) -> list[tuple[int, str, str]]:
    """Other positions at which the same pure insertion or deletion can be
    written, using the reference around the transcript's exons."""
    if not t.windows:
        return []
    L = len(ref) or 1
    win = next(((w0, w) for w0, w in t.windows if w0 < pos and pos + L < w0 + len(w)), None)
    if win is None:
        return []
    w0, w = win
    at = lambda p: w[p - w0]          # reference base at genomic position p
    lo_ok, hi_ok = w0 + 1, w0 + len(w) - 2
    out = []
    if ref:                            # deletion of ref at pos .. pos+L-1
        p = pos
        while p + L <= hi_ok and at(p) == at(p + L):
            p += 1
            out.append((p, w[p - w0:p - w0 + L], ""))
        p = pos
        while p - 1 >= lo_ok and at(p - 1) == at(p + L - 1):
            p -= 1
            out.append((p, w[p - w0:p - w0 + L], ""))
    else:                              # insertion of alt between pos-1 and pos
        p, a = pos, alt
        while p <= hi_ok and a[0] == at(p):
            p, a = p + 1, a[1:] + a[0]
            out.append((p, "", a))
        p, a = pos, alt
        while p - 1 >= lo_ok and a[-1] == at(p - 1):
            p, a = p - 1, a[-1] + a[:-1]
            out.append((p, "", a))
    return out


SEVERITY = {k: n for n, k in enumerate(
    ["intergenic", "upstream", "other", "intron", "utr", "synonymous", "splice_region", "inframe_insertion", "inframe_deletion",
     "missense", "stop_lost", "start_lost", "splice_acceptor", "splice_donor", "frameshift", "stop_gained"])}


# canonical splice dinucleotides as they read on the forward genomic strand
_CANON_SITE = {("right", "+"): "GT", ("right", "-"): "CT", ("left", "+"): "AG", ("left", "-"): "AC"}


def _site_kept(kind: str, strand: str, inserted: str) -> bool:
    """An insertion between the two splice bases keeps the site when the base
    it puts next to the exon is the canonical one."""
    canon = _CANON_SITE[(kind, strand)]
    return inserted[0] == canon[1] if kind == "right" else inserted[-1] == canon[0]


def _truncation(t: Transcript, new_cds: str, first_changed: int, c: Consequence, junction: Optional[int]) -> None:
    """Fill nmd and frac_lost for a coding sequence that now stops early."""
    prot = translate(new_cds)
    stop = prot.find("*")
    plen = len(t.seq) // 3 - 1
    c.frac_lost = round(max(0.0, 1 - (first_changed // 3) / plen), 4) if plen else None
    if stop < 0:
        # reads through the end of the known coding sequence
        c.nmd, c.note = "escape", "no stop codon within the coding sequence after the change"
        return
    stop_end = stop * 3 + 3
    if junction is None:
        c.nmd, c.note = "escape", "single-exon transcript"
    elif junction - stop_end > NMD_BOUNDARY_NT:
        c.nmd = "predicted"
    else:
        c.nmd = "escape"
        c.note = "stop in the last exon or the last 50 bases of the one before"


def _one(t: Transcript, pos: int, ref: str, alt: str) -> Consequence:
    c = Consequence(gene=t.gene, transcript=t.id, consequence="other", protein_len=len(t.seq) // 3 - 1)
    ins = not ref
    lo, hi = (pos - 1, pos) if ins else (pos, pos + len(ref) - 1)
    ex = t.tx_exons()
    n_ex = len(ex)
    cds_lo, cds_hi = t.cds[0][0], t.cds[-1][1]

    # --- canonical splice sites: the two intronic bases beside each exon ----
    for n, (s, e) in enumerate(ex, 1):
        for site_lo, site_hi, kind in ((e + 1, e + 2, "right"), (s - 2, s - 1, "left")):
            if (n == 1 and ((kind == "left") == (t.strand == "+"))) or (n == n_ex and ((kind == "right") == (t.strand == "+"))):
                continue  # outside the transcript, not an intron
            hit = (lo >= site_lo and hi <= site_hi) if ins else (lo <= site_hi and hi >= site_lo)
            if not hit:
                continue
            donor = (kind == "right") == (t.strand == "+")
            if ins and _site_kept(kind, t.strand, alt):
                c.consequence = "splice_region"
                c.note = "insertion inside the splice site that leaves the canonical two bases in place"
                return c
            c.consequence = "splice_donor" if donor else "splice_acceptor"
            c.exon = f"{n}/{n_ex}"
            coding_intron = cds_lo < site_lo and site_hi < cds_hi
            if coding_intron:
                _splice_lof(t, n, c)
            else:
                c.note = "splice site in an untranslated region"
            return c

    # --- coding sequence -----------------------------------------------------
    touches_cds = any(lo <= ce and hi >= cs for cs, ce in t.cds) if not ins else any(cs < pos <= ce or (cs <= pos - 1 < ce) for cs, ce in t.cds)
    edge_note = None
    if ins and not touches_cds:
        # An insertion exactly between a coding exon and its intron. The two
        # splice-site bases are still in place, so the inserted bases lengthen
        # the exon: a coding change, not an untranslated one.
        left_coding, right_coding = t.cds_index(pos - 1) is not None, t.cds_index(pos) is not None
        left_exonic, right_exonic = t.exon_number(pos - 1) is not None, t.exon_number(pos) is not None
        if (left_coding and not right_exonic) or (right_coding and not left_exonic):
            a, b = t.cds_index(pos - 1), t.cds_index(pos)
            at0 = (b if b is not None else a + 1) if t.strand == "+" else (a if a is not None else b + 1)
            kind = "right" if t.exon_number(pos - 1) is not None else "left"      # which side of the exon the intron is on
            canon = _CANON_SITE[(kind, t.strand)]
            if (alt[:2] if kind == "right" else alt[-2:]) == canon:
                # the inserted bases themselves begin (or end) with the splice
                # dinucleotide, so a site sits where it always did and the
                # old one a few bases further: which is used needs RNA data
                c.consequence = "splice_region"
                c.note = "insertion at the exon edge that itself carries the splice-site bases: effect on splicing uncertain"
                return c
            if 0 < at0 < len(t.seq):
                touches_cds, edge_note = True, "insertion at the exon edge, read as lengthening the exon"
            else:
                # before the start codon or after the stop codon: not coding
                c.consequence = "splice_region"
                return c
    if not touches_cds:
        in_exon = any(lo <= e and hi >= s for s, e in ex)
        if in_exon:
            c.consequence = "utr"
        else:
            near = any(0 < s - hi <= 8 or 0 < lo - e <= 8 for s, e in ex)
            c.consequence = "splice_region" if near else "intron"
        return c
    # position of the change in the coding sequence, in transcript direction
    if ins:
        a, b = t.cds_index(pos - 1), t.cds_index(pos)
        if t.strand == "+":
            at = b if b is not None else a + 1
        else:
            at = a if a is not None else b + 1
        del_len, new = 0, alt if t.strand == "+" else revcomp(alt)
    else:
        idx = sorted(i for i in (t.cds_index(p) for p in range(lo, hi + 1)) if i is not None)
        at, del_len = idx[0], len(idx)
        new = alt if t.strand == "+" else revcomp(alt)
        if del_len != len(ref):
            # runs past the end of the coding sequence into a UTR
            if len(alt) == len(ref):
                keep = [t.cds_index(p) is not None for p in range(lo, hi + 1)]
                sub = "".join(ch for ch, k in zip(alt, keep) if k)
                new = sub if t.strand == "+" else revcomp(sub)
            else:
                c.cds_pos, c.protein_pos = at + 1, at // 3 + 1
                c.consequence = "start_lost" if at < 3 else "stop_lost"
                c.lof_type = "start_loss" if at < 3 else None
                c.note = "deletion or insertion runs past the end of the coding sequence"
                return c
    seq = t.seq
    mut = seq[:at] + new + seq[at + del_len:]
    c.cds_pos, c.protein_pos = at + 1, at // 3 + 1
    c.note = edge_note
    exon_pos = pos if not ins else (pos if t.exon_number(pos) else pos - 1)
    en = t.exon_number(exon_pos if not ins else exon_pos) or t.exon_number(hi)
    if en:
        c.exon = f"{en}/{n_ex}"
    junction = t.last_junction_cds()

    # start codon changed (37 MANE Select transcripts start at a codon other than ATG)
    if at < 3 and mut[:3] != seq[:3] and translate(mut[:3]) != "M":
        c.consequence, c.lof_type = "start_lost", "start_loss"
        nxt = translate(seq).find("M", 1)
        c.frac_lost = round(nxt / c.protein_len, 4) if nxt > 0 and c.protein_len else None
        c.note = f"next in-frame methionine at codon {nxt + 1}" if nxt > 0 else "no downstream in-frame methionine"
        return c

    if len(new) != del_len:
        # An insertion or deletion in or beside the stop codon can leave the
        # protein exactly as it was (p.Ter=). That is not a truncation.
        new_prot = translate_changed(seq, mut, at, del_len, len(new))
        k = new_prot.find("*")
        if k >= 0 and new_prot[:k + 1] == translate(seq):
            c.consequence, c.note = "synonymous", "the protein is unchanged: the stop codon is kept"
            return c

    if (len(new) - del_len) % 3 != 0:
        c.consequence, c.lof_type = "frameshift", "frameshift"
        if translate(mut[at - at % 3:at - at % 3 + 3]) == "*":
            c.consequence, c.lof_type = "stop_gained", "nonsense"  # the shift itself makes a stop
        _truncation(t, mut, at, c, None if junction is None else junction + len(new) - del_len)
        return c

    old_p, new_p = translate(seq), translate_changed(seq, mut, at, del_len, len(new))
    if len(new) == del_len:  # substitution
        first = at // 3
        last = (at + del_len - 1) // 3
        o, n_ = old_p[first:last + 1], new_p[first:last + 1]
        if o == n_:
            c.consequence = "synonymous"
            near_edge = any(abs(p - b) <= 2 for p in (lo, hi) for s, e in ex for b in (s, e))
            if near_edge:
                c.consequence = "splice_region"
            return c
        if "*" in n_ and "*" not in o:
            c.consequence, c.lof_type = "stop_gained", "nonsense"
            k = first + n_.index("*")
            c.protein_pos = k + 1
            if first == last:
                c.aa_change = f"{o}{k + 1}*"
            _truncation(t, mut, k * 3, c, junction)
            return c
        if "*" in o:
            c.consequence = "stop_lost"
            return c
        c.consequence = "missense"
        if first == last:
            c.aa_change = f"{o}{first + 1}{n_}"
        else:
            d = [i for i in range(len(o)) if o[i] != n_[i]]
            if len(d) == 1:
                c.protein_pos = first + d[0] + 1
                c.aa_change = f"{o[d[0]]}{first + d[0] + 1}{n_[d[0]]}"
        return c

    # in-frame insertion or deletion
    stop_new = new_p.find("*")
    if stop_new < 0:
        c.consequence = "stop_lost"
        return c
    if stop_new < len(new_p) - 1:
        c.consequence, c.lof_type = "stop_gained", "nonsense"
        c.protein_pos = stop_new + 1
        _truncation(t, mut, stop_new * 3, c, None if junction is None else junction + len(new) - del_len)
        return c
    c.consequence = "inframe_insertion" if len(new) > del_len else "inframe_deletion"
    return c


def _splice_lof(t: Transcript, exon_n: int, c: Consequence) -> None:
    """Predict the effect of losing a splice site as skipping of that exon."""
    c.lof_type = "splice"
    n_ex = len(t.tx_exons())
    span = t.exon_cds_span(exon_n)
    plen = c.protein_len or 1
    if span is None:
        c.lof_type, c.note = None, "exon is not coding"
        return
    a, b = span
    if a == 0:
        c.nmd, c.frac_lost = "escape", round(min(1.0, (b // 3) / plen), 4)
        c.note = "exon holds the start codon; effect on the protein is uncertain"
        c.lof_type = "splice_first_exon"
        return
    if exon_n == n_ex or b >= len(t.seq):
        c.nmd, c.frac_lost = "escape", round((len(t.seq) - a) / 3 / plen, 4)
        c.note = "last coding exon; a truncated or extended protein is expected, not decay"
        return
    skipped = t.seq[:a] + t.seq[b:]
    if (b - a) % 3 == 0:
        c.nmd, c.frac_lost = "inframe", round((b - a) / 3 / plen, 4)
        c.note = f"skipping exon {exon_n} keeps the reading frame"
        return
    junction = t.last_junction_cds()
    _truncation(t, skipped, a, c, None if junction is None else junction - (b - a))
    c.note = (c.note + "; " if c.note else "") + f"skipping exon {exon_n} shifts the reading frame"
