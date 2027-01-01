"""Variants in the mitochondrial genome (chrM, written MT here).

The mitochondrial genome is not read like the rest. Its 13 protein genes use
their own genetic code (TGA is tryptophan, ATA is methionine, AGA and AGG
are stops), start at ATA, ATT or GTG as well as ATG, have no introns, and
several end in an incomplete stop codon (T or TA) that is finished when the
transcript gets its poly-A tail. The other 24 genes make transfer and
ribosomal RNA. Reading a mitochondrial variant with the nuclear code would
name the wrong amino acid, so these variants are answered here.

Names follow the mitochondrial convention: m.3243A>G on the reference
sequence NC_012920.1 (the chrM of GRCh38), with the protein change beside it
for the protein genes. Indels are named where the caller put them, not
shifted to the 3' end.

Gene data comes from the Ensembl GFF3 and coding-sequence files at ingest
(varanno.ingest.genemodels.add_mito) and sits beside the gene models as
mito.parquet.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from .consequence import CODON, SEVERITY, Consequence, revcomp

MITO_FILE = "mito.parquet"
REFERENCE = "NC_012920.1"

# NCBI translation table 2, vertebrate mitochondrial
CODON_MT = dict(CODON) | {"TGA": "W", "ATA": "M", "AGA": "*", "AGG": "*"}
STARTS = {"ATG", "ATA", "ATT", "ATC", "GTG"}
_THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
          "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
          "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Xaa"}
_KIND = {"Mt_tRNA": "transfer RNA", "Mt_rRNA": "ribosomal RNA"}


def translate_mt(seq: str) -> str:
    """Protein from a mitochondrial coding sequence, up to and including the
    first stop. An incomplete last codon is finished with A, as the poly-A
    tail does."""
    seq = seq.upper()
    seq += "A" * (-len(seq) % 3)
    out = []
    for i in range(0, len(seq), 3):
        a = CODON_MT.get(seq[i:i + 3], "X")
        out.append(a)
        if a == "*":
            break
    return "".join(out)


def genomic_name(pos: int, ref: str, alt: str) -> str:
    """m. name of a change already trimmed of shared bases."""
    if len(ref) == 1 and len(alt) == 1:
        return f"m.{pos}{ref}>{alt}"
    if not ref:
        return f"m.{pos - 1}_{pos}ins{alt}"
    span = f"{pos}" if len(ref) == 1 else f"{pos}_{pos + len(ref) - 1}"
    return f"m.{span}del" if not alt else f"m.{span}delins{alt}"


def _three(s: str) -> str:
    return "".join(_THREE.get(a, "Xaa") for a in s)


def protein_name(old: str, new: str, frameshift: bool) -> Optional[str]:
    """p. name from the reference and the changed protein (both end at their first stop)."""
    if new == old:
        return None
    i = 0
    while i < min(len(old), len(new)) and old[i] == new[i]:
        i += 1
    if i >= len(old):
        return None
    if old[i] == "*":
        return f"p.Ter{i + 1}{_three(new[i])}ext*?" if i < len(new) else None
    if i < len(new) and new[i] == "*":
        return f"p.{_three(old[i])}{i + 1}Ter"
    if frameshift:
        if i >= len(new):
            return f"p.{_three(old[i])}{i + 1}fs"
        stop = new.find("*", i)
        return f"p.{_three(old[i])}{i + 1}{_three(new[i])}fsTer{stop - i + 1 if stop >= 0 else '?'}"
    s = 0
    while s < min(len(old), len(new)) - i and old[-1 - s] == new[-1 - s]:
        s += 1
    gone, came = old[i:len(old) - s], new[i:len(new) - s]
    if len(gone) == 1 and len(came) == 1:
        return f"p.{_three(gone)}{i + 1}{_three(came)}"
    if not gone:
        if i == 0:
            return None
        return f"p.{_three(old[i - 1])}{i}_{_three(old[i])}{i + 1}ins{_three(came)}"
    span = f"{_three(gone[0])}{i + 1}" + (f"_{_three(gone[-1])}{i + len(gone)}" if len(gone) > 1 else "")
    return f"p.{span}del" if not came else f"p.{span}delins{_three(came)}"


class Mito:
    """The 37 mitochondrial genes and what a variant does to them."""

    def __init__(self, rows: list[dict]):
        self.genes = sorted(rows, key=lambda r: r["start"])
        for g in self.genes:
            if g.get("cds_seq"):
                g["protein"] = translate_mt(g["cds_seq"])

    @classmethod
    def load(cls, path: str | Path) -> "Mito":
        import pyarrow.parquet as pq
        return cls(pq.read_table(path).to_pylist())

    def annotate(self, pos: int, ref: str, alt: str) -> Consequence:
        """pos, ref, alt already trimmed of shared bases; an insertion sits between pos-1 and pos."""
        lo, hi = (pos, pos + len(ref) - 1) if ref else (pos - 1, pos)
        best = Consequence(hgvs_c=genomic_name(pos, ref, alt), note="mitochondrial non-coding region")
        others = []
        for g in self.genes:
            if g["end"] < lo or g["start"] > hi:
                continue
            c = self._one(g, pos, ref, alt)
            c.hgvs_c = best.hgvs_c
            if best.gene is None or SEVERITY[c.consequence] > SEVERITY[best.consequence]:
                if best.gene is not None:
                    others.append(best.gene)
                best = c
            else:
                others.append(c.gene)
        if others:
            best.note = (best.note + "; " if best.note else "") + "also inside " + ", ".join(others)
        return best

    def _one(self, g: dict, pos: int, ref: str, alt: str) -> Consequence:
        c = Consequence(gene=g["gene"], transcript=g["transcript"], consequence="other")
        seq = g.get("cds_seq")
        if not seq:
            c.note = f"in the {_KIND.get(g['biotype'], 'RNA')} gene {g['gene']}"
            return c
        end = pos + len(ref) - 1
        inside = g["start"] <= pos and end <= g["end"] if ref else g["start"] < pos <= g["end"]
        if not inside:
            c.note = f"runs over the edge of {g['gene']}: not interpreted"
            return c
        if g["strand"] == "+":
            at, new = pos - g["start"], alt
        else:
            at, new = (g["end"] - end) if ref else (g["end"] - pos + 1), revcomp(alt)
        mut = seq[:at] + new + seq[at + len(ref):]
        old_p, new_p = g["protein"], translate_mt(mut)
        n = len(old_p) - (1 if old_p.endswith("*") else 0)
        shift = (len(new) - len(ref)) % 3 != 0
        c.cds_pos, c.protein_pos, c.protein_len = at + 1, at // 3 + 1, n
        if mut[:3] != seq[:3]:
            if len(new) == len(ref) and mut[:3] in STARTS:
                c.consequence = "synonymous"
                c.note = f"start codon {seq[:3]} becomes {mut[:3]}, which also starts mitochondrial proteins"
                c.hgvs_p = "p.Met1="
            else:
                c.consequence, c.lof_type, c.frac_lost, c.hgvs_p = "start_lost", "start_loss", 1.0, "p.Met1?"
            return c
        i = 0
        while i < min(len(old_p), len(new_p)) and old_p[i] == new_p[i]:
            i += 1
        c.hgvs_p = protein_name(old_p, new_p, shift)
        if new_p == old_p:
            c.consequence = "synonymous"
            c.hgvs_p = f"p.{_three(old_p[at // 3])}{at // 3 + 1}=" if at // 3 < len(old_p) else None
        elif i >= n:                                   # the first change is the stop codon itself
            c.consequence, c.protein_pos = "stop_lost", i + 1
        elif shift:
            c.consequence, c.lof_type, c.frac_lost = "frameshift", "frameshift", round(1 - min(i, n) / n, 4)
            c.protein_pos = i + 1
        elif i < len(new_p) and new_p[i] == "*" and i < n:
            c.consequence, c.lof_type, c.frac_lost = "stop_gained", "nonsense", round(1 - i / n, 4)
            c.protein_pos = i + 1
        elif len(new) == len(ref):
            c.consequence, c.protein_pos = "missense", i + 1
            if len(old_p) == len(new_p) and old_p[i + 1:] == new_p[i + 1:]:
                c.aa_change = f"{old_p[i]}{i + 1}{new_p[i]}"
        else:
            c.consequence = "inframe_insertion" if len(new) > len(ref) else "inframe_deletion"
            c.protein_pos = i + 1
        return c
