"""Is this VCF on GRCh38?

Every position in the engine is GRCh38. A GRCh37 (hg19) file read as GRCh38
is not an error any later step can see: each variant simply lands on another
base, usually in the same gene a few thousand bases away, and gets a
consequence, a frequency and a class that belong to something else. Two
checks, both made before anything is annotated:

1. The header. Callers write the length of every contig; chromosome 1 is
   248,956,422 bases in GRCh38 and 249,250,621 in GRCh37.
2. The reference alleles. By definition REF is the base of the reference at
   that position, so on the right build essentially every single-base REF
   agrees with it. They are compared with the genome file, or without one
   with the reference the gene models keep around exons.
"""
from __future__ import annotations

import re

from .normalize import norm_chrom
from .vcf import open_text

GRCH38 = {"1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259, "6": 170805979, "7": 159345973,
          "8": 145138636, "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718,
          "15": 101991189, "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167, "21": 46709983,
          "22": 50818468, "X": 156040895, "Y": 57227415}
# enough to name the build in the message; any length that is not GRCh38's is refused
OTHER = {249250621: "GRCh37 (hg19, b37)", 247249719: "NCBI36 (hg18)", 248387328: "T2T-CHM13v2.0"}

MIN_CHECKED = 20           # fewer single-base REF alleles than this with a known reference base: no verdict
MIN_AGREEMENT = 0.95       # measured: 100.00% on GRCh38 exomes from four callers and three tumour callers, 25% on a GRCh37 file
MAX_CHECKED = 5000
MAX_LOOKUPS = 300000

_CONTIG = re.compile(r"^##contig=<.*?\bID=([^,>]+).*?\blength=(\d+)")


class WrongBuild(ValueError):
    pass


def header_verdict(vcf) -> dict:
    """Compare the header's contig lengths with GRCh38. Raises WrongBuild on a
    chromosome of another length."""
    seen, bad = 0, []
    with open_text(vcf) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            m = _CONTIG.match(line)
            if not m:
                continue
            c = norm_chrom(m.group(1))
            if c in GRCH38:
                seen += 1
                if int(m.group(2)) != GRCH38[c]:
                    bad.append((m.group(1), int(m.group(2))))
    if bad:
        name, length = bad[0]
        build = OTHER.get(length if norm_chrom(name) == "1" else -1)
        raise WrongBuild(
            f"this VCF is not on GRCh38: its header gives contig {name} a length of {length:,}, GRCh38 has {GRCH38[norm_chrom(name)]:,}"
            + (f" (that length is {build})" if build else "") + f"; {len(bad)} of {seen} chromosomes differ. "
            "Every source here is GRCh38. Convert the file (lift over, then re-normalise) or call the sample again on GRCh38.")
    return {"header_contigs_checked": seen, "header": "contig lengths are GRCh38" if seen else "no contig lengths in the header"}


class RefCheck:
    """Collects agreement of single-base REF alleles with the reference while the VCF is read."""

    def __init__(self, ref_fetch):
        self.fetch, self.checked, self.agree, self.lookups, self.examples = ref_fetch, 0, 0, 0, []

    def see(self, chrom: str, pos: int, ref: str) -> None:
        if self.fetch is None or len(ref) != 1 or self.checked >= MAX_CHECKED or self.lookups >= MAX_LOOKUPS:
            return
        c = norm_chrom(chrom)
        if c not in GRCH38:
            return                                   # the mitochondrion has had more than one reference within one build
        self.lookups += 1
        base = (self.fetch(c, pos) or "").upper()
        if base not in ("A", "C", "G", "T"):
            return
        self.checked += 1
        if base == ref.upper():
            self.agree += 1
        elif len(self.examples) < 3:
            self.examples.append(f"{chrom}:{pos} REF {ref}, GRCh38 has {base}")

    def verdict(self) -> dict:
        out = {"reference_alleles_checked": self.checked, "reference_alleles_agreeing": self.agree}
        if self.checked < MIN_CHECKED:
            out["reference_alleles"] = "too few to judge the genome build" if self.fetch is not None else "not checked: no genome file and no gene models"
            return out
        share = self.agree / self.checked
        if share < MIN_AGREEMENT:
            raise WrongBuild(
                f"this VCF does not look like GRCh38: only {self.agree} of {self.checked} single-base reference alleles "
                f"({share:.0%}) are the GRCh38 base at their position (e.g. {'; '.join(self.examples)}). "
                "A file on GRCh37/hg19 gives about a quarter. Every source here is GRCh38: convert the file or call the sample again on GRCh38.")
        out["reference_alleles"] = f"{share:.2%} agree with GRCh38"
        return out
