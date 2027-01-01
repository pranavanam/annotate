"""Reference bases for left-aligning insertions and deletions.

Two sources: an indexed genome FASTA (.fai beside it), or the reference kept
in the gene models for every exon and 60 bases either side. The second needs
no extra file and covers the regions where a shifted indel changes a result.
"""
from __future__ import annotations

from pathlib import Path

from .normalize import norm_chrom


class Genome:
    """Random access to an indexed FASTA, one base at a time with a small cache."""

    def __init__(self, fasta: str | Path):
        fai = Path(str(fasta) + ".fai")
        if not fai.exists():
            raise FileNotFoundError(f"{fai} not found: index the genome first (samtools faidx)")
        self.index = {}
        for line in fai.read_text().splitlines():
            name, length, offset, bases, width = line.split("\t")[:5]
            self.index[norm_chrom(name)] = (int(length), int(offset), int(bases), int(width))
        self.fh = open(fasta, "rb")
        self._chunk: tuple[str, int, bytes] | None = None

    def base(self, chrom: str, pos: int) -> str:
        e = self.index.get(norm_chrom(chrom))
        if e is None or pos < 1 or pos > e[0]:
            return ""
        c = self._chunk
        if c is None or c[0] != chrom or not (c[1] <= pos < c[1] + len(c[2])):
            start = max(1, pos - 400)
            self._chunk = c = (chrom, start, self._read(e, start, min(e[0], start + 799)))
        return chr(c[2][pos - c[1]]).upper()

    def _read(self, e, start: int, end: int) -> bytes:
        _, offset, bases, width = e
        a, b = start - 1, end
        self.fh.seek(offset + a // bases * width + a % bases)
        raw = self.fh.read((b - a) + ((b - a) // bases + 2) * (width - bases))
        return raw.replace(b"\n", b"").replace(b"\r", b"")[:b - a]


def near_exons(gm):
    """Reference base from the gene models' exon windows, '' where they hold none."""
    def base(chrom: str, pos: int) -> str:
        for t in gm.overlapping(chrom, pos - 60, pos + 60):
            for w0, w in t.windows or []:
                if w0 <= pos < w0 + len(w):
                    return w[pos - w0].upper()
        return ""
    return base
