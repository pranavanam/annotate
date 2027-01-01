"""Regions of the genome where short-read calls are often wrong.

Segmental duplications: stretches with a near-identical copy elsewhere in
the genome. Reads from one copy are placed on the other, and the differences
between the copies come out as variants nobody has. The trypsin gene PRSS1
is the everyday case: a healthy Genome in a Bottle sample shows three or
four "pathogenic" PRSS1 variants, none of them in its benchmark. The list
used is the Genome in a Bottle stratification GRCh38_segdups.bed.gz (NIST).

Nothing is removed or reclassified for sitting in such a region: real
disease variants lie there too (PMS2, CYP21A2, SMN1, GBA1). The variant is
marked, and the report asks for confirmation by a method that can tell the
copies apart.
"""
from __future__ import annotations

from bisect import bisect_right
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..normalize import is_canonical, norm_chrom
from ..registry import load_registry
from ..vcf import open_text


def ingest_segdups(bed_path, bundle_root, version: str) -> dict:
    rows = []
    with open_text(bed_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if not is_canonical(f[0]):
                continue
            rows.append((norm_chrom(f[0]), int(f[1]), int(f[2])))      # BED: start is 0-based, end is the last base
    rows.sort()
    folder = Path(bundle_root) / "giab_segdups" / version
    folder.mkdir(parents=True, exist_ok=True)
    t = pa.table({"chrom": [r[0] for r in rows], "start": pa.array([r[1] for r in rows], pa.int32()), "end": pa.array([r[2] for r in rows], pa.int32())})
    pq.write_table(t, folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["giab_segdups"], version, bed_path, len(rows),
                          {"key": "region", "content": "segmental duplications", "megabases": round(sum(r[2] - r[1] for r in rows) / 1e6, 1)})


class Regions:
    """Point and interval look-up in a sorted list of regions per chromosome."""

    def __init__(self, table: pa.Table):
        self.by: dict[str, tuple[list[int], list[int]]] = {}
        for c, s, e in zip(table["chrom"].to_pylist(), table["start"].to_pylist(), table["end"].to_pylist()):
            st, en = self.by.setdefault(c, ([], []))
            if st and s <= en[-1]:
                en[-1] = max(en[-1], e)                                  # overlapping regions are merged
            else:
                st.append(s)
                en.append(e)

    @classmethod
    def load(cls, path) -> "Regions":
        return cls(pq.read_table(path))

    def touches(self, chrom: str, pos: int, ref: str = "N") -> bool:
        """Does the variant at 1-based pos, spanning its reference allele, touch a region?"""
        st, en = self.by.get(chrom, ((), ()))
        lo, hi = pos - 1, pos - 1 + max(len(ref), 1)                     # 0-based, half-open
        i = bisect_right(st, hi - 1) - 1
        return i >= 0 and en[i] > lo
