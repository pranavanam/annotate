"""Tumour mutation burden: somatic coding mutations per megabase.

The count is only as good as the territory it is divided by, so the coding
bases the assay covers are worked out from the gene models and, for a panel,
the assay's regions file. The settings are in rules.yaml under `tmb`.
"""
from __future__ import annotations

import bisect
from typing import Iterable, Mapping, Optional

import pyarrow.parquet as pq

from .engine import _af


def _chrom(c: str) -> str:
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


def _merge(iv: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def coding_territory(genemodels_parquet) -> dict[str, list[tuple[int, int]]]:
    """Merged coding intervals of the gene models, 1-based inclusive, by chromosome."""
    by: dict[str, list] = {}
    t = pq.read_table(genemodels_parquet, columns=["chrom", "cds_starts", "cds_ends"]).to_pylist()
    for r in t:
        by.setdefault(_chrom(r["chrom"]), []).extend(zip(r["cds_starts"] or [], r["cds_ends"] or []))
    return {c: _merge(v) for c, v in by.items()}


def read_bed(path) -> dict[str, list[tuple[int, int]]]:
    by: dict[str, list] = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 3 or line.startswith(("#", "track", "browser")):
                continue
            by.setdefault(_chrom(f[0]), []).append((int(f[1]) + 1, int(f[2])))   # BED is 0-based, half open
    return {c: _merge(v) for c, v in by.items()}


def intersect(a: dict, b: dict) -> dict[str, list[tuple[int, int]]]:
    out = {}
    for c in a.keys() & b.keys():
        res, j, B = [], 0, b[c]
        for s, e in a[c]:
            while j < len(B) and B[j][1] < s:
                j += 1
            k = j
            while k < len(B) and B[k][0] <= e:
                res.append((max(s, B[k][0]), min(e, B[k][1])))
                k += 1
        if res:
            out[c] = res
    return out


def size(t: dict) -> int:
    return sum(e - s + 1 for v in t.values() for s, e in v)


def _inside(t: dict, chrom: str, pos: int) -> bool:
    v = t.get(_chrom(chrom))
    if not v:
        return False
    i = bisect.bisect_right(v, (pos, float("inf"))) - 1
    return i >= 0 and v[i][0] <= pos <= v[i][1]


def burden(rows: Iterable[Mapping], rules: dict, territory: dict, has_normal: bool, whole_coding: bool) -> dict:
    cfg = rules["tmb"]
    kinds = set(cfg["consequences"]) | ({"synonymous"} if cfg.get("count_synonymous") else set())
    n, low, outside = 0, 0, 0
    for r in rows:
        if r.get("csq_consequence") not in kinds:
            continue
        if has_normal:
            if r.get("origin") != "somatic":
                continue
        else:
            af = _af(r)
            if af is not None and af > cfg["tumour_only_max_population_af"]:
                continue
        vaf, dp = r.get("tumour_vaf"), r.get("tumour_dp")
        if (vaf is not None and vaf < cfg["min_tumour_vaf"]) or (dp is not None and dp < cfg["min_tumour_depth"]):
            low += 1
            continue
        if not _inside(territory, r["chrom"], r["pos"]) and r.get("csq_consequence") not in ("splice_donor", "splice_acceptor"):
            outside += 1
            continue
        n += 1
    mb = size(territory) / 1e6
    notes = []
    if not has_normal:
        notes.append("No matched normal: inherited variants were removed only by population frequency, so rare inherited variants inflate the number.")
    if whole_coding:
        notes.append("No regions file was given: the territory is all coding sequence of the gene models, which is right only for an exome or genome.")
    if mb < cfg["min_megabases"]:
        notes.append(f"The coding territory is under {cfg['min_megabases']} megabases: too small for a dependable number.")
    notes.append("Not calibrated against a reference assay; the cut-off in use is a setting, not a validated threshold.")
    value = round(n / mb, 2) if mb > 0 else None
    return {"mutations": n, "coding_megabases": round(mb, 3), "per_megabase": value,
            "high": bool(value is not None and value >= cfg["high_at"] and mb >= cfg["min_megabases"]), "high_at": cfg["high_at"],
            "counted": sorted(kinds), "left_out_low_reads": low, "left_out_outside_territory": outside, "notes": notes}
