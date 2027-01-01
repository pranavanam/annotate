"""Microsatellite instability: an estimate from the run's own variants, and a reader for MSI callers' results.

Two routes, and the report says which was used.

1. A dedicated MSI caller's result, read in: MSIsensor, MSIsensor2 and
   MSIsensor-pro (share of unstable sites) and MANTIS (step-wise difference).
   These look at the reads over hundreds of microsatellites and are the
   better measurement. The cut-offs are the ones each tool publishes.
2. An estimate from the somatic insertions and deletions the run already
   holds: a tumour with defective mismatch repair gains and loses repeat
   units in microsatellites, so such indels in coding sequence pile up. The
   count per megabase of coding sequence is compared with cut-offs measured
   on TCGA exomes (benchmarks/msi_tcga.py). This is the idea of MSIseq
   (Huang 2015, doi:10.1038/srep13321), written here from scratch.

The estimate needs reference bases around each indel (a genome file, or gene
models built with one) and a coding territory large enough: on a small panel
it is not given. Settings are in rules.yaml under `msi`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Callable, Iterable, Mapping, Optional

from .burden import _inside, size
from .engine import _af

Base = Callable[[str, int], str]


def _unit(seq: str) -> str:
    """The shortest repeating unit of a sequence: ATAT -> AT, AAA -> A, ACG -> ACG."""
    for k in range(1, len(seq) + 1):
        if len(seq) % k == 0 and seq[:k] * (len(seq) // k) == seq:
            return seq[:k]
    return seq


def repeat_tract(base: Base, chrom: str, pos: int, ref: str, alt: str, max_unit: int = 5, reach: int = 60) -> Optional[tuple[str, int]]:
    """(unit, copies of the unit in the reference at the indel) for an insertion or deletion
    written the VCF way (first base shared); None for anything else or when the reference is not at hand.
    The tract is counted in both directions from the indel, so it does not matter how the caller aligned it."""
    ref, alt = ref.upper(), alt.upper()
    if len(ref) == len(alt) or not ref or not alt or ref[0] != alt[0] or not (alt.startswith(ref) or ref.startswith(alt)):
        return None
    moved = alt[len(ref):] if len(alt) > len(ref) else ref[len(alt):]
    unit = _unit(moved)
    if len(unit) > max_unit or set(unit) - set("ACGT"):
        return None
    k = len(unit)
    first = pos + len(ref) if len(alt) > len(ref) else pos + len(alt)       # first reference base after the shared part
    if not base(chrom, first):
        return None
    read = lambda start: "".join(base(chrom, p) for p in range(start, start + k))
    n, p = 0, first
    while n * k < reach and read(p) == unit:
        n, p = n + 1, p + k
    # to the left the unit may sit in another phase: walk base by base while the repeat holds
    left, p = 0, first - 1
    while left < reach and p >= 1 and base(chrom, p) == unit[(k - 1 - left) % k]:
        left, p = left + 1, p - 1
    return unit, n + left // k


def is_microsatellite(tract: Optional[tuple[str, int]], cfg: dict) -> bool:
    if tract is None:
        return False
    unit, copies = tract
    return copies >= (cfg["min_homopolymer"] if len(unit) == 1 else cfg["min_repeat_units"])


def estimate(rows: Iterable[Mapping], rules: dict, territory: dict, base: Optional[Base], has_normal: bool) -> dict:
    """Somatic indels in coding microsatellites per megabase, and the call that follows from the measured cut-offs."""
    cfg = rules["msi"]
    if base is None:
        return {"method": "estimate from the run's somatic indels", "status": "not assessed",
                "notes": ["No reference sequence was at hand (a genome file, or gene models built with one), so indels could not be placed in microsatellites."]}
    indels = in_ms = low = unplaced = others = 0
    for r in rows:
        ref, alt = r.get("ref") or "", r.get("alt") or ""
        if has_normal:
            if r.get("origin") != "somatic":
                continue
        else:
            af = _af(r)
            if af is not None and af > cfg["tumour_only_max_population_af"]:
                continue
        if not _inside(territory, r["chrom"], r["pos"] + (len(ref) != len(alt))):
            continue
        vaf, dp = r.get("tumour_vaf"), r.get("tumour_dp")
        if (vaf is not None and vaf < cfg["min_tumour_vaf"]) or (dp is not None and dp < cfg["min_tumour_depth"]):
            low += 1
            continue
        if len(ref) == len(alt):
            others += 1                                    # substitutions in the same territory, under the same filters
            continue
        indels += 1
        tract = repeat_tract(base, r["chrom"], r["pos"], ref, alt, cfg["max_unit"])
        if tract is None and not base(r["chrom"], r["pos"] + 1):
            unplaced += 1
        in_ms += is_microsatellite(tract, cfg)
    mb = size(territory) / 1e6
    rate = round(in_ms / mb, 3) if mb else None
    share = in_ms / (others + indels) if others + indels else None
    notes = ["An estimate from the variant calls, not a measurement of the microsatellites themselves: it depends on the caller finding indels in "
             "repeats. A dedicated MSI caller on the reads, immunohistochemistry or PCR is the reference method.",
             f"Cut-offs were measured on TCGA exomes with matched normals (see the README): unstable at {cfg['high_at']} or more per megabase, "
             f"stable below {cfg['stable_below']}; between the two no call is made."]
    if not has_normal:
        notes.append("No matched normal: inherited indels in repeats were removed only by population frequency. The cut-offs were not measured for this case.")
    if mb < cfg["min_megabases"]:
        status = "not assessed"
        notes.insert(0, f"The coding territory is {mb:.2f} megabases, under the {cfg['min_megabases']} needed for this estimate (it was measured on exomes). "
                        "Use a dedicated MSI caller for a panel.")
    elif unplaced and unplaced > 0.2 * indels:
        status = "not assessed"
        notes.insert(0, f"The reference sequence was missing at {unplaced} of {indels} indels, so the count would be too low.")
    elif others + indels == 0:
        status = "not assessed"
        notes.insert(0, "The run holds no somatic coding mutation that passes the read filters, so nothing can be said from the variant calls "
                        "(a tumour with few tumour cells in the sample looks like this).")
    else:
        status = "MSI-high" if rate >= cfg["high_at"] else "stable" if rate < cfg["stable_below"] else "indeterminate"
        if status == "MSI-high" and share is not None and share < cfg["min_share_of_mutations"]:
            status = "indeterminate"
            notes.insert(0, f"Many indels in microsatellites, but they are only {share:.1%} of {others + indels} coding mutations. A very high substitution "
                            "count with few indels is the pattern of polymerase proofreading deficiency (POLE, POLD1) rather than mismatch repair "
                            "deficiency, though both can be present: no call is made.")
    return {"method": "estimate from the run's somatic indels", "status": status, "microsatellite_indels": in_ms, "coding_indels": indels,
            "coding_megabases": round(mb, 3), "per_megabase": rate,
            "coding_substitutions": others, "share_of_coding_mutations": round(share, 4) if share is not None else None, "high_at": cfg["high_at"], "stable_below": cfg["stable_below"],
            "left_out_low_reads": low, "notes": notes}


# ---- results of MSI callers ---------------------------------------------------

def read_caller_result(path, rules: dict) -> dict:
    """The score and call in the output of MSIsensor / MSIsensor2 / MSIsensor-pro or MANTIS."""
    cfg = rules["msi"]["callers"]
    path = Path(path)
    lines = [l.rstrip("\r\n").split("\t") for l in path.read_text(encoding="utf-8").splitlines() if l.strip()]
    if not lines:
        raise ValueError(f"{path.name} is empty")
    head = [h.strip().lower() for h in lines[0]]
    if head and head[0] == "total_number_of_sites" and len(lines) > 1:
        # MSIsensor family: Total_Number_of_Sites, Number_of_Somatic_Sites (or _Unstable_Sites), %
        total, unstable, pct = int(float(lines[1][0])), int(float(lines[1][1])), float(lines[1][2])
        paired = "somatic" in head[1]
        tool = "msisensor" if paired else "msisensor_tumour_only"
        c = cfg[tool]
        status = "not assessed" if total < c["min_sites"] else "MSI-high" if pct >= c["high_at_percent"] else "stable"
        return {"method": "MSI caller result", "caller": "MSIsensor (tumour with normal)" if paired else "MSIsensor2 or MSIsensor-pro (tumour only)",
                "file": path.name, "status": status, "score": pct, "score_is": "percent of microsatellite sites unstable",
                "sites": total, "unstable_sites": unstable, "high_at": c["high_at_percent"],
                "notes": [c["note"]] + ([f"Only {total} sites were examined, under the {c['min_sites']} needed for a call."] if total < c["min_sites"] else [])}
    rows = {f[0].strip().lower(): f for f in lines[1:] if f}
    dif = next((v for k, v in rows.items() if k.startswith("step-wise difference")), None)
    if head and head[0] == "metric" and dif:
        c = cfg["mantis"]
        score = float(dif[1])
        return {"method": "MSI caller result", "caller": "MANTIS", "file": path.name, "status": "MSI-high" if score >= c["high_at"] else "stable",
                "score": score, "score_is": "step-wise difference (DIF)", "high_at": c["high_at"], "notes": [c["note"]]}
    raise ValueError(f"{path.name}: not a result of MSIsensor, MSIsensor2, MSIsensor-pro (the summary file) or MANTIS (the .status file)")
