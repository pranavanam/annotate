"""Sex from the sample's X chromosome.

A man has one X. Callers that assume two copies write his X variants as
homozygous, and only mapping artefacts as heterozygous; a woman's X looks
like any other chromosome. The share of heterozygous calls separates the
two cleanly in an exome or genome (see sex_check in germline/rules.yaml).

Used for three things: a warning when the sample does not look like the
sex on the request (the commonest trace of a sample mix-up), the word
hemizygous instead of homozygous for a man's X variants, and a caution on
heterozygous calls on a man's X, which are artefacts or mosaics.
"""
from __future__ import annotations

# GRCh38: the X outside the pseudoautosomal regions (PAR1 ends at 2,781,479, PAR2 starts at 155,701,383)
X_NON_PAR = (2_781_480, 155_701_382)


def on_single_x(chrom: str, pos: int) -> bool:
    return chrom == "X" and X_NON_PAR[0] <= pos <= X_NON_PAR[1]


def check(rows, role: str, rules: dict, stated: str | None = None) -> dict:
    """rows: dicts with chrom, pos, ref, alt and <role>_gt (passing records
    only, which is what the run table holds)."""
    cfg = rules.get("sex_check") or {}
    het = hom = 0
    for r in rows:
        if on_single_x(r["chrom"], r["pos"]) and len(r["ref"]) == 1 and len(r["alt"]) == 1:
            gt = r.get(f"{role}_gt")
            het += gt == "het"
            hom += gt in ("hom", "hemi")
    n = het + hom
    out = {"x_variants": n, "heterozygous_fraction": round(het / n, 3) if n else None, "stated": stated}
    if n < cfg.get("min_variants", 100):
        out["inferred"], out["why"] = None, f"only {n} single-base variants on the X chromosome: too few to tell"
    elif het / n <= cfg.get("male_max_heterozygous", 0.25):
        out["inferred"] = "male"
    elif het / n >= cfg.get("female_min_heterozygous", 0.35):
        out["inferred"] = "female"
    else:
        out["inferred"], out["why"] = None, "between the values seen in men and in women"
    out["agrees"] = None if not (stated and out["inferred"]) else stated == out["inferred"]
    return out
