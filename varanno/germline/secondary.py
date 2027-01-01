"""ACMG secondary findings: which classified variants meet the list's reporting rules.

The list and its per-gene rules are data (acmg_sf.yaml, version 3.3). A
finding is offered only for a pathogenic or likely pathogenic reported class;
uncertain variants are never secondary findings. Whether the patient agreed
to receive secondary findings is the laboratory's to establish, so the report
shows this section only when asked to.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import Iterable, Mapping

import yaml

P_LP = ("pathogenic", "likely_pathogenic")
TRUNCATING = ("stop_gained", "frameshift", "splice_donor", "splice_acceptor")
_WHY = {
    "any": "pathogenic or likely pathogenic variant in a gene where every such variant is reportable",
    "two": "two pathogenic or likely pathogenic variants in a recessive gene (phase not established: confirm with family testing)",
    "two_hom": "homozygous pathogenic or likely pathogenic variant in a recessive gene",
    "x_any": "X-linked gene reportable in hemizygous, heterozygous and homozygous carriers",
    "x_two": "X-linked gene: hemizygous, homozygous or two variants",
    "hfe": "HFE p.Cys282Tyr homozygote",
    "truncating": "truncating variant in a gene where only truncating variants are reportable",
}


@lru_cache(maxsize=None)
def load_list(path: str | None = None) -> dict:
    d = yaml.safe_load(Path(path or Path(__file__).with_name("acmg_sf.yaml")).read_text())
    genes = {}
    for g in d["groups"]:
        for name in g["genes"]:
            genes[name] = {"disease": g["disease"], "category": g["category"], "rule": g["rule"], "reviewer_note": g.get("reviewer_note"),
                           "not_lof": bool(g.get("not_loss_of_function"))}
    return {"version": str(d["version"]), "citation": d["citation"], "genes": genes}


def findings(rows: Iterable[Mapping], role: str = "sample", path: str | None = None) -> dict:
    """Reportable secondary findings among classified rows. role names the
    sample whose genotype counts (`sample`, or `normal` in a tumour run)."""
    sf = load_list(path)
    by_gene: dict[str, list] = {}
    for r in rows:
        g = r.get("csq_gene")
        if g in sf["genes"] and r.get("reported_class") in P_LP and r.get(f"{role}_gt") not in ("ref", "other_allele"):
            by_gene.setdefault(g, []).append(r)
    out, below = [], []
    for g, rs in sorted(by_gene.items()):
        info = sf["genes"][g]
        rule, why = info["rule"], None
        wrong_mechanism = 0
        if info["not_lof"]:
            # kept only when an expert classification stands behind it; the reviewer then checks which disease it is for
            own = [r for r in rs if r.get("csq_lof_type") and str(r.get("reported_basis") or "").startswith("computed")]
            wrong_mechanism, rs = len(own), [r for r in rs if r not in own]
            if not rs:
                below.append({"gene": g, "disease": info["disease"], "variants": wrong_mechanism,
                              "why_not": "loss-of-function variant classified by the engine alone; the listed disease is not caused by loss of this gene"})
                continue
        gts = [r.get(f"{role}_gt") for r in rs]
        if rule in ("any", "x_any"):
            keep, why = rs, _WHY[rule]
        elif rule == "truncating":
            keep = [r for r in rs if r.get("csq_consequence") in TRUNCATING]
            why = _WHY[rule]
        elif rule == "hfe":
            keep = [r for r in rs if r.get("csq_aa_change") == "C282Y" and r.get(f"{role}_gt") == "hom"]
            why = _WHY[rule]
        elif rule in ("two", "x_two"):
            two = len(rs) >= 2 or "hom" in gts or (rule == "x_two" and "hemi" in gts)
            keep = rs if two else []
            why = _WHY["x_two"] if rule == "x_two" else _WHY["two_hom"] if len(rs) == 1 else _WHY["two"]
        else:
            raise ValueError(f"unknown secondary findings rule {rule!r} for {g}")
        if any(x is None for x in gts) and rule in ("two", "x_two", "hfe"):
            keep, why = [], None                     # zygosity is needed and the input has no genotype
        if keep:
            out.append({"gene": g, "disease": info["disease"], "category": info["category"], "why": why,
                        "reviewer_note": info["reviewer_note"], "variants": keep})
        else:
            below.append({"gene": g, "disease": info["disease"], "variants": len(rs),
                          "why_not": "one heterozygous variant in a gene that needs two" if rule in ("two", "x_two") and None not in gts
                          else "zygosity unknown" if None in gts else "not a variant kind this gene is reported for"})
    return {"list_version": sf["version"], "citation": sf["citation"], "genes_on_list": len(sf["genes"]), "findings": out, "not_reportable": below}
