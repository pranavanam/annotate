"""Points-based germline classifier.

Evidence in, class out, with every contributing item kept so a reviewer can
see exactly why a variant got its class. Existing assertions such as a
ClinVar expert-panel call are NOT evidence here: they are reported beside the
computed class by a separate step, so the engine can be benchmarked against
them without circularity.

Draft. Not clinically validated.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from importlib import resources
from pathlib import Path
from typing import Mapping, Optional

import yaml


@dataclass(frozen=True)
class Evidence:
    code: str        # ACMG criterion, e.g. PP3, BP4, PM2, BA1, BS1
    points: int      # positive = pathogenic, negative = benign
    source: str      # where the value came from
    detail: str      # human-readable reason
    standalone: bool = False  # BA1: decides the class by itself


@dataclass
class Result:
    classification: str
    points: int
    evidence: list[Evidence] = field(default_factory=list)
    rules_version: str = ""

    def to_dict(self) -> dict:
        d = asdict(self)
        d["codes"] = ",".join(f"{e.code}({e.points:+d})" for e in self.evidence)
        return d


def load_rules(path: str | Path | None = None) -> dict:
    if path is None:
        text = resources.files("varanno.germline").joinpath("rules.yaml").read_text()
    else:
        text = Path(path).read_text()
    rules = yaml.safe_load(text)
    _check_intervals(rules)
    return rules


def _check_intervals(rules: dict) -> None:
    """Refuse predictor tables with gaps wider than rounding or with overlaps."""
    for name, p in rules.get("predictors", {}).items():
        iv = p["intervals"]
        for a, b in zip(iv, iv[1:]):
            if "max" not in a or "min" not in b or not (0 < b["min"] - a["max"] <= 0.0011):
                raise ValueError(f"predictor {name}: intervals must be ordered and contiguous near {a} / {b}")


def class_for(points: int, rules: dict) -> str:
    for name, r in rules["classes"].items():
        if r.get("min", float("-inf")) <= points <= r.get("max", float("inf")):
            return name
    raise ValueError(f"no class covers {points} points")


def _gene_rules(rules: dict, gene: Optional[str]) -> dict:
    f = dict(rules["frequency"])
    if gene:
        for g in gene.split("|"):
            f.update((rules.get("genes") or {}).get(g, {}).get("frequency", {}))
    return f


def frequency_evidence(max_af: Optional[float], gene: Optional[str], rules: dict, have_frequency_data: bool) -> list[Evidence]:
    """BA1, BS1, PM2 from the highest allele frequency across populations.

    max_af None means the variant was not found. That counts as absent only
    when frequency data was actually loaded; otherwise nothing is concluded.
    """
    if not have_frequency_data:
        return []
    f = _gene_rules(rules, gene)
    af = 0.0 if max_af is None else float(max_af)
    if af >= f["ba1_min_af"]:
        return [Evidence("BA1", -8, "frequency", f"max population AF {af:.4g} >= {f['ba1_min_af']}", standalone=True)]
    if f.get("bs1_min_af") is not None and af >= f["bs1_min_af"]:
        return [Evidence("BS1", -4, "frequency", f"max population AF {af:.4g} >= gene threshold {f['bs1_min_af']}")]
    if af <= f["pm2_max_af"]:
        why = "absent from population data" if max_af is None else f"max population AF {af:.4g} <= {f['pm2_max_af']}"
        return [Evidence("PM2_Supporting", 1, "frequency", why)]
    return []


def predictor_evidence(row: Mapping, rules: dict) -> list[Evidence]:
    """PP3 or BP4 from one calibrated predictor. Only the first configured
    predictor with a score is used: PP3/BP4 must never be counted twice."""
    for name, p in rules.get("predictors", {}).items():
        score = row.get(p["column"])
        if score is None:
            continue
        score = float(score)
        for iv in p["intervals"]:
            if iv.get("min", float("-inf")) - 0.0005 <= score < iv.get("max", float("inf")) + 0.0005:
                pts = iv["points"]
                if pts == 0:
                    return []
                code = "PP3" if pts > 0 else "BP4"
                return [Evidence(code, pts, name, f"{name} score {score:.3f}")]
    return []


def classify(row: Mapping, rules: dict, have_frequency_data: bool = False) -> Result:
    """Classify one annotated variant row.

    row keys used: gene (or clinvar_gene), max_af, and each predictor's column.
    """
    gene = row.get("gene") or row.get("clinvar_gene")
    max_af = row.get("max_af")
    if max_af is None:
        # gnomAD's group-maximum frequency; fall back to the overall frequency.
        max_af = row.get("gnomad_af_grpmax")
        if max_af is None:
            max_af = row.get("gnomad_af")
    ev = frequency_evidence(max_af, gene, rules, have_frequency_data) + predictor_evidence(row, rules)
    version = str(rules.get("version", ""))
    for e in ev:
        if e.standalone:
            return Result("benign", e.points, [e], version)
    pts = sum(e.points for e in ev)
    cls = class_for(pts, rules)
    if rules.get("predictor_alone_is_uncertain") and ev and all(e.code in ("PP3", "BP4") for e in ev):
        cls = "uncertain"
    return Result(cls, pts, ev, version)
