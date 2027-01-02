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


_CODING = {"missense", "synonymous", "stop_gained", "stop_lost", "start_lost", "frameshift", "inframe_insertion",
           "inframe_deletion", "splice_donor", "splice_acceptor", "splice_region"}


def ba1_exception(row: Mapping, rules: dict) -> Optional[dict]:
    """The entry of the BA1 exception list this variant is on, if any.

    ClinGen keeps a short list of variants that are common and still have a
    plausible disease role (Ghosh et al. 2018, Table 1), for example HFE
    p.Cys282Tyr. Frequency must not call those benign. A variant is matched
    by its ClinVar variation id when ClinVar is joined, else by gene and
    coding name on the MANE Select transcript."""
    vid, gene, name = row.get("clinvar_variation_id"), row.get("csq_gene"), row.get("csq_hgvs_c")
    for x in (rules.get("frequency") or {}).get("ba1_exceptions") or []:
        if vid is not None and x.get("clinvar") is not None and str(vid) == str(x["clinvar"]):
            return x
        if gene and name and gene == x.get("gene") and name == x.get("hgvs_c"):
            return x
    return None


def _gnomad_site_failed(row: Mapping, rules: dict) -> bool:
    return row.get("gnomad_filter") not in (None, "", "PASS", ".") and rules["frequency"].get("ignore_failed_sites", True)


def population_max(row: Mapping, rules: dict) -> tuple[Optional[float], Optional[str]]:
    """The highest frequency of the variant in any population looked at, and
    the name of the data set that gave it when that is not gnomAD's own
    group maximum. None when no source has the variant.

    A variant common anywhere is not a cause of rare disease, so every
    loaded population source counts for every patient. Sources beside
    gnomAD are listed under frequency.other_populations in the rules; a
    source that the licence profile left out has no column in the row and
    simply does not take part.
    """
    max_af = row.get("max_af")
    if max_af is None and not _gnomad_site_failed(row, rules):
        # gnomAD's group-maximum frequency; fall back to the overall frequency.
        # A site gnomAD itself marks as unreliable is not read at all; another
        # source that saw the variant can still speak.
        max_af = row.get("gnomad_af_grpmax")
        if max_af is None:
            max_af = row.get("gnomad_af")
    where = None
    for src in rules["frequency"].get("other_populations") or []:
        v = row.get(src["column"])
        if v is not None and (max_af is None or float(v) > float(max_af)):
            max_af, where = float(v), src.get("name") or src["column"]
    # The patient's own population counts too. gnomAD's group maximum leaves
    # out the Ashkenazi, Finnish and Middle Eastern groups, so for a patient
    # from one of those the population's own frequency can be the higher one.
    # It can only raise the frequency used, never lower it.
    own = row.get("patient_population_af")
    if own is not None and rules["frequency"].get("patient_population", "include") == "include":
        if max_af is None or float(own) > float(max_af):
            max_af, where = float(own), "the patient's population"
    return (None if max_af is None else float(max_af)), where


def patient_population_af(row: Mapping, ancestry: str, rules: dict) -> Optional[float]:
    """Frequency of the variant in the patient's own population: gnomAD's
    group for that ancestry, and any other loaded source that the rules list
    for it, whichever is higher. None when none of them has the variant."""
    pops = rules["frequency"].get("ancestries") or {}
    group = (pops.get(ancestry) or {}).get("gnomad", ancestry)
    got = [] if _gnomad_site_failed(row, rules) else [row.get(f"gnomad_af_{group}")]
    for s in rules["frequency"].get("other_populations") or []:
        if s.get("population_column"):
            got.append(row.get(s["population_column"].format(group=group)))
        if ancestry in (s.get("ancestries") or []):
            got.append(row.get(s["column"]))
    got = [float(v) for v in got if v is not None]
    return max(got) if got else None


def benign_frequency(row: Mapping, f: dict, af: float, where: Optional[str]) -> tuple[float, str]:
    """The frequency BA1 and BS1 are tested on, and what to call it.

    frequency.benign_frequency "faf" (default): gnomAD's filtering allele
    frequency, the lower bound of the 95% confidence interval of the highest
    frequency among its continental groups (founder groups left out), in the
    exomes and in exomes and genomes together. That is the number ClinGen
    tells its expert panels to use for BA1 and BS1, and it carries the sense
    of the BA1 definition (Ghosh 2018: a continental population of at least
    2,000 alleles). A source without such an estimate counts by its plain
    frequency when the rules mark it `counts_for_benign`. "af": the highest
    plain frequency anywhere, as before rules 0.12.

    Rows that carry no filtering frequency column at all (older tables,
    hand-made rows) are judged on the plain frequency, and where the number
    of alleles in gnomAD's highest group is known, only with min_alleles."""
    if f.get("benign_frequency", "af") != "faf":
        return af, "max population AF" + (f" (in {where})" if where else "")
    cols = ["gnomad_faf95_max"] + [s["faf_column"] for s in f.get("other_populations") or [] if s.get("faf_column")]
    if not any(c in row for c in cols):
        grp = row.get("gnomad_grpmax")
        an = row.get(f"gnomad_an_{grp}") if grp else None
        if an is not None and int(an) < int(f.get("ba1_min_alleles", 2000)):
            return 0.0, f"max population AF (not counted: only {int(an)} alleles in that population)"
        return af, "max population AF" + (f" (in {where})" if where else "")
    best, what = 0.0, "filtering allele frequency"
    failed = row.get("gnomad_filter") not in (None, "", "PASS", ".") and f.get("ignore_failed_sites", True)
    for c in cols:
        v = row.get(c)
        if v is not None and not (c == "gnomad_faf95_max" and failed) and float(v) > best:
            best = float(v)
    if row.get("gnomad_faf95_max") is None and not failed and row.get("gnomad_af_grpmax") is not None:
        # a file without the estimate (older releases): gnomAD's highest continental group, if it holds enough alleles
        grp = row.get("gnomad_grpmax")
        an = row.get(f"gnomad_an_{grp}") if grp else None
        if an is not None and int(an) >= int(f.get("ba1_min_alleles", 2000)) and float(row["gnomad_af_grpmax"]) > best:
            best, what = float(row["gnomad_af_grpmax"]), f"frequency in gnomAD's {grp} group ({int(an)} alleles)"
    for s in f.get("other_populations") or []:
        v = row.get(s["column"])
        if s.get("counts_for_benign") and v is not None and float(v) > best:
            best, what = float(v), f"frequency in {s.get('name') or s['column']}"
    return best, what


def frequency_evidence(max_af: Optional[float], gene: Optional[str], rules: dict, have_frequency_data: bool,
                       row: Optional[Mapping] = None, where: Optional[str] = None) -> list[Evidence]:
    """BA1, BS1, PM2 from the highest allele frequency across populations.

    max_af None means the variant was not found. That counts as absent only
    when frequency data was actually loaded for the place the variant is in;
    otherwise nothing is concluded. row, when given, lets three safeguards
    work: the BA1 exception list, sites that failed gnomAD's own quality
    filters, and absence outside the regions the frequency data covers.
    """
    if not have_frequency_data:
        return []
    f = _gene_rules(rules, gene)
    row = row or {}
    flt = row.get("gnomad_filter")
    if flt not in (None, "", "PASS", ".") and f.get("ignore_failed_sites", True) and (where is None or max_af is None):
        # gnomAD marks the site as unreliable: its frequency proves neither rarity nor commonness.
        # (When another population source has the variant, `where` names it and its frequency is used.)
        out = [Evidence("frequency_not_used", 0, "frequency", f"the population data marks this site as failing quality filters ({flt})")]
        # the highest frequency in any population group: an artefact tied to one capture kit can sit in one group only
        seen = max((float(x) for x in [max_af] + [v for k, v in row.items() if k.startswith("gnomad_af")] if x is not None), default=0.0)
        if f.get("failed_site_common_blocks_pathogenic", True) and seen >= f["ba1_min_af"]:
            # In a large share of everyone sequenced, at a site the population data
            # itself does not trust: a common variant or an artefact that sequencing
            # produces again and again. Neither is a disease-causing finding.
            out.append(Evidence("common_at_failed_site", 0, "frequency",
                                f"called in {seen:.0%} of the population data at a site failing its quality filters: a common variant or a "
                                "recurrent sequencing artefact, so no pathogenic class is given"))
        return out
    af = 0.0 if max_af is None else float(max_af)
    seen = f" (in {where})" if where else ""
    # BA1 and BS1 ask whether the variant is too common; PM2 below asks whether it is rare. The first
    # two read the cautious estimate (filtering allele frequency) where the data gives one.
    baf, bwhat = benign_frequency(row, f, af, where)
    exc = ba1_exception(row, rules) if max(af, baf) >= min(f["ba1_min_af"], f.get("bs1_min_af") or f["ba1_min_af"]) else None
    if exc is not None:
        return [Evidence("BA1_not_applied", 0, "frequency",
                         f"max population AF {af:.4g}{seen}, but the variant is on the ClinGen BA1 exception list ({exc.get('name') or exc.get('hgvs_c')}): frequency is not evidence here")]
    if baf >= f["ba1_min_af"]:
        return [Evidence("BA1", -8, "frequency", f"{bwhat} {baf:.4g} >= {f['ba1_min_af']}", standalone=True)]
    if f.get("bs1_min_af") is not None and baf >= f["bs1_min_af"]:
        return [Evidence("BS1", -4, "frequency", f"{bwhat} {baf:.4g} >= gene threshold {f['bs1_min_af']}")]
    if af >= f["ba1_min_af"] > baf:
        # common by the raw count, yet not by the measure BA1 is defined on: say so, and give neither BA1 nor PM2
        return [Evidence("BA1_not_reached", 0, "frequency",
                         f"max population AF {af:.4g}{seen}, but {bwhat} is {baf:.4g}, below {f['ba1_min_af']}: the high frequency rests on too few "
                         "alleles or on a founder population, which the stand-alone benign rule does not count")]
    if af <= f["pm2_max_af"]:
        if max_af is None and not f.get("absent_counts_outside_coding", False) and row.get("csq_consequence") is not None \
                and row.get("csq_consequence") not in _CODING:
            # exome frequency data does not look here, so not finding the variant says nothing
            return []
        why = "absent from population data" if max_af is None else f"max population AF {af:.4g}{seen} <= {f['pm2_max_af']}"
        return [Evidence("PM2_Supporting", 1, "frequency", why)]
    return []


def predictor_evidence(row: Mapping, rules: dict) -> list[Evidence]:
    """PP3 or BP4 from one calibrated predictor. Only the first configured
    predictor with a score is used: PP3/BP4 must never be counted twice.
    A record read together with another variant of its codon gets none: the
    score on file is for the single base change, a different amino acid."""
    if row.get("csq_read_with"):
        return []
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


def splice_score(row: Mapping, rules: dict) -> tuple[Optional[float], Optional[str]]:
    for col in (rules.get("splice") or {}).get("columns", []):
        v = row.get(col)
        if v is not None:
            return float(v), col.rsplit("_ds_max", 1)[0]
    return None, None


def splice_evidence(row: Mapping, rules: dict, missense_ev: list[Evidence]) -> list[Evidence]:
    """PP3, BP4 and BP7 from a splicing predictor, merged with the missense
    predictor's evidence so that PP3 and BP4 are each counted once."""
    cfg = rules.get("splice")
    if not cfg or row.get("csq_lof_type"):
        return missense_ev
    score, name = splice_score(row, rules)
    if score is None:
        return missense_ev
    csq = row.get("csq_consequence")
    high, low = score >= cfg["pathogenic_min"], score <= cfg["benign_max"]
    if csq == "missense":
        if not (cfg.get("missense_uses_splice") and high):
            return missense_ev
        kept = [e for e in missense_ev if e.code != "BP4"]
        if not any(e.code == "PP3" for e in kept):
            kept.append(Evidence("PP3", 1, name, f"{name} splice change {score:.2f} >= {cfg['pathogenic_min']}"))
        return kept
    if csq not in cfg["applies_to"]:
        return missense_ev
    if high:
        if any(e.code == "PP3" for e in missense_ev):
            return missense_ev                       # already given by the other predictor: PP3 counts once
        return [e for e in missense_ev if e.code != "BP4"] + [Evidence("PP3", 1, name, f"{name} splice change {score:.2f} >= {cfg['pathogenic_min']}")]
    if not low:
        return missense_ev
    if any(e.code == "PP3" for e in missense_ev):
        return missense_ev                           # the two predictors disagree: no benign evidence from this one
    # a missense predictor's BP4 on a variant that is not missense here is replaced, not added to
    missense_ev = [e for e in missense_ev if e.code != "BP4"]
    if row.get("csq_other_coding"):
        # silent or intronic on the reported transcript, coding on another:
        # no benign evidence from the absence of a splice effect
        return missense_ev
    ev = missense_ev + [Evidence("BP4", -1, name, f"{name} splice change {score:.2f} <= {cfg['benign_max']}")]
    b = cfg.get("bp7") or {}
    off = row.get("csq_intron_offset")
    if csq in b.get("consequences", []):
        if csq == "synonymous":
            ev.append(Evidence("BP7", -1, "consequence", "synonymous, away from the exon ends, no predicted splice effect"))
        elif off is not None and (int(off) >= b["intron_donor_min"] or int(off) <= -b["intron_acceptor_min"]):
            ev.append(Evidence("BP7", -1, "consequence", f"intronic at {int(off):+d}, no predicted splice effect"))
    return ev


_LEVELS = ["supporting", "moderate", "strong", "very_strong"]
_SUFFIX = {"very_strong": "", "strong": "_Strong", "moderate": "_Moderate", "supporting": "_Supporting"}


def lof_mechanism(row: Mapping, rules: dict) -> Optional[str]:
    """established, presumed or None, from ClinGen dosage and GenCC validity."""
    return lof_mechanism_detail(row, rules)[0]


def lof_mechanism_detail(row: Mapping, rules: dict) -> tuple[Optional[str], int, str]:
    """(mechanism, strength levels to drop, reason).

    established: ClinGen's dosage curation says the gene is haploinsufficient.
    presumed: no such verdict, and loss of function is taken as a disease
    mechanism on other grounds. With lof.mechanism "table1" those grounds are
    the ones of Abou Tayoun et al. 2018, Table 1: gene-disease validity
    together with how many loss-of-function variants are already known to
    cause the disease (counted from ClinVar into the `lofcounts` bundle). With
    "gencc_only" (the rule before 0.12) validity alone is enough."""
    cfg = rules.get("lof") or {}
    hi = row.get("clingen_hi_score")
    if hi is not None and int(hi) in cfg.get("clingen_hi_established", []):
        return "established", 0, "ClinGen haploinsufficiency established"
    validity = row.get("gencc_best_classification")
    legacy = ("presumed", int(cfg.get("presumed_strength_drop", 1)),
              "loss of function presumed from gene-disease validity, not ClinGen dosage curation")
    if cfg.get("mechanism", "gencc_only") != "table1":
        return legacy if validity in cfg.get("presumed_gencc", []) else (None, 0, "")
    n_path = row.get("lofcounts_pathogenic_lof")
    if n_path is None and "lofcounts_pathogenic_lof" not in row:
        # the counts are not loaded at all: the older rule stands, and the reason says so
        if validity in cfg.get("presumed_gencc", []):
            return legacy[0], legacy[1], legacy[2] + " (known loss-of-function variants of the gene were not loaded, so their number was not checked)"
        return None, 0, ""
    n_path, n_any = int(n_path or 0), int(row.get("lofcounts_reported_lof") or 0)
    n_all, places = int(row.get("lofcounts_pathogenic_all") or 0), int(row.get("lofcounts_lof_locations") or 0)
    spread = places >= 2 or bool(row.get("lofcounts_single_exon"))
    full, red = cfg.get("full") or {}, cfg.get("reduced") or {}
    if (validity in full.get("validity", []) and n_path >= full.get("min_pathogenic_lof", 3) and spread
            and n_all and n_path / n_all > full.get("min_lof_share", 0.10)):
        return "presumed", 0, (f"gene-disease validity {validity} and {n_path} loss-of-function variants already classified pathogenic "
                               f"({n_path / n_all:.0%} of the gene's pathogenic variants), the ClinGen test for loss of function as the mechanism")
    if validity in red.get("validity", []) and n_any >= red.get("min_reported_lof", 2) and spread:
        return "presumed", int(red.get("drop", 2)), (
            f"gene-disease validity {validity} with {n_any} known disease-causing loss-of-function variants, short of the ClinGen test "
            "for full strength, so the strength is lowered")
    return None, 0, ""


def lof_evidence(row: Mapping, rules: dict) -> list[Evidence]:
    """PVS1 at the strength the decision tree gives for this variant."""
    cfg = rules.get("lof")
    kind = row.get("csq_lof_type")
    if not cfg or not kind:
        return []
    mech, drop, reason = lof_mechanism_detail(row, rules)
    if mech is None:
        return []
    nmd, frac = row.get("csq_nmd"), row.get("csq_frac_lost")
    big = frac is not None and float(frac) > cfg["large_fraction"]
    if kind == "start_loss":
        level, why = cfg["start_loss"], "start codon lost"
    elif kind == "splice_first_exon":
        level, why = cfg["first_exon_splice"], "splice site of the exon holding the start codon"
    elif nmd == "predicted":
        level, why = "very_strong", f"{kind}, transcript predicted to undergo nonsense-mediated decay"
    else:
        level = "strong" if big else "moderate"
        what = "in-frame exon skip" if nmd == "inframe" else f"{kind} escaping nonsense-mediated decay"
        pct = "unknown share" if frac is None else f"{float(frac):.0%}"
        why = f"{what}, {pct} of the protein affected"
    if drop:
        i = _LEVELS.index(level) - drop
        if i < 0:
            return []
        level = _LEVELS[i]
    why += "; " + reason
    note = row.get("csq_note")
    if note:
        why += f" ({note})"
    return [Evidence("PVS1" + _SUFFIX[level], cfg["points"][level], "consequence", why)]


class KnownMissense:
    """ClinVar pathogenic missense changes indexed by gene, for PS1, PM5 and
    PM1, with the residues that carry a benign missense change."""

    def __init__(self, rows: list[dict], benign_residues: Optional[list[dict]] = None):
        self.by_gene: dict[str, list[dict]] = {}
        for r in rows:
            self.by_gene.setdefault(r["gene"], []).append(r)
        self.benign: dict[str, list[int]] = {}
        for r in benign_residues or []:
            self.benign.setdefault(r["gene"], []).append(r["protein_pos"])

    @classmethod
    def load(cls, parquet_path) -> "KnownMissense":
        import pyarrow.parquet as pq
        b = Path(parquet_path).with_name("benign_residues.parquet")
        return cls(pq.read_table(parquet_path).to_pylist(), pq.read_table(b).to_pylist() if b.exists() else None)


def hotspot_evidence(row: Mapping, rules: dict, known: Optional[KnownMissense]) -> list[Evidence]:
    """PM1: the residue sits among known pathogenic missense changes with no
    benign missense change nearby. The variant's own residue is not counted,
    so PM1 never repeats what PS1 or PM5 already said."""
    cfg = (rules.get("known_missense") or {}).get("pm1")
    gene, ppos = row.get("csq_gene"), row.get("csq_protein_pos")
    if not cfg or known is None or not ppos or row.get("csq_consequence") != "missense":
        return []
    w = cfg["window"]
    near = {k["protein_pos"] for k in known.by_gene.get(gene, []) if 0 < abs(k["protein_pos"] - ppos) <= w}
    n_benign = sum(1 for b in known.benign.get(gene, []) if abs(b - ppos) <= w)
    if n_benign > cfg["max_benign"]:
        return []
    for level, code in (("moderate", "PM1"), ("supporting", "PM1_Supporting")):
        if cfg.get(level) and len(near) >= cfg[level]["min_residues"]:
            return [Evidence(code, cfg[level]["points"], "clinvar",
                             f"{len(near)} residues with a pathogenic missense change within {w} residues, {n_benign} with a benign one")]
    return []


def known_missense_evidence(row: Mapping, rules: dict, known: Optional[KnownMissense]) -> list[Evidence]:
    cfg = rules.get("known_missense")
    aa, gene = row.get("csq_aa_change"), row.get("csq_gene")
    if not cfg or known is None or not aa or row.get("csq_consequence") != "missense":
        return []
    key = (row.get("chrom"), row.get("pos"), row.get("ref"), row.get("alt"))
    others = [k for k in known.by_gene.get(gene, []) if (k["chrom"], k["pos"], k["ref"], k["alt"]) != key]
    rank = lambda k: (k["strength"] != "pathogenic", -k["stars"])
    same = sorted((k for k in others if k["aa_change"] == aa), key=rank)
    if same:
        k = same[0]
        pts = cfg["ps1"][k["strength"]]
        return [Evidence("PS1" if pts >= 4 else "PS1_Moderate", pts, "clinvar",
                         f"same protein change as {k['record']} ({k['strength'].replace('_', ' ')}, {k['stars']} stars)")]
    near = sorted((k for k in others if k["protein_pos"] == row.get("csq_protein_pos")), key=rank)
    if near:
        k = near[0]
        pts = cfg["pm5"][k["strength"]]
        return [Evidence("PM5" if pts >= 2 else "PM5_Supporting", pts, "clinvar",
                         f"different missense at the residue of {k['record']} {k['aa_change']} ({k['strength'].replace('_', ' ')})")]
    return []


def constraint_evidence(row: Mapping, rules: dict, known: Optional[KnownMissense]) -> list[Evidence]:
    """PP2: missense in a gene where missense changes are a known cause of
    disease and benign ones are rare. Both halves are asked for: the gene
    tolerates little missense variation in the population (gnomAD missense
    Z), and ClinVar holds several pathogenic missense changes in it against
    few benign ones."""
    cfg = (rules.get("gene_level") or {}).get("pp2")
    z = row.get("gnomad_constraint_mis_z")
    if not cfg or known is None or z is None or row.get("csq_consequence") != "missense":
        return []
    gene = row.get("csq_gene")
    n_path = len({k["protein_pos"] for k in known.by_gene.get(gene, [])})
    n_benign = len(set(known.benign.get(gene, [])))
    if z < cfg["min_missense_z"] or n_path < cfg["min_pathogenic_residues"] or n_benign > cfg["max_benign_fraction"] * (n_path + n_benign):
        return []
    return [Evidence("PP2", cfg["points"], "gnomad_constraint",
                     f"{gene} tolerates little missense variation (gnomAD missense Z {z:.2f}); ClinVar has pathogenic missense "
                     f"changes at {n_path} residues and benign ones at {n_benign}")]


def length_evidence(row: Mapping, rules: dict) -> list[Evidence]:
    """PM4: the protein's length changes, by an in-frame insertion or
    deletion outside a repeat or by loss of the stop codon."""
    cfg = (rules.get("gene_level") or {}).get("pm4")
    csq = row.get("csq_consequence")
    if not cfg or csq not in cfg["consequences"] or row.get("gencc_best_classification") not in cfg["gene_validity"]:
        return []
    if csq == "stop_lost":
        return [Evidence("PM4", cfg["points"], "consequence", "the stop codon is lost, so the protein is extended")]
    copies = row.get("csq_repeat_copies")
    if copies is None:
        return []          # a complex change, or no reference around it to look for a repeat
    if copies > cfg["max_repeat_copies"]:
        return []
    return [Evidence("PM4", cfg["points"], "consequence",
                     f"in-frame {'insertion' if csq == 'inframe_insertion' else 'deletion'} changes the protein's length, not in a repeat")]


def mito_evidence(row: Mapping, rules: dict, have_frequency_data: bool) -> list[Evidence]:
    """Evidence for a mitochondrial variant, by the ClinGen specification of
    the guideline for mitochondrial DNA (McCormick et al. 2020, Hum Mutat
    41:2028, doi:10.1002/humu.24107).

    Frequency is the share of people who carry the variant in all copies
    (homoplasmic) in gnomAD's mitochondrial data. Loss of function follows
    the decision tree without its decay and splicing branches, which do not
    exist in mitochondria. Nothing here needs the nuclear rules: no splice
    predictor, no dosage verdicts, no missense predictor."""
    m = rules["mitochondrial"]
    ev: list[Evidence] = []
    csq, src = row.get("csq_consequence"), "mitochondrial"
    if have_frequency_data:
        flt = row.get("gnomad_mito_filter")
        hom, het = row.get("gnomad_mito_af_hom"), row.get("gnomad_mito_af_het")
        # "npg" alone: gnomAD saw the variant in nobody with a passing call, which is absence, not a bad site
        if flt not in (None, "", "PASS", ".", "npg"):
            ev.append(Evidence("frequency_not_used", 0, "frequency", f"the mitochondrial population data marks this site as failing quality filters ({flt})"))
        else:
            hom, het = float(hom or 0.0), float(het or 0.0)
            if hom >= m["ba1_min_af"]:
                ev.append(Evidence("BA1", -8, "frequency", f"homoplasmic in {hom:.4g} of people >= {m['ba1_min_af']}", standalone=True))
            elif hom >= m["bs1_min_af"]:
                ev.append(Evidence("BS1", -4, "frequency", f"homoplasmic in {hom:.4g} of people >= {m['bs1_min_af']}"))
            elif float(row.get("gnomad_mito_faf_hapmax_hom") or 0.0) >= m.get("lineage_min_af", 2.0):
                ev.append(Evidence("BS1", -4, "frequency",
                                   f"carried in all copies by at least {float(row['gnomad_mito_faf_hapmax_hom']):.3g} of the people of maternal lineage "
                                   f"{row.get('gnomad_mito_hapmax') or '?'} (>= {m['lineage_min_af']}), though rare overall ({hom:.4g})"))
            elif hom + het < m["pm2_max_af"]:
                why = "absent from mitochondrial population data" if row.get("gnomad_mito_an") is None else f"carried by {hom + het:.4g} of people < {m['pm2_max_af']}"
                ev.append(Evidence("PM2_Supporting", 1, "frequency", why))
    kind, frac = row.get("csq_lof_type"), row.get("csq_frac_lost")
    if kind in ("nonsense", "frameshift") and frac is not None and m.get("pvs1", "apply") == "apply":
        big = float(frac) > m["pvs1_large_fraction"]
        ev.append(Evidence("PVS1_Strong" if big else "PVS1_Moderate", 4 if big else 2, src,
                           f"{kind} removing {float(frac):.0%} of {row.get('csq_gene')}; mitochondrial transcripts are not removed by decay, so strength follows the share of protein lost"))
    elif csq in ("inframe_insertion", "inframe_deletion", "stop_lost"):
        ev.append(Evidence("PM4", 2, src, f"protein length changed ({csq.replace('_', ' ')})"))
    q = row.get("mitotip_quartile")
    if q and m.get("mitotip", "off") == "extremes":
        if q == "Q1":
            ev.append(Evidence("PP3", 1, "mitotip", f"MitoTIP score {float(row['mitotip_score']):.1f}, top quarter (likely pathogenic) of transfer RNA changes"))
        elif q == "Q4":
            ev.append(Evidence("BP4", -1, "mitotip", f"MitoTIP score {float(row['mitotip_score']):.1f}, bottom quarter (likely benign) of transfer RNA changes"))
    if csq == "synonymous" and "also inside" not in (row.get("csq_note") or "") \
            and (row.get("csq_protein_pos") or 0) <= (row.get("csq_protein_len") or 0) and (row.get("csq_protein_pos") or 0) > 1:
        # not for the start and stop codons, nor where a second gene reads the same base:
        # the ends of mitochondrial genes are also where the long transcript is cut
        ev.append(Evidence("BP7", -1, src, "silent change; mitochondrial genes are not spliced"))
    return ev


def classify(row: Mapping, rules: dict, have_frequency_data: bool = False, known: Optional[KnownMissense] = None) -> Result:
    """Classify one annotated variant row.

    row keys used: gene (or csq_gene, clinvar_gene), max_af, the csq_* columns
    from the consequence step, clingen_hi_score, gencc_best_classification,
    each predictor's column and the splice score column.
    """
    if row.get("chrom") == "MT" and rules.get("mitochondrial"):
        # the mitochondrial genome has its own specification of the guideline
        return conclude(mito_evidence(row, rules, have_frequency_data) + known_missense_evidence(row, rules, known), rules)
    gene = row.get("gene") or row.get("csq_gene") or row.get("clinvar_gene")
    max_af, where = population_max(row, rules)
    ev = (lof_evidence(row, rules) + known_missense_evidence(row, rules, known) + hotspot_evidence(row, rules, known)
          + constraint_evidence(row, rules, known) + length_evidence(row, rules)
          + frequency_evidence(max_af, gene, rules, have_frequency_data, row, where)
          + splice_evidence(row, rules, predictor_evidence(row, rules)))
    return conclude(ev, rules)


def conclude(ev: list[Evidence], rules: dict) -> Result:
    """Class from a list of evidence items. Also used after patient-level
    evidence has been added to a variant's own evidence."""
    ev = cap_pp3_pm1(ev, rules)
    version = str(rules.get("version", ""))
    for e in ev:
        if e.standalone:
            return Result("benign", e.points, [e], version)
    pts = sum(e.points for e in ev)
    cls = class_for(pts, rules)
    if rules.get("predictor_alone_is_uncertain"):
        # A class must rest on something besides the computational prediction
        # on its own side. Evidence pointing the other way (PM2 beside BP4)
        # does not make the prediction any stronger.
        benign = {e.code for e in ev if e.points < 0}
        pathogenic = {e.code for e in ev if e.points > 0}
        if (cls in ("benign", "likely_benign") and benign == {"BP4"}) or (cls in ("pathogenic", "likely_pathogenic") and pathogenic == {"PP3"}):
            cls = "uncertain"
    if cls in ("pathogenic", "likely_pathogenic") and any(e.code == "common_at_failed_site" for e in ev):
        cls = "uncertain"
    return Result(cls, pts, ev, version)


def cap_pp3_pm1(ev: list[Evidence], rules: dict) -> list[Evidence]:
    """PP3 and PM1 together count for at most `pp3_pm1_max_points`.

    ClinGen's PP3/BP4 recommendation (Pejaver et al. 2022) limits the two
    combined to strong, because predictors already use the domain and
    hotspot information that PM1 stands for. PM1 is lowered, PP3 is kept."""
    cap = rules.get("pp3_pm1_max_points")
    pp3 = sum(e.points for e in ev if e.code == "PP3")
    if cap is None or pp3 <= 0:
        return ev
    out = []
    for e in ev:
        if e.code.startswith("PM1"):
            allowed = max(0, int(cap) - pp3)
            if e.points > allowed:
                code = "PM1" if allowed >= 2 else "PM1_Supporting" if allowed == 1 else "PM1_not_counted"
                e = Evidence(code, allowed, e.source, e.detail + f"; lowered from {e.points} because PP3 and PM1 together count for at most {cap} points")
        out.append(e)
    return out
