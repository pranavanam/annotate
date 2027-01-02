"""Somatic classification: oncogenicity points and actionability tier.

Two separate questions, answered separately:

  oncogenicity   does this variant drive cancer? ClinGen/CGC/VICC points.
  tier           is it clinically actionable, and how strong is the
                 evidence? AMP/ASCO/CAP tiers from matched CIViC records.

A ClinVar classification of the very same variant is never fed back in as
evidence. A CIViC oncogenic record of the same protein change is (see
`oncogenicity`), unless the caller leaves it out, as the benchmark does.
Draft. Not clinically validated.
"""
from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from importlib import resources
from pathlib import Path
from typing import Mapping, Optional

import pyarrow.parquet as pq
import yaml

from ..ingest.civic import short_protein_name
from ..germline.engine import _CODING, Evidence, class_for, predictor_evidence, splice_score


def load_rules(path: str | Path | None = None) -> dict:
    text = resources.files("varanno.somatic").joinpath("rules.yaml").read_text() if path is None else Path(path).read_text()
    return yaml.safe_load(text)


class Knowledge:
    """CIViC records and known oncogenic protein changes, indexed by gene."""

    def __init__(self, civic_rows: list[dict], oncogenic_rows: list[dict], recurrence_rows: list[dict] | None = None, diseases=None):
        self.diseases = diseases                    # tumour type hierarchy, when its bundle is there
        # gene -> protein position -> {protein change: tumour samples}
        self.recurrence: dict[str, dict[int, dict[str, int]]] = {}
        for r in recurrence_rows or []:
            d = self.recurrence.setdefault(r["gene"], {}).setdefault(r["protein_pos"], {})
            d[r["aa_change"]] = d.get(r["aa_change"], 0) + r["samples"]
        self.civic: dict[str, list[dict]] = {}
        for r in civic_rows:
            if r.get("gene") and r.get("match_type") != "other":
                self.civic.setdefault(r["gene"], []).append(r)
        self.known: dict[str, list[dict]] = {}
        for r in oncogenic_rows:
            self.known.setdefault(r["gene"], []).append(r)

    @classmethod
    def load(cls, civic_parquet=None, oncogenic_parquet=None, recurrence_parquet=None, disease_parquet=None) -> "Knowledge":
        rd = lambda p: pq.read_table(p).to_pylist() if p else []
        rec = recurrence_parquet if isinstance(recurrence_parquet, (list, tuple)) else [recurrence_parquet]
        diseases = None
        if disease_parquet:
            from .disease import Diseases
            diseases = Diseases.load(disease_parquet)
        return cls(rd(civic_parquet), rd(oncogenic_parquet), [r for p in rec for r in rd(p)], diseases)


@dataclass
class OncResult:
    classification: str
    points: int
    evidence: list[Evidence] = field(default_factory=list)


# Population data beside gnomAD, as annotated columns (the germline rules list
# the same sources under frequency.other_populations). A source the licence
# profile left out has no column and takes no part.
OTHER_POPULATION_COLUMNS = ("gnomad_joint_af_max", "genomeindia_af")


def _af(row: Mapping) -> Optional[float]:
    """Highest population frequency of the variant, None when no source has it."""
    af = None
    for k in ("max_af", "gnomad_af_grpmax", "gnomad_af"):
        if row.get(k) is not None:
            af = float(row[k])
            break
    for k in OTHER_POPULATION_COLUMNS:
        if row.get(k) is not None and (af is None or float(row[k]) > af):
            af = float(row[k])
    return af


ROLE_SOURCES = ("generoles", "tcga_roles", "cohort_roles")   # gene-role bundles, as annotated column prefixes


def oncogenicity(row: Mapping, kb: Knowledge, rules: dict, germline_rules: dict, have_frequency_data: bool = False,
                 leave_out_same_change: bool = False) -> OncResult:
    """Oncogenicity class from the evidence points.

    A ClinVar record of this very variant is never used. A CIViC record of
    the same protein change is used (OS1 applies "regardless of nucleotide
    change"), and CIViC records carry no coordinates, so it may be a record
    of this same variant. leave_out_same_change drops those too; benchmarks
    set it so that no existing classification of the variant reaches its score.
    """
    cfg = rules["oncogenicity"]
    ev: list[Evidence] = []
    gene, csq = row.get("csq_gene"), row.get("csq_consequence")
    # curated-source roles, plus cohort-derived roles when the licence profile let them be annotated
    tsg = any(row.get(f"{s}_tsg") for s in ROLE_SOURCES)
    onco = any(row.get(f"{s}_oncogene") for s in ROLE_SOURCES)

    flt = row.get("gnomad_filter")
    if have_frequency_data and flt not in (None, "", "PASS", "."):
        # a site the population data itself failed proves neither rarity nor commonness
        ev.append(Evidence("frequency_not_used", 0, "frequency", f"the population data marks this site as failing quality filters ({flt})"))
    elif have_frequency_data:
        f, af = cfg["frequency"], _af(row)
        if af is not None and af >= f["sbvs1_min_af"]:
            e = Evidence("SBVS1", -8, "frequency", f"population allele frequency {af:.4g} above {f['sbvs1_min_af']}", standalone=True)
            return OncResult("benign", -8, [e])
        if af is not None and af >= f["sbs1_min_af"]:
            ev.append(Evidence("SBS1", -4, "frequency", f"population allele frequency {af:.4g} above {f['sbs1_min_af']}"))
        elif af is None:
            # exome frequency data does not look outside coding sequence and
            # splice sites, so not finding a variant there says nothing
            if f.get("absent_counts_outside_coding", False) or csq is None or csq in _CODING:
                ev.append(Evidence("OP4", 1, "frequency", "absent from population data"))
        elif af <= f["op4_max_af"]:
            ev.append(Evidence("OP4", 1, "frequency", f"population allele frequency {af:.2g}"))

    lof = row.get("csq_lof_type")
    if lof in ("nonsense", "frameshift", "splice") and tsg:
        n, frac = cfg["null_variant"], row.get("csq_frac_lost")
        if row.get("csq_nmd") == "predicted":
            ev.append(Evidence("OVS1", n["decay_predicted"], "consequence", f"{lof} variant in a tumour suppressor, decay predicted"))
        else:
            big = frac is not None and float(frac) > n["large_fraction"]
            pts = n["escape_large"] if big else n["escape_small"]
            code = "OVS1_Strong" if big else "OVS1_Moderate"
            ev.append(Evidence(code, pts, "consequence", f"{lof} variant in a tumour suppressor that escapes decay"))

    aa, ppos = row.get("csq_aa_change"), row.get("csq_protein_pos")
    key = (row.get("chrom"), row.get("pos"), row.get("ref"), row.get("alt"))
    others = [k for k in kb.known.get(gene, []) if (k["chrom"], k["pos"], k["ref"], k["alt"]) != key] if gene else []
    if leave_out_same_change:
        others = [k for k in others if not (k["chrom"] is None and aa and k["aa_change"] == aa)]
    rank = {"oncogenic": 0, "likely_oncogenic": 1}
    same = sorted((k for k in others if aa and k["aa_change"] == aa), key=lambda k: rank[k["strength"]])
    if same:
        k = same[0]
        pts = cfg["same_amino_acid"][k["strength"]]
        ev.append(Evidence("OS1" if pts >= 4 else "OS1_Moderate", pts, k["source"],
                           f"same protein change as {k['record']} ({k['strength'].replace('_', ' ')})"))
    elif csq == "missense" and ppos:
        near = sorted((k for k in others if k["protein_pos"] == ppos and k["consequence"] == "missense"), key=lambda k: rank[k["strength"]])
        if near:
            k = near[0]
            pts = cfg["same_residue"][k["strength"]]
            ev.append(Evidence("OM4" if pts >= 2 else "OM4_Supporting", pts, k["source"],
                               f"different missense at the residue of {k['record']} {k['aa_change']}"))

    if csq == "missense" and aa and ppos and gene in kb.recurrence:
        h = cfg["hotspot"]
        at = kb.recurrence[gene].get(ppos, {})
        n_pos, n_same = sum(at.values()), at.get(aa, 0)
        have = {e.code.split("_")[0] for e in ev}
        if n_same >= h["change_min_samples"] and n_pos >= h["position_min_samples"]:
            if "OS1" not in have:      # the standard does not allow OS1 and OS3 together
                ev = [e for e in ev if not e.code.startswith("OM4")]
                ev.append(Evidence("OS3", 4, "recurrence", f"hotspot: {n_same} tumours with this change, {n_pos} at the residue"))
        elif n_same >= h["change_min_samples"]:
            if "OM4" not in have:
                ev.append(Evidence("OM3", 2, "recurrence", f"hotspot: {n_same} tumours with this change, {n_pos} at the residue"))
        elif n_pos >= h["hotspot_min_samples"]:
            ev.append(Evidence("OP3", 1, "recurrence", f"hotspot residue: {n_pos} tumours, {n_same} with this change"))

    f_cfg = cfg.get("functional")
    if f_cfg and aa and gene in kb.civic:
        want = {"GAIN_OF_FUNCTION", "NEOMORPHIC"} | ({"LOSS_OF_FUNCTION", "DOMINANT_NEGATIVE"} if tsg else set())
        items = sorted({r["record"] for r in kb.civic[gene] if r.get("evidence_type") == "FUNCTIONAL" and r.get("match_type") == "aa_sub"
                        and r.get("aa_change") == aa and r.get("direction") == "SUPPORTS" and r.get("significance") in want})
        if items:
            pts = f_cfg["several_items"] if len(items) > 1 else f_cfg["one_item"]
            ev.append(Evidence("OS2" if pts >= 4 else "OS2_Moderate", pts, "civic", f"functional evidence: {', '.join(items[:4])}"))

    # OM2: in-frame insertion or deletion in a known oncogene or tumour
    # suppressor; a stop-loss only in a tumour suppressor
    if (csq in ("inframe_insertion", "inframe_deletion") and (tsg or onco)) or (csq == "stop_lost" and tsg):
        what = "stop-loss in a tumour suppressor gene" if csq == "stop_lost" else "protein length change in a known cancer gene"
        ev.append(Evidence("OM2", cfg["protein_length_change"], "consequence", what))
    if csq == "synonymous":
        # SBP2 needs a splicing prediction of no effect; being silent is not enough
        sc, name = splice_score(row, germline_rules)
        limit = (germline_rules.get("splice") or {}).get("benign_max")
        if sc is not None and limit is not None and sc <= limit and not row.get("csq_other_coding"):
            ev.append(Evidence("SBP2", cfg["synonymous"], "consequence", f"synonymous, no predicted splice effect ({name} {sc:.2f})"))
    for p in predictor_evidence(row, germline_rules):
        up = p.points > 0
        ev.append(Evidence("OP1" if up else "SBP1", cfg["computational"] * (1 if up else -1), p.source, p.detail))

    pts = sum(e.points for e in ev)
    cls = class_for(pts, {"classes": cfg["classes"]})
    if cfg.get("predictor_alone_is_uncertain") and ev and all(e.code in ("OP1", "SBP1") for e in ev):
        cls = "uncertain"
    return OncResult(cls, pts, ev)


# --- actionability ----------------------------------------------------------

def _exon_number(row: Mapping) -> Optional[int]:
    e = row.get("csq_exon")
    return int(str(e).split("/")[0]) if e else None


def matches(row: Mapping, kb: Knowledge, rules: dict) -> list[tuple[dict, str]]:
    """CIViC records whose molecular profile this variant satisfies, with how."""
    gene, csq = row.get("csq_gene"), row.get("csq_consequence")
    if not gene:
        return []
    aa, ppos, lof = row.get("csq_aa_change"), row.get("csq_protein_pos"), row.get("csq_lof_type")
    altering = csq in rules["tiers"]["protein_altering"]
    exon = _exon_number(row)
    out = []
    for r in kb.civic.get(gene, []):
        mt = r["match_type"]
        if mt == "aa_sub":
            ok = aa is not None and aa == r["aa_change"]
        elif mt in ("codon", "codons"):
            ok = csq in ("missense", "stop_gained", "inframe_deletion", "inframe_insertion") and ppos in (r["codons"] or [])
        elif mt == "frameshift":
            ok = csq == "frameshift" and ppos in (r["codons"] or [])
        elif mt == "exon":
            ok = altering and exon == r["exon"]
        elif mt == "exon_deletion":
            ok = csq == "inframe_deletion" and exon == r["exon"]
        elif mt == "exon_insertion":
            ok = csq == "inframe_insertion" and exon == r["exon"]
        elif mt == "exon_skipping":
            ok = csq in ("splice_donor", "splice_acceptor") and exon == r["exon"]
        elif mt == "p_indel":
            ok = csq in ("inframe_deletion", "inframe_insertion") and short_protein_name(row.get("csq_hgvs_p")) == r["aa_change"]
        elif mt == "hgvs_c":
            ok = row.get("csq_hgvs_c") is not None and row.get("csq_hgvs_c") == r["aa_change"]
        elif mt == "promoter":
            ok = csq == "upstream"
        elif mt == "gene":
            ok = altering
        elif mt == "lof":
            ok = lof in ("nonsense", "frameshift", "splice")
        else:
            ok = False
        if ok:
            out.append((r, "exact" if mt in ("aa_sub", "frameshift", "p_indel", "hgvs_c") else "category"))
    return out


_WORD = re.compile(r"[a-z0-9]+")
_STOP = {"cancer", "carcinoma", "of", "the", "and", "tumor", "tumour", "neoplasm", "cell", "disease"}


def same_tumour(tumour_type: Optional[str], disease: Optional[str]) -> bool:
    """Loose text match of a reported tumour type to a CIViC disease name.
    Used only where the disease hierarchy cannot place one of the two."""
    if not tumour_type or not disease:
        return False
    a, b = tumour_type.lower(), disease.lower()
    if a in b or b in a:
        return True
    wa, wb = set(_WORD.findall(a)) - _STOP, set(_WORD.findall(b)) - _STOP
    return bool(wa) and (wa <= wb or (bool(wb) and wb <= wa))


def tumour_match(kb: "Knowledge", tumour_type: Optional[str], patient_doid: Optional[str], record: Mapping, cfg: dict) -> tuple[bool, str]:
    """(does the evidence count as the patient's tumour type, how that was decided)."""
    rel = kb.diseases.relation(patient_doid, record.get("doid")) if kb.diseases is not None else None
    if rel is None:
        return same_tumour(tumour_type, record.get("disease")), "words"
    if rel == "broader":
        return bool(cfg.get("broader_tumour_type_counts", True)), rel
    return rel in ("same", "narrower"), rel


_ORDER = ["I-A", "I-B", "II-C", "II-D"]
_AMP = {"TIER_I_LEVEL_A": "I-A", "TIER_I_LEVEL_B": "I-B", "TIER_II_LEVEL_C": "II-C", "TIER_II_LEVEL_D": "II-D"}


@dataclass
class TierResult:
    tier: str                      # I-A, I-B, II-C, II-D, III or IV
    basis: str
    records: list[dict] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def tier(row: Mapping, kb: Knowledge, rules: dict, onc: OncResult, tumour_type: Optional[str] = None,
         established: Optional[str] = None) -> TierResult:
    """AMP/ASCO/CAP tier. Without a tumour type the best tier in any tumour
    type is reported and the basis says so.

    established: an existing expert classification of this very variant as
    oncogenic or pathogenic (its source, as a sentence), when there is one.
    With tiers.category_needs_oncogenic, evidence about "mutations of the
    gene" counts for a variant only when the engine computes it oncogenic or
    likely oncogenic, or when such a classification exists."""
    if onc.classification in ("benign", "likely_benign"):
        return TierResult("IV", f"{onc.classification.replace('_', ' ')} by oncogenicity evidence")
    cfg = rules["tiers"]
    patient_doid = kb.diseases.resolve(tumour_type) if kb.diseases is not None else None
    scored, held = [], []
    damaging = onc.classification in ("oncogenic", "likely_oncogenic") or bool(established)
    for r, how in matches(row, kb, rules):
        if r["evidence_type"] not in cfg["evidence_types"] or r["direction"] != "SUPPORTS":
            continue
        # "PALB2 mutation" evidence is about damaging mutations of the gene; it does
        # not speak for a variant whose effect is uncertain. Such records are held
        # back and named in the basis, so the reviewer sees what would apply.
        hold = how != "exact" and cfg.get("category_needs_oncogenic") and not damaging
        same, how_same = (True, None) if tumour_type is None else tumour_match(kb, tumour_type, patient_doid, r, cfg)
        if r["kind"] == "assertion" and r["amp_level"] in _AMP:
            t = _AMP[r["amp_level"]]
            if not same and t.startswith("I-"):
                t = "II-C"
        else:
            t = (cfg["same_tumour"] if same else cfg["other_tumour"]).get(r["level"])
        if t is None:
            continue
        (held if hold else scored).append((_ORDER.index(t), 0 if how == "exact" else 1, -(r["rating"] or 0),
                       {"record": r["record"], "tier": t, "match": how, "profile": r["profile"], "type": r["evidence_type"],
                        "significance": r["significance"], "disease": r["disease"], "therapies": r["therapies"],
                        "level": r["level"], "same_tumour": same if tumour_type else None, "tumour_match": how_same, "link": r["link"]}))
    if not scored:
        if held:
            held.sort(key=lambda s: s[:3])
            b = held[0][3]
            return TierResult("III", f"oncogenicity of this variant is {onc.classification.replace('_', ' ')}, so evidence about mutations of the gene in "
                              f"general is not applied ({len(held)} record(s)). If the variant is shown to be oncogenic, the best of them would give "
                              f"Tier {b['tier']}: {b['record']}, {b['profile']}, {b['significance']}"
                              + (f" to {b['therapies']}" if b["therapies"] else "") + f" in {b['disease']}",
                              [dict(s[3], held=True) for s in held[:25]])
        return TierResult("III", "no matched clinical evidence")
    scored.sort(key=lambda s: s[:3])
    best = scored[0][3]
    basis = f"{best['record']}: {best['profile']}, {best['significance']}" + (f" to {best['therapies']}" if best["therapies"] else "") + f" in {best['disease']}"
    if best["match"] != "exact" and established and onc.classification not in ("oncogenic", "likely_oncogenic"):
        basis += f" (evidence for mutations of the gene in general, applied because {established})"
    if tumour_type is None:
        basis += " (best tier in any tumour type; no tumour type given)"
    elif best.get("tumour_match") == "broader" and best["same_tumour"]:
        basis += " (the evidence is for a subtype of the reported tumour type: confirm the subtype)"
    return TierResult(best["tier"], basis, [s[3] for s in scored[:25]])


def origin(row: Mapping, rules: dict) -> tuple[str, str]:
    """(germline | somatic | undetermined, reason) from the matched normal's reads."""
    cfg = rules["origin"]
    if "normal_dp" not in row and "normal_vaf" not in row:
        return "undetermined", "no matched normal"
    dp, vaf, alt = row.get("normal_dp"), row.get("normal_vaf"), row.get("normal_alt_reads")
    if dp is None or dp < cfg["min_normal_depth"]:
        return "undetermined", f"normal depth {dp if dp is not None else 'unknown'} is below {cfg['min_normal_depth']}"
    if vaf is None:
        vaf = (alt or 0) / dp
    if vaf >= cfg["germline_min_normal_vaf"]:
        return "germline", f"{vaf:.0%} of {dp} reads in the normal"
    if vaf <= cfg["somatic_max_normal_vaf"] and (alt or 0) <= cfg["somatic_max_normal_alt_reads"]:
        return "somatic", f"{alt or 0} of {dp} reads in the normal"
    return "undetermined", f"{vaf:.1%} of {dp} reads in the normal: mosaic, clonal haematopoiesis or tumour cells in the normal"
