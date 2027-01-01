"""Evidence that depends on the patient and the family.

The engine classifies a variant from what is known about the variant. This
step adds what is known about the person who carries it: the phenotype, who
in the family is affected, and the genotypes of relatives sequenced in the
same VCF. It applies

  PS2 / PM6   de novo, after the ClinGen SVI de novo recommendation v1.1
  PM3         in trans with a pathogenic variant, after the SVI PM3 recommendation v1.0
  BP2         in cis with a pathogenic variant
  PP1 / BS4   co-segregation in affected relatives, and its absence
  PP4         phenotype specificity
              (PP1, BS4 and PP4 after Biesecker et al. 2024, Am J Hum Genet 111:24)

Every point value and threshold is in the `patient` section of rules.yaml.
Where a criterion was considered and not applied, a note says why, so a
reviewer can see what was and was not concluded.

Draft. Not clinically validated.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Mapping, Optional

from ..case import Case, Member
from ..normalize import normalize
from ..vcf import _call, open_text
from .engine import Evidence, Result

P_LP = ("pathogenic", "likely_pathogenic")
B_LB = ("benign", "likely_benign")
CARRIES = ("het", "hom", "hemi")
_CLINVAR = {"Pathogenic": "pathogenic", "Likely_pathogenic": "likely_pathogenic", "Pathogenic/Likely_pathogenic": "likely_pathogenic",
            "Benign": "benign", "Likely_benign": "likely_benign", "Benign/Likely_benign": "likely_benign"}
_LEVELS = ["supporting", "moderate", "strong", "very_strong"]
_SUFFIX = {"very_strong": "_VeryStrong", "strong": "_Strong", "moderate": "_Moderate", "supporting": "_Supporting"}
AUTOSOMES = {str(i) for i in range(1, 23)}
SIBLINGS = ("sibling", "brother", "sister")


# ---------------------------------------------------------------- family genotypes

@dataclass
class Family:
    """Calls of the proband and relatives at the proband's variants."""
    calls: dict[tuple, dict[str, dict]] = field(default_factory=dict)   # variant key -> sample -> call
    parentage: dict[str, dict] = field(default_factory=dict)            # mother / father -> check result
    missing_samples: list[str] = field(default_factory=list)
    filters: dict[tuple, str] = field(default_factory=dict)             # variant key -> FILTER column of the VCF


def _phase(fmt: list[str], value: str, allele: int) -> Optional[tuple[str, int]]:
    """(phase set, haplotype 0 or 1) of the alternate allele, from a phased
    GT with PS, or from GATK's PGT and PID; None if the call is not phased."""
    d = dict(zip(fmt, value.split(":")))
    gt, ps = d.get("GT"), d.get("PS")
    if gt and "|" in gt:
        sides = gt.split("|")
        # a "|" with no phase set named says nothing about how far the phasing reaches: not used
        if len(sides) == 2 and sides.count(str(allele)) == 1 and ps not in (None, ".", ""):
            return str(ps), sides.index(str(allele))
    # GATK: PGT says on which haplotype the alternate allele of this call sits ("1"), whatever its number
    pgt, pid = d.get("PGT"), d.get("PID")
    if pgt in ("0|1", "1|0") and pid not in (None, ".", "") and gt and str(allele) in gt.replace("|", "/").split("/"):
        return str(pid), pgt.split("|").index("1")
    return None


def read_family(vcf_path, case: Case, proband: str, keys: set[tuple], rules: dict) -> Family:
    """One pass over the VCF: relatives' calls at the proband's variants and
    the parentage check."""
    fam = Family()
    cfg = rules["patient"]["parentage"]
    cols: dict[str, int] = {}
    want = [proband] + case.samples
    parents = {rel: m.sample for rel in ("mother", "father") if (m := case.parent(rel)) and m.sample}
    count = {rel: [0, 0] for rel in parents}          # informative sites, opposite homozygotes
    with open_text(vcf_path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                if proband not in names:
                    raise ValueError(f"proband sample {proband!r} is not in the VCF; it has {names}")
                fam.missing_samples = [s for s in want if s not in names]
                cols = {s: 9 + names.index(s) for s in want if s in names}
                continue
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            fmt = f[8].split(":")
            alts = f[4].split(",")
            for n, alt in enumerate(alts, 1):
                if alt in (".", "", "*"):
                    continue
                key = normalize(f[0], int(f[1]), f[3], alt)
                calls = None
                if key in keys:
                    calls = {s: _call(fmt, f[i], n) for s, i in cols.items()}
                    calls[proband]["phase"] = _phase(fmt, f[cols[proband]], n)
                    fam.calls[key] = calls
                    fam.filters[key] = f[6]
                if parents and len(alts) == 1 and key[0] in AUTOSOMES:
                    child = calls[proband] if calls else _call(fmt, f[cols[proband]], n)
                    for rel, s in parents.items():
                        if s not in cols:
                            continue
                        par = calls[s] if calls else _call(fmt, f[cols[s]], n)
                        if _deep(child, 10) and _deep(par, 10) and "hom" in (child["gt"], par["gt"]) \
                                and child["gt"] in ("ref", "het", "hom") and par["gt"] in ("ref", "het", "hom"):
                            count[rel][0] += 1
                            count[rel][1] += {child["gt"], par["gt"]} == {"hom", "ref"}
    if not cols:
        raise ValueError(f"{vcf_path}: no #CHROM header line with sample names")
    for rel, s in parents.items():
        n, bad = count[rel]
        rate = bad / n if n else None
        if s not in cols:
            verdict = "not in the VCF"
        elif n < cfg["min_sites"]:
            verdict = "assumed"
        elif rate <= cfg["confirmed_max_rate"]:
            verdict = "confirmed"
        elif rate >= cfg["excluded_min_rate"]:
            verdict = "excluded"
        else:
            verdict = "doubtful"        # between the two rates: neither a parent's pattern nor a stranger's
        fam.parentage[rel] = {"sample": s, "verdict": verdict, "sites": n, "opposite_homozygous": bad,
                              "rate": None if rate is None else round(rate, 4)}
    return fam


def _deep(call: Optional[dict], depth: int) -> bool:
    """A call with a genotype and, where depth is reported, enough of it."""
    return bool(call) and call.get("gt") is not None and (call.get("dp") is None or call["dp"] >= depth)


# ---------------------------------------------------------------- helpers over rows

def inheritance(row: Mapping) -> set[str]:
    """AD, AR, XL as GenCC asserts them for the gene."""
    out = set()
    for m in (row.get("gencc_moi") or "").split("|"):
        if m == "Autosomal dominant":
            out.add("AD")
        elif m == "Autosomal recessive":
            out.add("AR")
        elif m == "Semidominant":
            out |= {"AD", "AR"}
        elif m.startswith("X-linked"):
            out.add("XL")
    return out


def _has(result: Result, prefix: str) -> bool:
    return any(e.code.startswith(prefix) for e in result.evidence)


def strength_for(total: float, table: Mapping[str, float]) -> Optional[str]:
    best = None
    for level in _LEVELS:
        if level in table and total >= table[level] - 1e-9:
            best = level
    return best


def yield_points(y: float, table: list[list[float]]) -> float:
    pts = 0.0
    for cut, p in table:
        if y >= cut - 1e-9:
            pts = p
    return pts


@dataclass
class PatientResult:
    evidence: list[list[Evidence]]
    notes: list[list[str]]
    phenotype: list[Optional[dict]]
    summary: dict


class _Ctx:
    """Everything the criteria need about one case, worked out once."""

    def __init__(self, rows, base, case, family, rules, model):
        self.rows, self.base, self.case, self.fam, self.rules, self.model = rows, base, case, family, rules, model
        self.cfg = rules["patient"]
        self.q = self.cfg["quality"]
        self.keys = [(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows]
        self.by_gene: dict[str, list[int]] = {}
        for i, r in enumerate(rows):
            if r.get("csq_gene"):
                self.by_gene.setdefault(r["csq_gene"], []).append(i)
        self.male = case.sex == "male"
        self.proband = ""
        self.match = {}
        self.n_genes = 0
        self.observed, self.unknown_terms = [], []
        if model is not None and case.hpo:
            self.observed, self.unknown_terms = model.clean(case.hpo)
            self.match = model.match(case.hpo, case.excluded_hpo, genes=set(self.by_gene))
            self.n_genes = len(model.genes)
        from ..phenotype import CALIBRATION, calibrate
        self._cal = (lambda s: float(calibrate(s, CALIBRATION.get(model.profile)))) if model is not None else (lambda s: s)

    # --- the proband's call
    def gt(self, i) -> Optional[str]:
        g = self.rows[i].get("sample_gt")
        if g in ("hom", "hemi") and self.rows[i]["chrom"] == "X" and self.male:
            return "hemi"
        return g

    def good_call(self, i) -> bool:
        r, q = self.rows[i], self.q
        if r.get("sample_dp") is not None and r["sample_dp"] < q["proband_min_depth"]:
            return False
        if r.get("sample_alt_reads") is not None and r["sample_alt_reads"] < q["proband_min_alt_reads"]:
            return False
        if self.gt(i) == "het" and r.get("sample_vaf") is not None and r["sample_vaf"] < q["proband_min_vaf"]:
            return False
        return True

    def rare(self, i) -> bool:
        return _has(self.base[i], "PM2")

    def candidate(self, i) -> bool:
        b = self.base[i]
        if not self.rare(i) or b.classification in B_LB or self.gt(i) not in CARRIES:
            return False
        return self.rows[i].get("csq_consequence") in self.cfg["candidate_consequences"] or bool(self.rows[i].get("csq_lof_type")) \
            or _has(b, "PP3")

    def candidates(self, gene) -> list[int]:
        return [j for j in self.by_gene.get(gene, []) if self.candidate(j)]

    def partner_class(self, j) -> str:
        """Class of another variant of the pair: an existing ClinVar
        classification at enough stars, else the computed class, which never
        includes evidence from the pairing itself."""
        r = self.rows[j]
        known = _CLINVAR.get((r.get("clinvar_clnsig") or "").split("|")[0].split(",")[0])
        if known and (r.get("clinvar_stars") or 0) >= self.cfg["partner_known_min_stars"]:
            return known
        return self.base[j].classification

    def validity(self, i, key) -> bool:
        return self.rows[i].get("gencc_best_classification") in self.cfg[key]

    # --- relatives
    def call(self, i, sample) -> Optional[dict]:
        return (self.fam.calls.get(self.keys[i]) or {}).get(sample) if self.fam else None

    def carries(self, i, member: Member, depth_key="relative_min_depth") -> Optional[bool]:
        """True, False, or None when the relative's call cannot say."""
        c = self.call(i, member.sample) if member.sample else None
        if not c or c.get("gt") is None:
            return None
        strict = self.q.get("require_read_counts", True)
        if c["gt"] in CARRIES:
            if c.get("alt_reads") is None:
                return None if strict else True
            return True if c["alt_reads"] >= self.q["relative_min_alt_reads"] else None
        if c["gt"] == "ref":
            if c.get("dp") is None:
                return None if strict else False
            return False if c["dp"] >= self.q[depth_key] and (c.get("alt_reads") or 0) <= self.q["parent_max_alt_reads"] else None
        return None

    def phase(self, i, j) -> tuple[str, str]:
        """trans, cis or unknown for two heterozygous variants of the proband, and how it was told.

        From the parents: trans when one parent carries the first variant and
        not the second and the other parent carries the second and not the
        first. With only one parent sequenced, carrying exactly one of the two
        counts as trans (SVI PM3 recommendation). Cis when one parent carries
        both and the other neither. Otherwise from phasing in the VCF."""
        parents = [(rel, m) for rel in ("mother", "father") if (m := self.case.parent(rel)) and m.sample
                   and m.sample not in self.fam.missing_samples]
        got = {rel: (self.carries(i, m, "parent_min_depth"), self.carries(j, m, "parent_min_depth")) for rel, m in parents}
        for rel, c in got.items():
            others = [o for r, o in got.items() if r != rel]
            for a, b in ((0, 1), (1, 0)):
                if c[a] is True and c[b] is False:
                    if not others:
                        return "trans", f"the {rel} carries one of the two variants and not the other; the other parent was not sequenced"
                    if others[0][b] is True and others[0][a] is False:
                        return "trans", "one variant from each parent"
            if c[0] is True and c[1] is True and others and others[0][0] is False and others[0][1] is False:
                return "cis", f"both variants come from the {rel}"
        pi, pj = ((self.call(k, self.proband) or {}).get("phase") for k in (i, j))
        if pi and pj and pi[0] == pj[0] and self.keys[i][0] == self.keys[j][0]:
            return ("cis" if pi[1] == pj[1] else "trans"), "phasing in the VCF"
        return "unknown", "phase not determined"

    def absent_from_parents(self) -> set[tuple]:
        """Every variant of the proband that the sequenced parents are both called reference for."""
        if getattr(self, "_absent", None) is None:
            par = [m for rel in ("mother", "father") if (m := self.case.parent(rel)) and m.sample]
            self._absent = {k for i, k in enumerate(self.keys) if par and self.gt(i) in CARRIES
                            and all((self.call(i, m.sample) or {}).get("gt") == "ref" for m in par)}
        return self._absent

    # --- phenotype
    def tier(self, gene) -> tuple[str, Optional[str]]:
        """specific, consistent, heterogeneous, inconsistent or unknown."""
        if self.model is None or not self.observed:
            return "unknown", None
        m = self.match.get(gene)
        if m is None:
            return "unknown", None
        t = self.cfg["phenotype_tiers"]
        share = self._cal(m.share)
        top = m.rank / max(1, self.n_genes)
        if share >= t["specific_min_share"]:
            return "specific", f"{gene} is the most likely gene for this phenotype (estimated share {share:.0%})"
        if top <= t["consistent_top_fraction"] and m.log_lr > 0:
            return "consistent", f"{gene} ranks {m.rank} of {self.n_genes} genes for this phenotype"
        if top <= t["heterogeneous_top_fraction"] and m.log_lr > 0:
            return "heterogeneous", f"{gene} ranks {m.rank} of {self.n_genes} genes for this phenotype, among many that fit"
        return "inconsistent", f"{gene} ranks {m.rank} of {self.n_genes} genes for this phenotype"


def _code(base: str, level: str, natural: str) -> str:
    return base if level == natural else base + _SUFFIX[level]


# ---------------------------------------------------------------- criteria

def _de_novo(x: _Ctx, i, notes) -> Optional[Evidence]:
    cfg, q, row = x.cfg["de_novo"], x.q, x.rows[i]
    mo, fa = x.case.parent("mother"), x.case.parent("father")
    x_male = row["chrom"] == "X" and x.male
    need = [("mother", mo)] if x_male else [("mother", mo), ("father", fa)]
    if any(m is None or not m.sample for _, m in need) or x.gt(i) not in ("het", "hemi"):
        return None
    calls = {rel: x.call(i, m.sample) for rel, m in need}
    if any(c is None or c.get("gt") != "ref" for c in calls.values()):
        return None                     # inherited, or a parent has no call here
    strict = q.get("require_read_counts", True)
    weak = [rel for rel, c in calls.items()
            if (c.get("dp") is None and strict) or (c.get("dp") is not None and c["dp"] < q["parent_min_depth"])
            or (c.get("alt_reads") is None and strict) or (c.get("alt_reads") or 0) > q["parent_max_alt_reads"]]
    if weak:
        notes.append(f"possibly de novo, not counted: the {' and '.join(weak)} has too few reads here or shows reads with the variant")
        return None
    # Gates specific to a de novo claim, measured on the Genome in a Bottle exome trio (README)
    flt = x.fam.filters.get(x.keys[i])
    if q.get("de_novo_needs_pass", True) and flt not in (None, "PASS", "."):
        notes.append(f"possibly de novo, not counted: the variant call did not pass the caller's filter ({flt})")
        return None
    vaf, dp = row.get("sample_vaf"), row.get("sample_dp")
    if dp is not None and dp < q["de_novo_min_depth"]:
        notes.append("possibly de novo, not counted: too few reads in the proband for a de novo claim")
        return None
    if x.gt(i) == "het" and vaf is not None and not q["de_novo_min_vaf"] <= vaf <= q["de_novo_max_vaf"]:
        notes.append(f"possibly de novo, not counted: allele fraction {vaf:.2f} does not fit a heterozygous variant (mosaic or artefact)")
        return None
    near = [k for k in x.absent_from_parents() if k != x.keys[i] and k[0] == row["chrom"] and abs(k[1] - row["pos"]) <= q["de_novo_cluster_bases"]]
    if near:
        notes.append(f"possibly de novo, not counted: {len(near)} more variant(s) within {q['de_novo_cluster_bases']} bases are also absent from both parents, "
                     "the pattern of a mapping artefact")
        return None
    if not x.good_call(i) or (strict and (row.get("sample_dp") is None or row.get("sample_alt_reads") is None)):
        notes.append("possibly de novo, not counted: the proband's own call is weak or has no read counts (depth, supporting reads or allele fraction)")
        return None
    if not x.rare(i):
        notes.append("absent from both parents but too common in the population to count as de novo evidence")
        return None
    if not x.case.affected or any(m.affected for _, m in need):
        notes.append("absent from both parents, not counted: de novo evidence needs an affected proband and unaffected parents")
        return None
    if any(m.affected is None for _, m in need):
        notes.append("absent from both parents, not counted: the case does not say whether the parents are unaffected")
        return None
    moi = inheritance(row)
    if not moi or not x.validity(i, "gene_validity"):
        notes.append("absent from both parents; the gene has no established disease link, so no de novo evidence")
        return None
    verdicts = [x.fam.parentage.get(rel, {}).get("verdict") for rel, _ in need]
    if "excluded" in verdicts or "doubtful" in verdicts:
        notes.append("absent from both parents, not counted: the genotypes do not fit a stated parent being the biological parent")
        return None
    confirmed = x.case.parentage == "confirmed" or (x.case.parentage == "auto" and all(v == "confirmed" for v in verdicts))
    tier, why = x.tier(row["csq_gene"])
    if tier == "unknown":
        tier, why = cfg["without_phenotype"], "phenotype fit to the gene could not be judged"
        if tier not in cfg["points"]:
            notes.append("absent from both parents, not counted: de novo evidence needs a phenotype that fits the gene, and "
                         + ("no phenotype terms were given" if not x.observed else "the gene has no phenotype profile to compare with"))
            return None
    pts = cfg["points"][tier][0 if confirmed else 1]
    level = strength_for(pts, cfg["strength"])
    detail = f"absent from {'the mother' if x_male else 'both parents'}, parentage {'confirmed' if confirmed else 'assumed'}; {why}"
    if level and moi == {"AR"} and not any(x.partner_class(j) in P_LP for j in x.by_gene[row["csq_gene"]] if j != i):
        k = _LEVELS.index(level) - int(cfg["recessive_drop"])
        level = _LEVELS[k] if k >= 0 else None
        detail += "; recessive gene with no second pathogenic variant, one level less"
    if level is None:
        notes.append(f"de novo ({detail}): below the strength that counts")
        return None
    code = _code("PS2", level, "strong") if confirmed else _code("PM6", level, "moderate")
    return Evidence(code, x.cfg["strength_points"][level], "family", f"de novo: {detail}")


def _pairing(x: _Ctx, i, notes) -> list[Evidence]:
    """PM3 and BP2 from the other variants the proband carries in the gene."""
    row, cfg = x.rows[i], x.cfg
    gene = row["csq_gene"]
    others = [j for j in x.by_gene.get(gene, []) if j != i and x.gt(j) in CARRIES]
    out: list[Evidence] = []
    recessive = "AR" in inheritance(row) and x.validity(i, "gene_validity")
    tier, _ = x.tier(gene)
    fits = tier in ("specific", "consistent", "heterogeneous") or (tier == "unknown" and cfg["in_trans"]["without_phenotype"])
    # not for a variant the engine already calls benign, or whose consequence gives no reason to suspect it
    usable = recessive and x.case.affected and x.rare(i) and fits and x.good_call(i) and x.candidate(i)
    if recessive and not fits and (others or x.gt(i) == "hom") and x.rare(i) and x.case.affected:
        notes.append("recessive gene, no in trans or homozygous evidence: "
                     + ("the phenotype given does not fit the gene" if tier == "inconsistent" else
                        "the evidence needs a phenotype that fits the gene, and "
                        + ("no phenotype terms were given" if not x.observed else "the gene has no phenotype profile to compare with")))
    t = cfg["in_trans"]
    best, why = 0.0, ""
    if x.gt(i) == "hom" and usable:
        if row["chrom"] == "X" and x.case.sex is None:
            notes.append("homozygous call on the X chromosome and the patient's sex was not given: not counted as homozygous")
        else:
            best, why = t["homozygous"], "homozygous in an affected patient"
    for j in others if x.gt(i) == "het" else []:
        cls = x.partner_class(j)
        name = x.rows[j].get("csq_hgvs_c") or f"{x.rows[j]['chrom']}:{x.rows[j]['pos']}"
        if x.gt(j) != "het":
            if cls in P_LP:
                notes.append(f"the patient is homozygous for {cls.replace('_', ' ')} variant {name} in the same gene: no pairing evidence for this variant")
            continue
        ph, how = x.phase(i, j)
        if ph == "cis":
            if cls in P_LP and x.base[i].classification not in P_LP and x.good_call(j):
                out.append(Evidence("BP2", cfg["in_cis"]["points"], "family", f"in cis with {cls.replace('_', ' ')} variant {name} ({how})"))
            continue
        if not usable or not x.rare(j) or cls in B_LB:
            continue
        if not x.good_call(j):
            notes.append(f"second variant {name} has a weak call (depth, supporting reads or allele fraction): no pairing evidence from it")
            continue
        pts = t["confirmed" if ph == "trans" else "phase_unknown"].get(cls, 0.0)
        if pts > best:
            best = pts
            why = (f"in trans with {cls.replace('_', ' ')} variant {name} ({how})" if ph == "trans"
                   else f"with {cls.replace('_', ' ')} variant {name}, phase not determined")
    level = strength_for(best, t["strength"])
    if best > 0 and level is None:
        notes.append(f"recessive gene, {why}: {best:g} points on the ClinGen scale, below the 0.5 that counts")
    if level:
        out.append(Evidence(_code("PM3", level, "moderate"), cfg["strength_points"][level], "family", f"recessive gene, {why}"))
    elif recessive and not x.rare(i) and others:
        notes.append("in trans evidence not used: the variant is not shown to be rare (PM2 not met: too common, or no usable population data here)")
    return out


def _biallelic(x: _Ctx, i) -> Optional[list[int]]:
    """The proband's two-allele genotype this variant is part of, in a
    recessive gene: [i] if homozygous, [i, j] with exactly one candidate
    partner not in cis, else None."""
    if x.gt(i) == "hom":
        return [i]
    if x.gt(i) != "het":
        return None
    partners = [j for j in x.candidates(x.rows[i]["csq_gene"]) if j != i and x.gt(j) == "het" and x.phase(i, j)[0] != "cis"]
    return [i, partners[0]] if len(partners) == 1 else None


def _mode(x: _Ctx, i) -> Optional[str]:
    """Which inheritance the proband's genotype fits for this gene."""
    moi, row = inheritance(x.rows[i]), x.rows[i]
    if "AR" in moi and _biallelic(x, i):
        return "AR"
    if "XL" in moi and row["chrom"] == "X":
        # a heterozygous female fits only a dominant X-linked disease
        if x.gt(i) in ("hemi", "hom") or (x.male and x.gt(i) == "het") or "X-linked dominant" in (row.get("gencc_moi") or "").split("|"):
            return "XL"
        return None
    if "AD" in moi and x.gt(i) in ("het", "hom"):
        return "AD"
    return None


def _segregation(x: _Ctx, i, notes) -> tuple[float, Optional[Evidence]]:
    """PP1 points (before the cap) and BS4, from affected relatives in the VCF."""
    cfg, row = x.cfg["segregation"], x.rows[i]
    relatives = [m for m in x.case.members if m.sample and m.sample not in x.fam.missing_samples]
    affected = [m for m in relatives if m.affected]
    if not relatives or not x.candidate(i) or not x.validity(i, "locus_validity"):
        return 0.0, None
    mode = _mode(x, i)
    if mode is None:
        return 0.0, None
    seg = nonseg = 0
    pts = 0.0
    if mode == "AR":
        geno = _biallelic(x, i)

        def has(m) -> Optional[bool]:
            if len(geno) == 1:
                c = x.call(i, m.sample)
                if not c or c.get("gt") is None:
                    return None
                return True if c["gt"] == "hom" else (False if c["gt"] in ("het", "ref") and _deep(c, x.q["relative_min_depth"]) else None)
            got = [x.carries(k, m) for k in geno]
            return True if all(g is True for g in got) else (False if any(g is False for g in got) else None)
        # the guidance counts affected siblings; an affected parent or child with the
        # same two alleles is a different situation and is left to the reviewer
        for m in affected:
            h = has(m)
            if m.relation in SIBLINGS:
                seg += h is True
            elif h is True:
                notes.append(f"affected {m.relation} has the same two-allele genotype: not counted, only siblings are")
            nonseg += h is False
        pts = seg * cfg["recessive_affected"]
        unaffected = [m for m in relatives if m.affected is False and m.relation not in ("mother", "father")]
        same = sum(has(m) is True for m in unaffected)
        if cfg["count_unaffected"]:
            pts += cfg["recessive_unaffected"] * sum(has(m) is False for m in unaffected)
            nonseg += same
        elif same:
            notes.append(f"{same} unaffected relative(s) have the same two-allele genotype: against this gene if the disease is fully penetrant")
    else:
        pool = [m for m in affected if mode == "AD" or m.sex == "male"]
        for m in pool:
            c = x.carries(i, m)
            seg += c is True
            nonseg += c is False
        if mode == "AD" and len(x.candidates(row["csq_gene"])) > 1 and seg:
            seg -= 1        # the first co-segregation only sets phase when several variants are in play
        pts = seg * (cfg["dominant_affected"] if mode == "AD" else cfg["x_linked_male"])
        carriers = sum(x.carries(i, m) is True for m in relatives if m.affected is False)
        if mode == "AD" and carriers:
            notes.append(f"{carriers} unaffected relative(s) carry the variant: not counted (reduced penetrance is common), for the reviewer to weigh")
    if nonseg and {"AD", "AR"} <= inheritance(row):
        notes.append(f"{nonseg} affected relative(s) lack the variant or the genotype; not counted against it because the gene "
                     "causes disease in both dominant and recessive form")
        return 0.0, None
    if nonseg:
        return 0.0, Evidence("BS4", cfg["bs4_points"], "family", f"{nonseg} affected relative(s) do not carry the variant or the genotype")
    return pts, None


def _phenotype_yield(x: _Ctx, i, notes) -> tuple[float, str]:
    """Share of patients with this phenotype in whom this variant's allele
    would be the cause, and the reason, for PP4."""
    row, cfg = x.rows[i], x.cfg["phenotype"]
    gene = row["csq_gene"]
    m = x.match.get(gene)
    if m is None or not x.candidate(i) or not x.case.affected:
        return 0.0, ""
    if not x.validity(i, "locus_validity"):
        return 0.0, ""
    mode = _mode(x, i)
    if mode is None:
        if x._cal(m.share) * cfg["prior_solved"] >= cfg["yield_points"][0][0]:
            notes.append(f"phenotype fits {gene}, not counted: the genotype does not fit the gene's inheritance")
        return 0.0, ""
    share = x._cal(m.share)
    y = cfg["prior_solved"] * share
    n = len(x.candidates(gene))
    alleles = 2 if mode == "AR" else 1
    if n > alleles:
        y = y * alleles / n
    why = (f"{gene} explains an estimated {share:.0%} of solved cases with this phenotype ({m.disease_name}; "
           f"matched: {', '.join(m.matched[:5]) or 'related findings only'})")
    if n > alleles:
        why += f"; shared between {n} candidate variants in the gene"
    if mode == "AR" and x.gt(i) == "het" and x.phase(i, _biallelic(x, i)[1])[0] != "trans":
        why += "; assumes the two variants are on different copies of the gene, which was not shown"
    return y, why


def patient_evidence(rows: list[dict], base: list[Result], case: Case, family: Optional[Family], rules: dict, model=None,
                     proband: str = "") -> PatientResult:
    """Patient-level evidence for every row. base holds each row's result
    from the variant-level engine; it is read, never changed."""
    x = _Ctx(rows, base, case, family or Family(), rules, model)
    x.proband = proband
    cfg = rules["patient"]
    all_ev, all_notes, pheno = [], [], []
    counts: dict[str, int] = {}
    for i, row in enumerate(rows):
        ev: list[Evidence] = []
        notes: list[str] = []
        gene = row.get("csq_gene")
        m = x.match.get(gene) if gene else None
        pheno.append(None if m is None else {"share": round(x._cal(m.share), 4), "rank": m.rank, "genes": x.n_genes, "disease": m.disease_name,
                                             "matched": m.matched})
        blocked = any(e.standalone or e.code == "BS1" for e in base[i].evidence)
        if gene and x.gt(i) in CARRIES:
            pairing = _pairing(x, i, notes)
            ev += [e for e in pairing if e.points < 0 or not blocked]
            if not blocked:
                dn = _de_novo(x, i, notes)
                if dn:
                    ev.append(dn)
                pp1, bs4 = _segregation(x, i, notes) if family else (0.0, None)
                y, why = _phenotype_yield(x, i, notes)
                pp4 = yield_points(y, cfg["phenotype"]["yield_points"])
                if pp4 and dn and cfg["de_novo"]["replaces_pp4"]:
                    notes.append("phenotype fit already counted in the de novo evidence, PP4 not added")
                    pp4 = 0.0
                if pp4 < cfg["phenotype"]["min_points"]:
                    pp4 = 0.0
                if pp1 and m is not None and x._cal(m.share) >= cfg["segregation"]["skip_when_share_at_least"]:
                    notes.append("co-segregation not counted: with a phenotype this specific to one gene it adds nothing")
                    pp1 = 0.0
                if bs4:
                    ev.append(bs4)
                    pp1 = 0.0
                if pp1 + pp4 > cfg["locus_cap"]:
                    pp4 = max(0.0, cfg["locus_cap"] - pp1)
                    pp1 = min(pp1, cfg["locus_cap"])
                for code, pts, text in (("PP1", pp1, "co-segregates with disease in the family"), ("PP4", pp4, why)):
                    k = math.floor(pts + 1e-9)
                    if k >= 1:
                        name = code if k == 1 else f"{code}_Moderate" if k < 4 else f"{code}_Strong"
                        ev.append(Evidence(name, k, "family" if code == "PP1" else "phenotype",
                                           text if code == "PP4" else f"{text}: {pts:g} points from affected relatives"))
            elif family is not None:
                _, bs4 = _segregation(x, i, notes)
                if bs4:
                    ev.append(bs4)
        for e in ev:
            counts[e.code] = counts.get(e.code, 0) + 1
        all_ev.append(ev)
        all_notes.append(notes)
    summary = {"evidence_items": dict(sorted(counts.items())), "parentage": x.fam.parentage,
               "relatives_missing_from_vcf": x.fam.missing_samples,
               "phenotype_terms_used": len(x.observed), "phenotype_terms_not_recognised": x.unknown_terms,
               "phenotype_sources": list(model.sources) if model is not None else []}
    return PatientResult(all_ev, all_notes, pheno, summary)
