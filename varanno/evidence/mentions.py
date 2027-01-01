"""How a variant is named in running text, and what a sentence says about it.

Trial eligibility criteria, drug labels and abstracts all name variants
loosely: "BRAF V600E", "BRAFV600E", "p.Val600Glu", "BRAF V600E/K", "BRAF V600
mutation", "EGFR exon 19 deletion", "KRAS wild-type". This module turns one
classified variant into the names to search for (Target) and reads a sentence
back into one of a few plain statements:

  variant          this exact change is named
  residue          the same residue is named without a specific change
  exon_class       the variant's exon and kind of change are named
  gene_mutation    mutations of the gene in general
  gene_named       the gene is named with no alteration word (e.g. a drug class)
  other_alteration the gene is named for a different change, a fusion or amplification

and whether the sentence asks for the alteration or for its absence
("wild-type", "without", "negative"). It is text matching, deliberately
conservative, and every result keeps the sentence so a reviewer can check it.
"""
from __future__ import annotations

import html
import re
from dataclasses import dataclass, field, replace
from importlib import resources

import yaml

from ..hgvs import AA3

AA1 = {v: k for k, v in AA3.items() if k != "X"}
AA1["Stop"] = "*"
_ONE = "ACDEFGHIKLMNPQRSTVWY"
_THREE = "|".join(v for k, v in AA3.items() if k not in "*X")
LEVELS = {"variant": 5, "residue": 4, "exon_class": 4, "gene_mutation": 3, "gene_named": 1, "other_alteration": 0,
          # structural findings
          "high_status": 5, "fusion_pair": 5, "amplification": 5, "deletion": 5, "gene_fusion": 4, "positive_status": 3, "gene_alteration": 3}
_COMP = str.maketrans("ACGT", "TGCA")


def load_aliases() -> dict[str, list[str]]:
    raw = yaml.safe_load(resources.files("varanno.evidence").joinpath("aliases.yaml").read_text())
    return {g: list(a) for g, a in raw["aliases"].items()}


def _one(three: str) -> str:
    """'GluAla' -> 'EA'; 'Ter' -> '*'."""
    return "".join(AA1.get(three[i:i + 3], "?") for i in range(0, len(three), 3))


@dataclass(frozen=True)
class Target:
    gene: str
    aliases: tuple[str, ...] = ()
    kind: str = "other"           # sub | nonsense | frameshift | inframe_del | inframe_ins | inframe | splice | other
    ref: str | None = None        # one-letter reference residue, for sub and nonsense
    pos: int | None = None        # first affected residue
    alt: str | None = None
    protein: tuple[str, ...] = ()  # protein-level names, most common first
    coding: tuple[str, ...] = ()   # c. names without the "c." prefix
    exon: int | None = None
    label: str = field(default="", compare=False)
    event: str | None = None      # fusion | amplification | deletion: a structural finding instead of a small variant
    partner: tuple[str, ...] = ()  # names of the other gene of a fusion

    @property
    def names(self) -> tuple[str, ...]:
        return (self.gene,) + self.aliases

    @property
    def search_terms(self) -> list[str]:
        """Names worth sending to a search service, each as a phrase."""
        if self.event:
            return self.event_phrases
        out = list(self.protein)
        out += [f"p.{p}" for p in self.protein if re.match(r"[A-Z][a-z]{2}\d", p)]
        out += [f"c.{c}" for c in self.coding]
        seen, uniq = set(), []
        for t in out:
            if t not in seen:
                seen.add(t)
                uniq.append(t)
        return uniq


    @property
    def event_phrases(self) -> list[str]:
        """How the finding is usually written, gene included ("MET amplification")."""
        if self.event == "status":
            return list(STATUS[self.gene]["phrases"])
        genes = list(self.names[:2])
        if self.event == "fusion":
            pairs = [f"{p}-{g}" for p in self.partner[:1] for g in genes[:1]] + [f"{g}-{p}" for p in self.partner[:1] for g in genes[:1]]
            return pairs + [x for g in genes for x in (f"{g} fusion", f"{g} fusions", f"{g} rearrangement", f"{g} rearrangements", f"{g}-rearranged")]
        if self.event == "amplification":
            return [x for g in genes for x in (f"{g} amplification", f"{g} amplifications", f"{g}-amplified", f"amplification of {g}")]
        return [x for g in genes for x in (f"{g} deletion", f"{g} deletions", f"{g} loss", f"loss of {g}", f"deletion of {g}", f"{g}-deleted")]


# Tumour-wide biomarkers with a high and a low state. "names" are searched and located in text;
# "high" and "low" say which state a sentence speaks of.
STATUS = {
    "TMB": {"label": "Tumour mutational burden: high",
            "names": ("TMB", "tumor mutational burden", "tumour mutational burden", "tumor mutation burden", "tumour mutation burden"),
            "phrases": ("TMB-high", "TMB-H", "high TMB", "high tumor mutational burden", "tumor mutational burden-high", "high tumour mutational burden"),
            "high": r"TMB[- ]?H(?:igh)?\b|high[- ]TMB|hypermutat\w+|"
                    r"(?:high|elevated)[- ](?:tissue |blood )?tumou?r mutation(?:al)? burden|tumou?r mutation(?:al)? burden(?: \(TMB\))?[- ]high|"
                    r"(?:TMB|burden)[^.;]{0,40}?(?:\u2265|>=|>|at least|of)\s?\d+\s?(?:mut|muts|mutations?)\s?(?:/|per)\s?(?:Mb|megabase)",
            "low": r"TMB[- ]?L(?:ow)?\b|low[- ]TMB|low tumou?r mutation(?:al)? burden|(?:TMB|burden)[^.;]{0,30}?<\s?\d+\s?mut"},
    "MSI": {"label": "Microsatellite instability: high",
            "names": ("MSI", "microsatellite instability", "dMMR", "mismatch repair", "MSS", "microsatellite stable", "pMMR"),
            "phrases": ("MSI-H", "MSI-high", "microsatellite instability-high", "high microsatellite instability", "dMMR", "mismatch repair deficient",
                        "mismatch repair deficiency"),
            "high": r"MSI[- ]?H(?:igh)?\b|high[- ](?:level )?(?:MSI|microsatellite instability)|microsatellite instability(?: \(MSI\))?[- ]high|\bdMMR\b|"
                    r"(?:mismatch repair|MMR)(?: \((?:d?MMR)\))?[- ]deficien\w+|deficien\w+ (?:in )?(?:DNA )?mismatch repair|microsatellite[- ]unstable|MSI[- ]positive",
            "low": r"\bMSS\b|microsatellite[- ]stable|microsatellite stability|\bpMMR\b|(?:mismatch repair|MMR)(?: \(p?MMR\))?[- ]proficien\w+|"
                   r"proficien\w+ (?:in )?(?:DNA )?mismatch repair|MSI[- ]?L(?:ow)?\b|non[- ]MSI[- ]?H|MSI[- ]negative"},
}


def from_biomarker(name: str) -> Target:
    """Target for a tumour-wide biomarker: 'tmb-high' or 'msi-high'."""
    key = name.strip().upper().replace("_", "-").split("-")[0]
    if key not in STATUS:
        raise ValueError(f"unknown biomarker {name!r}; expected tmb-high or msi-high")
    return Target(key, tuple(STATUS[key]["names"][1:]), label=STATUS[key]["label"], event="status")


# the gene of a fusion that treatment and trials are named after, whichever side it is on
FUSION_DRIVERS = ("ALK", "ROS1", "RET", "NTRK1", "NTRK2", "NTRK3", "FGFR1", "FGFR2", "FGFR3", "ABL1", "BRAF", "RAF1", "MET", "NRG1", "PDGFRA", "PDGFRB",
                  "RARA", "KMT2A", "EGFR", "ERBB2", "JAK2", "ESR1", "ERG", "TFE3", "NUTM1", "PAX3", "PAX7", "EWSR1", "SS18", "ETV6")


def from_event(e: dict, aliases: dict[str, list[str]] | None = None) -> Target | None:
    """Target for a copy number change or fusion listed by a tumour run."""
    al = aliases if aliases is not None else load_aliases()
    if e.get("type") == "fusion":
        g5, g3 = e.get("gene5"), e.get("gene3")
        if not g5 or not g3:
            return None
        main = next((g for g in FUSION_DRIVERS if g in (g5, g3)), g3)
        other = g5 if main == g3 else g3
        return Target(main, tuple(al.get(main, ())), label=f"{g5}::{g3} fusion", event="fusion", partner=(other,) + tuple(al.get(other, ())))
    if e.get("type") in ("amplification", "deletion") and e.get("gene"):
        return Target(e["gene"], tuple(al.get(e["gene"], ())), label=f'{e["gene"]} {e["type"]}', event=e["type"])
    return None


def target(gene: str, hgvs_p: str | None = None, hgvs_c: str | None = None, aa_change: str | None = None,
           exon: str | int | None = None, consequence: str | None = None, ref: str | None = None, alt: str | None = None,
           aliases: dict[str, list[str]] | None = None) -> Target:
    """Build the Target for one variant. ref/alt are the VCF alleles, used only
    to spell out the bases of a deletion or duplication ("c.5266dupC")."""
    gene = (gene or "").split("|")[0]
    al = tuple((aliases if aliases is not None else load_aliases()).get(gene, ()))
    kind, r, pos, a, prot = "other", None, None, None, []
    p = (hgvs_p or "").removeprefix("p.").strip("()")
    if m := re.fullmatch(rf"({_THREE})(\d+)({_THREE}|Ter)", p):
        r, pos, a = AA1[m[1]], int(m[2]), AA1[m[3]]
    elif aa_change and (m := re.fullmatch(rf"([{_ONE}])(\d+)([{_ONE}*])", aa_change)):
        r, pos, a = m[1], int(m[2]), m[3]
    if r:
        r3, a3 = AA3[r], AA3[a]
        if a == "*":
            kind = "nonsense"
            prot = [f"{r}{pos}*", f"{r}{pos}X", f"{r3}{pos}Ter", f"{r3}{pos}*", f"{r3}{pos}X", f"{r}{pos}Ter", f"{r3}{pos}Stop"]
        elif a != r:
            kind = "sub"
            prot = [f"{r}{pos}{a}", f"{r3}{pos}{a3}"]
        else:
            kind = "synonymous"
            prot = [f"{r}{pos}{a}", f"{r3}{pos}=", f"{r3}{pos}{a3}"]
    elif m := re.fullmatch(rf"({_THREE})(\d+)({_THREE})?fs(?:Ter\d+|\*\d+)?", p):
        kind, r, pos = "frameshift", AA1[m[1]], int(m[2])
        n = AA1[m[3]] if m[3] else ""
        prot = ([f"{r}{pos}{n}fs", f"{m[1]}{pos}{m[3]}fs"] if n else []) + [f"{r}{pos}fs", f"{m[1]}{pos}fs"]
    elif m := re.fullmatch(rf"({_THREE})(\d+)(?:_({_THREE})(\d+))?(delins|del|dup|ins)((?:{_THREE})*)", p):
        r, pos = AA1[m[1]], int(m[2])
        rng1 = f"{r}{pos}" + (f"_{AA1[m[3]]}{m[4]}" if m[3] else "")
        rng3 = f"{m[1]}{pos}" + (f"_{m[3]}{m[4]}" if m[3] else "")
        tail1, tail3 = _one(m[6]), m[6]
        kind = {"del": "inframe_del", "dup": "inframe_ins", "ins": "inframe_ins", "delins": "inframe"}[m[5]]
        prot = [f"{rng1}{m[5]}{tail1}", f"{rng3}{m[5]}{tail3}"]
        if m[5] == "del" and not m[3]:
            prot += [f"del{r}{pos}", f"\u0394{r}{pos}"]          # delF508, ΔF508
        if m[3]:
            prot.append(f"{rng1.replace('_', '-')}{m[5]}{tail1}")  # E746-A750del
    elif consequence and consequence.startswith("splice"):
        kind = "splice"
    coding = []
    c = (hgvs_c or "").removeprefix("c.")
    if c:
        coding.append(c)
        if m := re.fullmatch(r"(.+?)(del|dup)", c):
            # older papers write the bases out: c.68_69delAG, c.5266dupC
            r_, a_ = (ref or ""), (alt or "")
            bases = r_[len(a_):] if m[2] == "del" and len(r_) > len(a_) else a_[len(r_):] if len(a_) > len(r_) else ""
            if not bases and m[2] == "del" and len(r_) > len(a_) >= 1:
                bases = r_[1:]
            if 0 < len(bases) <= 12 and set(bases) <= set("ACGT"):
                coding += [f"{c}{bases}", f"{c}{bases.translate(_COMP)[::-1]}"]
        if kind == "other" and re.search(r"\d[+-]\d", c):
            kind = "splice" if re.search(r"[+-][12](?!\d)", c) else "intronic"
    ex = None
    if exon is not None and (m := re.match(r"(\d+)", str(exon))):
        ex = int(m[1])
    label = f"{gene} " + (f"{r}{pos}{a}" if kind in ("sub", "nonsense") else (prot[0] if prot else (f"c.{c}" if c else "variant")))
    return Target(gene, al, kind, r, pos, a, tuple(dict.fromkeys(prot)), tuple(dict.fromkeys(coding)), ex, label)


def from_row(row: dict, aliases: dict[str, list[str]] | None = None) -> Target:
    """Target for one row of a table written by `varanno run`."""
    return target(row.get("csq_gene") or "", row.get("csq_hgvs_p"), row.get("csq_hgvs_c"), row.get("csq_aa_change"),
                  row.get("csq_exon"), row.get("csq_consequence"), row.get("ref"), row.get("alt"), aliases)


# --- text -------------------------------------------------------------------
_TAG = re.compile(r"<[^>]{1,80}>")
_WS = re.compile(r"[ \t\u00a0\u2009\u202f]+")


def clean(text: str | None) -> str:
    """Plain text: tags and entities removed, arrows and dashes normalised."""
    if not text:
        return ""
    t = html.unescape(_TAG.sub("", html.unescape(text)))
    t = t.replace("\u2192", ">").replace("->", ">").replace("\u2010", "-").replace("\u2011", "-").replace("\u2013", "-").replace("\u2014", "-")
    t = t.replace("\u2217", "*").replace("\uff0a", "*")
    return _WS.sub(" ", t)


def sentences(text: str) -> list[str]:
    out = []
    for line in clean(text).splitlines():
        # structured abstracts arrive with the headings glued on: "...study.MethodsWe genotyped"
        line = re.sub(r"(?<=[a-z\)\]])\.(?=[A-Z][a-z])", ". ", line)
        line = line.strip(" \t*\u2022-")
        if not line:
            continue
        # not after "e.g." / "i.e." / "vs." or a single capital (initials)
        parts = re.split(r"(?<![ (]e\.g\.)(?<![ (]i\.e\.)(?<! vs\.)(?<!\b[A-Z]\.)(?<=[.;?!])\s+(?=[A-Z(\[\d])", line)
        out += [p.strip() for p in parts if p.strip()]
    return out


def _family_forms(name: str) -> list[str]:
    """Shared spellings of numbered gene families: BRCA1/2, FGFR1-3, NTRK1/2/3."""
    m = re.fullmatch(r"([A-Z]{2,6})([1-9])", name)
    if not m:
        return []
    pre, d = re.escape(m[1]), int(m[2])
    out = [rf"{pre}[1-9](?:/[1-9])*/{d}(?:/[1-9])*", rf"{pre}{d}(?:/[1-9])+"]
    out += [rf"{pre}{a}-{b}" for a in range(1, d + 1) for b in range(d, 10) if a != b]
    return out


def _gene_re(t: Target) -> re.Pattern:
    if t.event == "status":
        return re.compile(rf"(?<![A-Za-z0-9]){_names_re(t.names)}(?![a-z])", re.I)
    names = sorted(set(t.names), key=len, reverse=True)
    body = "|".join([f for n in names for f in _family_forms(n)] + [re.escape(n) for n in names])
    # "BRAFV600E" (a superscript flattened) and "BRCAm" still name the gene
    return re.compile(rf"(?<![A-Za-z0-9])(?:{body})(?:(?![A-Za-z0-9])|(?=[A-Z]\d)|(?=(?:mut|wt|m)\b))")


def _lb(t: Target) -> str:
    """Left boundary of a protein-change token: a non-word character, or the gene name itself."""
    return "(?:(?<![A-Za-z0-9])" + "".join(rf"|(?<={re.escape(n)})" for n in set(t.names)) + ")"


def _names_re(names) -> str:
    return "(?:" + "|".join(re.escape(n) for n in sorted(set(names), key=len, reverse=True)) + ")"


_SEP = r"\s?(?:-|\u2013|::|:|/|\s)\s?"
_EVENT_WORDS = {"fusion": r"fusions?|fused|rearrang\w*|translocat\w*|gene partners?",
                "amplification": r"amplif\w*|copy[- ]number gains?|gene gains?|high[- ]level gains?|increased (?:gene )?copy number|polysomy",
                "deletion": r"delet\w*|loss(?! of function)|copy[- ]number loss|homozygous loss|null\b|biallelic inactivation"}
# genes whose "positive" status means the rearrangement, by how they are tested
_POSITIVE_MEANS_FUSION = ("ALK", "ROS1", "RET", "NTRK1", "NTRK2", "NTRK3", "NTRK")


def exact_re(t: Target) -> re.Pattern | None:
    """Matches any full name of this variant."""
    if t.event == "status":
        return re.compile(STATUS[t.gene]["high"], re.I)
    if t.event:
        g, w = _names_re(t.names), _EVENT_WORDS[t.event]
        alts = [rf"(?<![A-Za-z0-9]){g}(?:\sgene)?[\s-]{{0,2}}(?:{w})", rf"(?:{w})\s(?:of|in|involving)\s(?:the\s)?{g}(?![A-Za-z0-9])"]
        if t.event == "fusion" and t.partner:
            p = _names_re(t.partner)
            alts = [rf"(?<![A-Za-z0-9]){p}{_SEP}{g}(?![A-Za-z0-9])", rf"(?<![A-Za-z0-9]){g}{_SEP}{p}(?![A-Za-z0-9])"] + alts
        return re.compile("|".join(alts), re.I)
    alts = []
    for p in t.protein:
        e = re.escape(p)
        if t.kind == "frameshift":
            e += r"(?:s|[*X]|Ter)*\d*"          # fs, fs*12, fsTer12
        alts.append(rf"{_lb(t)}(?:p\.)?\(?{e}(?![A-Za-z0-9*])")
    for c in t.coding:
        e = re.escape(c)
        if c.endswith(("del", "dup")):
            e += r"[ACGT]{0,12}"
        alts.append(rf"(?<![A-Za-z0-9_+*\-])(?:c\.)?{e}(?![A-Za-z0-9>])")
    return re.compile("|".join(alts)) if alts else None


_GENERIC_CHANGE = re.compile(
    rf"(?:p\.)?\(?(?:[{_ONE}]\d{{1,4}}(?:[{_ONE}*X]|fs|del|dup|ins)|(?:{_THREE})\d{{1,4}}(?:{_THREE}|Ter|fs|del|dup|ins|\*)|"
    rf"[{_ONE}]\d{{1,4}}_[{_ONE}]\d{{1,4}}(?:del|dup|ins)|c\.\d+[^\s,;)]*)")
_EXON = re.compile(r"\b(?:exons?|ex)\.?\s?(\d{1,2})((?:\s?(?:/|,|or|and|&|-)\s?(?:exon\s)?\d{1,2})*)\s?"
                   r"(in-?frame\s)?(deletions?|del\b|insertions?|ins\b|duplications?|dup\b|skipping|skip\b|mutations?|alterations?|variants?)?", re.I)
_MUT = re.compile(r"mutat|mutant|\bmut\b|alteration|altered|variant|aberration|deleterious|pathogenic|loss[- ]of[- ]function|"
                  r"gain[- ]of[- ]function|activating|inactivat|deficien|truncat|frameshift|missense|nonsense|deletion|insertion|indel|\bmt\b", re.I)
_OTHER = re.compile(r"fusion|rearrang|translocat|amplif|overexpress|over-expression|copy number|\bIHC\b|\bFISH\b|"
                    r"\b[0-3]\+|expression|expressing|methylat|\bpositive\b|\bhigh\b|\blow\b|protein loss", re.I)
_EG = re.compile(r"e\.g\.|such as|including|for example|\bincl\.|\bany\b", re.I)
_NEG_WORD = (r"(?:wild[- ]?type|\bWT\b|\bwt\b|negative\b|\bunmutated\b|non-?mutated|not mutated|\babsent\b|"
             r"not (?:detected|present|identified))")
_NEG_AFTER = re.compile(r"^(?:m|mut)?(?:(?:\s?/\s?|,\s|,?\sand\s|,?\sor\s)[A-Z][A-Za-z0-9-]{1,7})*"
                        r"(?:[\s-]+(?:[a-z]+|[A-Z]\d+[A-Z*]?(?:/[A-Z])*|[pc]\.\S+|\(\S+\))){0,4}[\s-]*" + _NEG_WORD)
_NEG_BEFORE = re.compile(r"(?:wild[- ]?type|\bWT\b)[\s-]+(?:for\s)?(?:the\s)?$", re.I)      # "wild-type BRAF"
# a negator that governs a whole list: "no EGFR mutation, ALK rearrangement or BRAF V600E mutation"
_NEGATOR = re.compile(r"\bno\b|\bwithout\b|\babsence of\b|\black(?:ing|s)? of\b|\bnegative for\b|\bfree of\b|\bother than\b|"
                      r"\b(?:not|never) (?:have|had|harbou?r|harbou?ring|carry|carrying)\b|\bexclud(?:e|es|ing)\b|^excluded\b|"
                      r"\bnegative (?:test )?(?:results? )?for\b", re.I)
# "... or BRAF V600E mutation are not eligible", "... the results must be negative"
_NEG_TAIL = re.compile(r"^[^.;]{0,220}?\b(?:(?<!who )(?<!that )(?:is|are|will be|should be|must be|were|was)\s(?:not eligible|ineligible|excluded|not allowed|not permitted|negative)"
                       r"|results? must be negative|must (?:test|be tested) negative)\b", re.I)
_FILLER = re.compile(r"\b(?:known|documented|confirmed|activating|sensiti[sz]ing|actionable|driver|targetable|oncogenic|genomic|genetic|molecular|"
                     r"any|a|an|the|of|in|for|following|presence|evidence|such|as|including|other|tumou?rs?|with|gene|genes|protein|that|"
                     r"encodes|encoding|ie|i\.e\.|e\.g\.|eg|skipping|exon|exons|status|positive|type|types|class|point|somatic|germline|"
                     r"previously|identified|detected|patients?|subjects?|participants?|must|have|has|harbou?r(?:ing)?s?)\b", re.I)
_NEUTRAL = re.compile(r"(?:mutant|mutated|mutation|positive)\s(?:or|and|/)\s(?:wild[- ]?type|WT\b|negative)|(?:wild[- ]?type|WT|negative)\s(?:or|and|/|vs\.?)\s"
                      r"|regardless of|irrespective of|independent of|\bany\b[^.;]{0,30}\bstatus\b|status (?:is )?not (?:necessary|required)|"
                      r"status must be known|status (?:is )?known", re.I)
_DRUG_AFTER = re.compile(r"^(?:\s[A-Z]\d+[A-Z*]?(?:/[A-Z])*)?(?:\s?/\s?[A-Za-z0-9-]+|\s(?:and|or|and/or|\+|plus|\+/-)\s?[A-Za-z0-9-]+)*[\s-]*(?:kinase\s)?(?:inhibit|targeted|targeting|directed|"
                         r"blockade|TKIs?\b|therap|treatment|antagonist|antibod|containing|based|degrader|agent|regimen|pathway)", re.I)
_DRUG_BEFORE = re.compile(r"(?:targeting|against|inhibitors? of|inhibition of|anti-|directed (?:at|against)|targets)\s?(?:the\s)?$", re.I)


# "any KRAS mutation other than G12C", "KRAS mutations except G12C", "but not G12C": the named change is the one left out
_EXCEPT_BEFORE = re.compile(r"(?:(?:\bother than\b|\bexcept(?: for)?\b|\bexcluding\b|\bapart from\b|\baside from\b)\s(?:the\s|an?\s)?(?:[A-Za-z0-9-]+\s){0,2}"
                            r"|\bnot\s(?:the\s|an?\s)?)[(\s]*$", re.I)


def _list_negated(s: str, start: int) -> bool:
    """True when a negator earlier in the sentence governs a list that the
    gene mention at `start` belongs to."""
    before = s[max(0, start - 260): start]
    last = None
    for m in _NEGATOR.finditer(before):
        last = m
    if not last:
        return False
    between = before[last.end():]
    # "epidermal growth factor receptor (EGFR)": another gene spelled out is still one item of the list
    between = re.sub(r"(?:\b[a-z][a-z0-9-]*\s){1,8}\(\s?([A-Z][A-Z0-9-]{1,9})\s?\)", r"\1", between)
    between = re.sub(r"\([^()]{0,240}\)", " ", between)        # "(including, but not limited to, exon 19 deletion ...)": an aside, not the list
    if re.search(r"[.;]|\bbut\b|\bunless\b|\bexcept\b|\bhowever\b", between):
        return False
    for chunk in re.split(r",|\bor\b|\band\b|[()\[\]:]|\\", between):
        rest = _FILLER.sub(" ", chunk)
        rest = _MUT.sub(" ", rest)
        rest = _OTHER.sub(" ", rest)
        # gene symbols and change names: at least two capitals or digits (so not a Title Case word)
        rest = re.sub(r"\b(?=[A-Za-z0-9/-]*[A-Z0-9][A-Za-z0-9/-]*[A-Z0-9])[A-Za-z0-9/-]+\b", " ", rest)
        if len(re.findall(r"[A-Za-z]{2,}", rest)) > 1:
            return False
    return True


_BEFORE = re.compile(r"(?:\bno\b|\bwithout\b|\babsence of\b|\black(?:ing|s)?(?: of)?\b|\bnegative for\b|\bfree of\b|"
                         r"\b(?:not|never) (?:have|had|harbou?r|harbou?ring|carry|carrying|contain|possess|be)\b|\bexclud\w+\b|"
                         r"wild[- ]?type|\bWT\b)[:,]?(?:[\s-]+[\w/-]+){0,4}[\s-]*$", re.I)


_BEFORE = re.compile(r"(?:(" + _MUT.pattern + r")|(" + _OTHER.pattern + r"))[a-z]*\s(?:(?:in|of|the|at|within|on|for|to|a|an)\s){0,3}$", re.I)


def _alteration_word(s: str, start: int, end: int) -> str | None:
    """'mutation' or 'other' for the alteration word that belongs to a gene
    mention: the first one after it, else one directly before it
    ("mutations in the BRAF gene", "amplification of MET")."""
    after = s[end: end + 38]
    if re.match(r"(?:m|mut)\b", after):          # BRCAm, EGFRmut
        return "mutation"
    if re.match(r"[+-](?:[,;\s)/]|$)", after):   # "HER2-", "ER+": receptor status, not a mutation
        return "other"
    hits = [(m.start(), "mutation") for m in [_MUT.search(after)] if m] + [(m.start(), "other") for m in [_OTHER.search(after)] if m]
    if hits:
        return min(hits)[1]
    m = _BEFORE.search(s[max(0, start - 60): start])
    return None if not m else "mutation" if m[1] else "other"


@dataclass
class Mention:
    level: str
    negated: bool
    sentence: str
    detail: str = ""     # what was matched, e.g. "V600E", "exon 19 deletion"
    status_word: bool = False   # negated by "wild-type", "negative", "not detected"

    @property
    def rank(self) -> int:
        # "BRAF wild-type" names no mutation word, yet it is a statement about BRAF mutations
        return max(LEVELS[self.level], 3) if self.status_word else LEVELS[self.level]


def _residue_scan(text: str, t: Target) -> tuple[str | None, str]:
    """For a single-residue change: is the same change, the bare residue, or a
    different change at that residue named?"""
    if t.kind not in ("sub", "nonsense") or not t.ref:
        return None, ""
    r1, r3 = re.escape(t.ref), AA3[t.ref]
    tok = re.compile(rf"{_lb(t)}(?:p\.)?\(?(?:{r1}|{r3}){t.pos}(?:({_THREE}|Ter)|([{_ONE}*X]))?((?:\s?/\s?(?:{_THREE}|[{_ONE}*X]))*)"
                     rf"(?:(?![A-Za-z0-9*])|(?=mut))")
    best, detail = None, ""
    for m in tok.finditer(text):
        alts = []
        if m[1]:
            alts.append(AA1.get(m[1], "?"))
        if m[2]:
            alts.append(m[2])
        alts += [AA1.get(x.strip(), x.strip()) for x in m[3].split("/") if x.strip()]
        if not alts:
            lvl = "residue"
        elif t.alt in alts or (t.alt == "*" and "X" in alts):
            lvl = "variant"
        elif "X" in alts:
            lvl = "residue"          # G12X: any change at the residue
        else:
            lvl = "other_alteration"
        if best is None or LEVELS[lvl] > LEVELS[best]:
            best, detail = lvl, m[0].strip("( ")
    if re.search(rf"\bnon[- ]?(?:{r1}|{r3}){t.pos}(?![0-9])", text) and best != "variant":
        return "other_alteration", f"non-{t.ref}{t.pos}"
    if best != "variant":
        for m in re.finditer(r"\bcodons?\s(\d{1,4})((?:\s?(?:/|,|or|and)\s?\d{1,4})*)", text, re.I):
            nums = {int(m[1])} | {int(x) for x in re.findall(r"\d+", m[2])}
            lvl = "residue" if t.pos in nums else "other_alteration"
            if best is None or LEVELS[lvl] > LEVELS[best]:
                best, detail = lvl, m[0]
    return best, detail


def _exon_scan(text: str, t: Target) -> tuple[str | None, str]:
    best, detail = None, ""
    for m in _EXON.finditer(text):
        nums = {int(m[1])} | {int(x) for x in re.findall(r"\d+", m[2])}
        word = (m[4] or "").lower()
        if not word:
            continue
        if t.exon in nums:
            kinds = {"del": ("inframe_del",), "ins": ("inframe_ins",), "dup": ("inframe_ins",), "ski": ("splice",),
                     "mut": ("sub", "nonsense", "frameshift", "inframe_del", "inframe_ins", "inframe", "splice"),
                     "alt": ("sub", "nonsense", "frameshift", "inframe_del", "inframe_ins", "inframe", "splice"),
                     "var": ("sub", "nonsense", "frameshift", "inframe_del", "inframe_ins", "inframe", "splice")}[word[:3]]
            lvl = "exon_class" if t.kind in kinds else "other_alteration"
        else:
            lvl = "other_alteration"
        if best is None or LEVELS[lvl] > LEVELS[best]:
            best, detail = lvl, m[0].strip()
    return best, detail


_EXPANSION_STOP = re.compile(r"\b(?:with|no|without|of|in|for|and|or|the|a|an|known|sensiti[sz]ing|activating|have|has|whose|tumou?rs?|"
                             r"patients?|cancer|harbou?r(?:ing)?|positive|negative|mutated|mutant|documented|confirmed)\b", re.I)


def _unexpand(m: re.Match) -> str:
    """Drop the words that spell a gene's name out before "(GENE)", keeping
    any ordinary words in front of them."""
    words = m[0][: m[0].rindex("(")].split()
    keep = 0
    for i, w in enumerate(words):
        if _EXPANSION_STOP.fullmatch(w):
            keep = i + 1
    return " ".join(words[:keep] + [m[1]])


_CONDITIONAL = re.compile(r"\bif\b[^,.;]{0,40}$", re.I)


def read_sentence(sentence: str, t: Target) -> Mention | None:
    """What one sentence says about the target, or None when it names neither
    the gene nor the variant."""
    if t.event == "status":
        return _read_status(sentence, t)
    if t.event:
        return _read_event(sentence, t)
    s = clean(sentence)
    # "epidermal growth factor receptor (EGFR)" -> "EGFR": the spelled-out name hides the words around the gene
    names = "|".join(re.escape(n) for n in sorted(set(t.names), key=len, reverse=True))
    s = re.sub(rf"(?:\b[A-Za-z][a-z0-9-]*\s){{1,8}}\(\s?({names})\s?\)", _unexpand, s)
    genes = list(_gene_re(t).finditer(s))
    ex = exact_re(t)
    m_exact = ex.search(s) if ex else None
    # a c. name or a full protein name counts only with the gene in the sentence,
    # except long unambiguous names; short ones (R132H) occur in several genes
    if not genes:
        return None
    level, detail = None, ""
    if m_exact:
        level, detail = "variant", m_exact[0].strip("( ")
    # windows of text that belong to a mention of our gene
    near = " ".join(s[max(0, g.start() - 12): g.end() + 40] for g in genes)
    if level is None:
        lvl, d = _residue_scan(near, t)
        if lvl:
            level, detail = lvl, d
    if level in (None, "other_alteration"):
        lvl, d = _exon_scan(near, t)
        if lvl and (level is None or LEVELS[lvl] > LEVELS[level]):
            level, detail = lvl, d
    if level is None:
        # not a stretch of a gene symbol ("K3C" in PIK3CA): the token starts a word or follows the gene name, and ends a word
        specific = [m[0] for m in _GENERIC_CHANGE.finditer(near)
                    if (m.start() == 0 or not near[m.start() - 1].isalnum() or near[:m.start()].endswith(tuple(t.names)))
                    and not (m[0][-1].isalnum() and near[m.end():m.end() + 1].isalnum())]
        if specific:
            level, detail = "other_alteration", specific[0]
    if level == "other_alteration" and not (t.protein or t.coding or t.exon):
        level = "gene_mutation"      # a target that is the gene itself: any named change of it is a mutation of the gene
    # mentions that are about a drug ("BRAF inhibitor") say nothing about the patient's tumour
    own = [g for g in genes if not (_DRUG_AFTER.search(s[g.end(): g.end() + 60]) or _DRUG_BEFORE.search(s[max(0, g.start() - 30): g.start()]))]
    if not own:
        return Mention("gene_named", False, s if len(s) <= 400 else _excerpt(s, genes[0].start()), "named as a drug target")
    # "..., and if RAS wild-type, an anti-EGFR therapy": a condition on something else, not a statement about eligibility
    cond = [g for g in own if _CONDITIONAL.search(s[max(0, g.start() - 45): g.start()])]
    if cond and len(cond) == len(own):
        return Mention("gene_named", False, s if len(s) <= 400 else _excerpt(s, genes[0].start()), "named in a condition")
    words = [_alteration_word(s, g.start(), g.end()) for g in own]
    generic = "mutation" in words
    if level == "other_alteration" and generic and _EG.search(s):
        level, detail = "gene_mutation", "mutation (examples named)"
    if level is None:
        if generic:
            level, detail = "gene_mutation", "mutation"
        elif "other" in words:
            level, detail = "other_alteration", "fusion, amplification or expression"
        else:
            level = "gene_named"
    negated, status_word = False, False
    if not _NEUTRAL.search(s):
        for g in own:
            if _NEG_AFTER.search(s[g.end(): g.end() + 90]):
                negated = status_word = True
            elif (_NEG_BEFORE.search(s[max(0, g.start() - 70): g.start()]) or _list_negated(s, g.start())
                  or _NEG_TAIL.search(s[g.end():])):
                negated = True
            if negated:
                break
        if not negated and level == "variant" and m_exact and _EXCEPT_BEFORE.search(s[max(0, m_exact.start() - 45): m_exact.start() + (len(m_exact[0]) - len(m_exact[0].lstrip("( ")))]):
            negated = True
    return Mention(level, negated, s if len(s) <= 400 else _excerpt(s, genes[0].start()), detail, status_word)


def _read_status(sentence: str, t: Target) -> Mention | None:
    """What one sentence says about a tumour-wide biomarker being high.

    high_status, not negated   the sentence speaks of the high state ("MSI-H or dMMR")
    high_status, negated       it speaks of the low state ("MSS", "pMMR"), or denies the high one
    gene_named                 the biomarker is named without a state, or with both ("MSI-H or MSS")
    """
    s = clean(sentence)
    cfg = STATUS[t.gene]
    high = list(re.finditer(cfg["high"], s, re.I))
    low = list(re.finditer(cfg["low"], s, re.I))
    high = [h for h in high if not any(m.start() <= h.start() < m.end() for m in low)]      # "non-MSI-H" is the low state only
    if not high and not low and not _gene_re(t).search(s):
        return None
    text = s if len(s) <= 400 else _excerpt(s, (high or low or [_gene_re(t).search(s)])[0].start())
    if (high and low) or (not high and not low) or _NEUTRAL.search(s):
        return Mention("gene_named", False, text, "named without one state")
    if low:
        denied = any(_NEGATOR.search(s[max(0, m.start() - 40): m.start()]) for m in low)      # "not MSS" is rare but means high
        return Mention("high_status", not denied, text, low[0][0], status_word=True)
    negated = False
    for m in high:
        if (re.search(r"\b(?:no|not|non|without|absence of|lack of|excluding|other than)[\s-](?:\w+\s){0,3}$", s[max(0, m.start() - 45): m.start()], re.I)
                or _list_negated(s, m.start()) or _NEG_TAIL.search(s[m.end():])):
            negated = True
            break
    return Mention("high_status", negated, text, high[0][0])


_GENERIC_ALTERATION = re.compile(r"alteration|altered|aberration|abnormalit|genomic (?:event|change)|molecular (?:alteration|driver)|driver", re.I)
_SMALL_VARIANT = re.compile(r"\bexon\s?\d+|skipping|(?<![A-Za-z0-9])[A-Z]\d{2,4}[A-Z*X](?![A-Za-z0-9])|\bcodon \d+|point mutation|kinase domain mutation", re.I)
_POSITIVE = re.compile(r"^(?:\sgene)?[\s-]?(?:positive|\+)(?![A-Za-z0-9])|^[\s-]?(?:overexpress|over-express|high expression|IHC\s?3\+)", re.I)
_NEGATIVE_STATUS = re.compile(r"^(?:\sgene)?[\s-]?(?:negative|neg\b|non-?rearranged|non-?amplified|intact|proficient)|^-(?:[,;\s)/]|$)", re.I)


def _read_event(sentence: str, t: Target) -> Mention | None:
    """What one sentence says about a fusion, amplification or deletion.

    The gene-level reading (negation, drug names, conditions) is the same as
    for a small variant; the level says how exactly the finding is named:
    fusion_pair, amplification, deletion (the finding itself), gene_fusion (a
    fusion or rearrangement of the gene, partner not named), positive_status
    ("HER2-positive", "MET overexpression": a different test), gene_alteration
    (alterations of the gene in general). A sentence that asks only for a
    mutation of the gene is other_alteration for a fusion or amplification.
    """
    base = read_sentence(sentence, replace(t, event=None, partner=()))
    if base is None or base.detail in ("named as a drug target", "named in a condition"):
        return base
    s = re.sub(rf"\(\s?({_names_re(t.names)})\s?\)", r" \1", clean(sentence))      # "anaplastic lymphoma kinase (ALK)-positive"
    genes = list(_gene_re(t).finditer(s))
    words = re.compile(_EVENT_WORDS[t.event], re.I)
    level, detail, negated = None, "", base.negated
    if t.event == "fusion" and t.partner:
        g, p = _names_re(t.names), _names_re(t.partner)
        if m := re.search(rf"(?<![A-Za-z0-9])(?:{p}{_SEP}{g}|{g}{_SEP}{p})(?![A-Za-z0-9])", s):
            level, detail = "fusion_pair", m[0]
    for gm in genes:
        after, before = s[gm.end(): gm.end() + 45], s[max(0, gm.start() - 45): gm.start()]
        if _NEGATIVE_STATUS.search(after):
            negated = True
        if level in ("fusion_pair", t.event):
            continue
        m = words.search(after)
        if m and re.search(r"[.;]", after[: m.start()]):
            m = None
        if m and re.search(r"\b(?:no|not|non|without|absence|lack|negative)\b", after[: m.start()], re.I):
            negated = True                                                       # "HER2 2+ with no amplification by FISH"
        m = m or re.search(rf"(?:{_EVENT_WORDS[t.event]})\s(?:of|in|involving|or \w+ of)\s(?:the\s)?$", before, re.I)
        if m:
            found = "gene_fusion" if t.event == "fusion" else t.event
            if level is None or LEVELS[found] > LEVELS[level]:
                level, detail = found, m[0].strip()
        elif _POSITIVE.search(after) and level is None:
            if t.event == "fusion" and t.gene in _POSITIVE_MEANS_FUSION:
                level, detail = "gene_fusion", "positive"
            elif t.event == "amplification":
                level, detail = "positive_status", "positive or overexpressed"
    if level is None:
        near = " ".join(s[max(0, g.start() - 40): g.end() + 50] for g in genes)
        if _SMALL_VARIANT.search(near) and t.event != "deletion":
            level, detail = "other_alteration", "a mutation or exon change"       # "MET exon 14 skipping alterations" is not the amplification
        elif _GENERIC_ALTERATION.search(near) or (t.event == "deletion" and base.level == "gene_mutation"):
            level, detail = "gene_alteration", "alteration of the gene"
        elif base.level == "gene_named":
            level = "gene_named"
        else:
            level, detail = "other_alteration", base.detail or "another kind of alteration"
    return Mention(level, negated, base.sentence, detail, base.status_word)


def _excerpt(s: str, at: int, width: int = 380) -> str:
    a = max(0, at - width // 2)
    b = min(len(s), a + width)
    return ("\u2026" if a else "") + s[a:b].strip() + ("\u2026" if b < len(s) else "")


def read_text(text: str | None, t: Target) -> list[Mention]:
    """Every sentence of a text that names the gene, read one by one."""
    out = []
    for s in sentences(text or ""):
        m = read_sentence(s, t)
        if m:
            out.append(m)
    return out


def best(mentions: list[Mention], negated: bool = False) -> Mention | None:
    pick = [m for m in mentions if m.negated == negated and m.rank > 0]
    return max(pick, key=lambda m: m.rank) if pick else None
