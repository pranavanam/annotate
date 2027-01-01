"""Open clinical trials for a variant, from ClinicalTrials.gov.

Search is wide and reading is strict. Every open interventional trial whose
record names the gene (in the eligibility criteria or anywhere the site's own
search looks) is fetched; each is then read sentence by sentence to see what
it says about the gene: this exact variant, the residue, the exon and kind of
change, mutations in general, or the absence of a mutation. Inclusion and
exclusion criteria are read separately, so a trial that excludes the
alteration is never offered as a match.

The result says where the match was found and quotes the sentence. It is a
shortlist for a reviewer, not an eligibility decision: age, stage, prior
treatment and every other criterion still have to be read in the record.
"""
from __future__ import annotations

import re
from importlib import resources

import yaml

from .fetch import Fetcher
from .mentions import LEVELS, Mention, Target, clean, read_text

API = "https://clinicaltrials.gov/api/v2/studies"
OPEN = "RECRUITING,NOT_YET_RECRUITING,ENROLLING_BY_INVITATION"
FIELDS = ("NCTId,BriefTitle,OfficialTitle,OverallStatus,Phase,StudyType,Condition,Keyword,BriefSummary,EligibilityCriteria,"
          "InterventionType,InterventionName,LeadSponsorName,LastUpdatePostDate,StatusVerifiedDate,LocationCountry,LocationFacility,LocationCity")
PAGE = 500
MAX_PAGES = 6
WIDE_LIMIT = 1500      # above this many records for a gene, other tumour types are searched by variant name
_WHERE_ORDER = {"inclusion criteria": 0, "title": 1, "conditions and keywords": 2, "summary": 3, "exclusion criteria (as an exception)": 4}
_PHASE = {"PHASE3": 4, "PHASE2": 3, "PHASE1": 2, "EARLY_PHASE1": 1, "PHASE4": 4, "NA": 0}


def _term(t: Target) -> str:
    names = " OR ".join(f'"{n}"' if re.search(r"[^A-Za-z0-9]", n) else n for n in dict.fromkeys(t.names))
    return f"AREA[EligibilityCriteria]({names}) OR AREA[BasicSearch]({names})"


def _pages(fx: Fetcher, params: dict) -> tuple[list[dict], list[dict], int | None, bool]:
    studies, recs, total, token, truncated = [], [], None, None, False
    for page in range(MAX_PAGES):
        q = dict(params, pageSize=PAGE, countTotal="true")
        if token:
            q["pageToken"] = token
        data, rec = fx.get_json(API, q, source="clinicaltrials_gov")
        recs.append(rec)
        total = data.get("totalCount", total)
        studies += data.get("studies", [])
        token = data.get("nextPageToken")
        if not token:
            break
    else:
        truncated = bool(token)
    return studies, recs, total, truncated


def split_criteria(text: str | None) -> tuple[str, str]:
    """(inclusion, exclusion). Text before any heading counts as inclusion."""
    inc, exc, cur = [], [], "inc"
    for line in clean(text).splitlines():
        low = line.lower()
        head = len(line.strip()) < 90
        if head and re.search(r"\bexclusion\b", low) and not re.search(r"\binclusion\b.*\band\b|\bno exclusion", low):
            cur = "exc"
            continue
        if head and re.search(r"\binclusion\b", low) and "exclusion" not in low:
            cur = "inc"
            continue
        (inc if cur == "inc" else exc).append(line)
    return "\n".join(inc), "\n".join(exc)


def read_study(study: dict, t: Target) -> dict:
    """What one study record says about the target.

    polarity  for          the record asks for the alteration
              against      it asks for its absence, or excludes it
              conflicting  both are found: read the record
              none         the gene is only named in passing (a drug class, a different alteration)
    """
    ps = study.get("protocolSection", {})
    ident, elig = ps.get("identificationModule", {}), ps.get("eligibilityModule", {})
    cond = ps.get("conditionsModule", {})
    inc, exc = split_criteria(elig.get("eligibilityCriteria"))
    title = " . ".join(x for x in (ident.get("briefTitle"), ident.get("officialTitle")) if x)
    texts = [("inclusion criteria", inc, False), ("title", title, False),
             ("conditions and keywords", " . ".join((cond.get("conditions") or []) + (cond.get("keywords") or [])), False),
             ("summary", ps.get("descriptionModule", {}).get("briefSummary"), False), ("exclusion criteria", exc, True)]
    fors: list[tuple[str, Mention]] = []
    against: list[tuple[str, Mention]] = []
    other: list[tuple[str, Mention]] = []
    for where, text, is_exclusion in texts:
        for m in read_text(text, t):
            if m.level == "other_alteration":
                other.append((where, m))
            elif m.rank < 3:
                continue                      # gene named without an alteration: says nothing either way
            elif is_exclusion and not m.negated:
                against.append((where, m))
            elif is_exclusion:
                fors.append(("exclusion criteria (as an exception)", m))   # "excluded: BRAF wild-type"
            elif m.negated:
                against.append((where, m))
            else:
                fors.append((where, m))
    key = lambda wm: (-wm[1].rank, _WHERE_ORDER.get(wm[0], 9))
    bf = min(fors, key=key) if fors else None
    ba = min(against, key=key) if against else None
    if bf and ba and ba[1].rank >= bf[1].rank:
        polarity = "conflicting"
    elif bf:
        polarity = "for"
    elif ba:
        polarity = "against"
    else:
        polarity = "none"
    status, design = ps.get("statusModule", {}), ps.get("designModule", {})
    locs = ps.get("contactsLocationsModule", {}).get("locations") or []
    out = {
        "nct": ident.get("nctId"), "title": ident.get("briefTitle"), "status": status.get("overallStatus"),
        "phases": design.get("phases") or [], "study_type": design.get("studyType"),
        "conditions": cond.get("conditions") or [],
        "interventions": [f'{i.get("type", "").capitalize()}: {i.get("name")}' for i in ps.get("armsInterventionsModule", {}).get("interventions") or []][:8],
        "sponsor": ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name"),
        "last_update": status.get("lastUpdatePostDateStruct", {}).get("date"), "status_verified": status.get("statusVerifiedDate"),
        "countries": sorted({l.get("country") for l in locs if l.get("country")}), "sites": len(locs),
        "link": f'https://clinicaltrials.gov/study/{ident.get("nctId")}',
        "polarity": polarity,
        "match": {"level": bf[1].level, "where": bf[0], "matched": bf[1].detail, "sentence": bf[1].sentence} if bf else None,
        "against": {"level": ba[1].level, "where": ba[0], "matched": ba[1].detail, "sentence": ba[1].sentence} if ba else None,
        "other_alteration": {"where": other[0][0], "matched": other[0][1].detail, "sentence": other[0][1].sentence} if other and not bf else None,
        "_locs": locs,
    }
    return out


def broader_terms(tumour_type: str) -> list[str]:
    raw = yaml.safe_load(resources.files("varanno.evidence").joinpath("tumour_terms.yaml").read_text())["broader"]
    low, out = tumour_type.lower(), []
    for e in raw:
        if re.search(e["match"], low):
            out += [x for x in e["add"] if x.lower() != low and x not in out]
    return out


_TOO_BROAD = re.compile(r"^(?:cancer|carcinoma|adenocarcinoma|sarcoma|disease.*|organ system cancer|cell type cancer|.* system cancer|"
                        r".*neoplasm|thoracic cancer|.*benign.*|syndrome)$", re.I)


def ontology_terms(diseases, tumour_type: str, depth: int = 3) -> list[str]:
    """Names of the nearest parents of a tumour type in the Disease Ontology
    (a somatic.disease.Diseases), nearest first, leaving out terms so broad
    that every trial would count as the same tumour type."""
    doid = diseases.resolve(tumour_type)
    if not doid:
        return []
    out, level, seen = [], [doid], {doid}
    for _ in range(depth):
        level = [p for d in level for p in diseases.parents.get(d, []) if p not in seen and not seen.add(p)]
        out += [diseases.name[p] for p in level if p in diseases.name and not _TOO_BROAD.match(diseases.name[p])]
    return list(dict.fromkeys(out))


_ANY_SOLID = re.compile(r"solid tum|solid malignan|solid cancer|\bneoplasms?\b(?! of)|advanced cancer|advanced malignan|^cancers?$|tum(?:o|ou)r[- ]agnostic", re.I)


def _count(fx: Fetcher, params: dict) -> tuple[int, dict]:
    data, rec = fx.get_json(API, dict(params, pageSize=1, countTotal="true", fields="NCTId"), source="clinicaltrials_gov")
    return int(data.get("totalCount") or 0), rec


def match(t: Target, tumour_type: str | None, fx: Fetcher, country: str | None = None, limit: int = 25,
          tumour_terms: list[str] | None = None) -> dict:
    """Open interventional trials for one variant.

    tumour_type    as reported. ClinicalTrials.gov's condition search decides
                   which trials are for that tumour type; it knows synonyms but
                   not parents, so broader names are searched as well
    tumour_terms   the broader names to use instead of the built-in table
    country        trials with a site there are listed first, with the sites
    """
    gene_q = _term(t)
    base = {"filter.overallStatus": OPEN, "filter.advanced": "AREA[StudyType]INTERVENTIONAL"}
    recs: list[dict] = []
    studies: dict[str, dict] = {}
    same: set[str] = set()
    truncated, cond_names, narrowed = False, [], None
    nct = lambda s: s["protocolSection"]["identificationModule"]["nctId"]
    if tumour_type:
        cond_names = [tumour_type] + (tumour_terms if tumour_terms is not None else broader_terms(tumour_type))
        got, r, _, tr = _pages(fx, dict(base, **{"query.term": gene_q, "query.cond": " OR ".join(cond_names), "fields": FIELDS}))
        recs += r
        truncated = truncated or tr
        for s in got:
            studies[nct(s)] = s
            same.add(nct(s))
    # every tumour type: all records naming the gene when that is a readable number,
    # otherwise only those whose criteria also name the variant, its residue or its exon
    total_any, r = _count(fx, dict(base, **{"query.term": gene_q}))
    recs.append(r)
    any_q = gene_q
    if total_any > WIDE_LIMIT:
        specific = list(dict.fromkeys([x for x in t.protein[:2]] + ([f"{t.ref}{t.pos}"] if t.ref and t.kind in ("sub", "nonsense") else [])
                                      + ([f"exon {t.exon}"] if t.exon else [])))
        if t.event:
            specific = {"status": ["high", "deficient", "MSI-H", "dMMR", "TMB-H", "stable", "proficient", "MSS", "pMMR"],
                        "fusion": ["fusion", "rearrangement", "translocation", "positive"] + list(t.partner[:1]),
                        "amplification": ["amplification", "amplified", "copy number", "positive", "overexpression"],
                        "deletion": ["deletion", "loss", "deleted", "alteration"]}[t.event]
        narrowed = specific
        any_q = f"({gene_q}) AND AREA[EligibilityCriteria](" + " OR ".join(f'"{x}"' for x in specific) + ")" if specific else None
    if any_q:
        got, r, _, tr = _pages(fx, dict(base, **{"query.term": any_q, "fields": FIELDS}))
        recs += r
        truncated = truncated or tr
        for s in got:
            studies.setdefault(nct(s), s)
    read = [read_study(s, t) for s in studies.values()]
    for r in read:
        if not tumour_type:
            r["tumour_scope"] = None
        elif r["nct"] in same:
            r["tumour_scope"] = "this tumour type"
        elif any(_ANY_SOLID.search(c) for c in r["conditions"]):
            r["tumour_scope"] = "tumours in general"
        else:
            r["tumour_scope"] = "other tumour type"
        locs = r.pop("_locs")
        if country:
            here = [l for l in locs if (l.get("country") or "").lower() == country.lower()]
            r["sites_in_country"] = [", ".join(x for x in (l.get("facility"), l.get("city")) if x) for l in here][:6]
        else:
            r["sites_in_country"] = None
    scope = {"this tumour type": 0, "tumours in general": 1, "other tumour type": 2, None: 0}

    def order(r):
        return (scope[r["tumour_scope"]], -LEVELS[r["match"]["level"]], 0 if r.get("sites_in_country") else 1,
                -max((_PHASE.get(p, 0) for p in r["phases"]), default=0))
    # most recently updated first inside each group (the second sort is stable)
    fors = sorted((r for r in read if r["polarity"] == "for"), key=lambda r: r["last_update"] or "", reverse=True)
    fors.sort(key=order)
    conflicting = sorted((r for r in read if r["polarity"] == "conflicting"), key=lambda r: (scope[r["tumour_scope"]], -LEVELS[r["match"]["level"]]))
    against = [r for r in read if r["polarity"] == "against"]
    passing = [r for r in read if r["polarity"] == "none"]
    by_scope = lambda rows: {k: sum(r["tumour_scope"] == k for r in rows) for k in ("this tumour type", "tumours in general", "other tumour type")} if tumour_type else None
    return {
        "target": t.label, "tumour_type": tumour_type, "country": country,
        "searched": {"gene_names": list(dict.fromkeys(t.names)), "condition_names": cond_names, "statuses": OPEN.split(","), "study_type": "INTERVENTIONAL",
                     "records_read": len(read), "records_naming_gene_any_tumour_type": total_any,
                     "other_tumour_types_narrowed_to": narrowed, "truncated": truncated, "requests": recs},
        "counts": {"asks_for_alteration": len(fors), "by_tumour_scope": by_scope(fors),
                   "by_level": {lvl: sum(r["match"]["level"] == lvl for r in fors) for lvl in (("high_status", "fusion_pair", "gene_fusion", "amplification", "deletion", "positive_status", "gene_alteration") if t.event else
                                                                                                     ("variant", "residue", "exon_class", "gene_mutation"))
                                if not t.event or lvl in {r["match"]["level"] for r in fors}},
                   "conflicting": len(conflicting), "excludes_alteration": len(against), "gene_named_only_or_other_alteration": len(passing)},
        "trials": fors[:limit], "trials_not_shown": max(0, len(fors) - limit),
        "conflicting": conflicting[:10],
        "excluding": [{"nct": r["nct"], "title": r["title"], "link": r["link"], "against": r["against"], "tumour_scope": r["tumour_scope"]}
                      for r in against if r["tumour_scope"] in ("this tumour type", None)][:10],
        "excluding_not_shown": max(0, sum(r["tumour_scope"] in ("this tumour type", None) for r in against) - 10),
    }
