"""FDA-labelled indications that name a biomarker, from openFDA.

Curated knowledge bases lag new approvals by weeks to months. The drug label
is the approval itself: openFDA republishes every current label, so the
"Indications and Usage" section can be searched for a gene the day the label
changes. Two uses:

for_variant()  labels whose indications name the gene of a reported variant,
               each read sentence by sentence as in trial matching, with the
               label version and the dates of the approval from Drugs@FDA
watch()        approvals and new indications in a date range whose label names
               any gene of interest: the list to check the knowledge base against

Scope: United States labels only. Other regulators (EMA, CDSCO) are not
covered, and an FDA indication is not an approval elsewhere.
"""
from __future__ import annotations

import re
from datetime import date

from .fetch import FetchError, Fetcher, api_key
from .mentions import LEVELS, Target, clean, read_sentence, target

LABEL = "https://api.fda.gov/drug/label.json"
DRUGSFDA = "https://api.fda.gov/drug/drugsfda.json"
_SECTION_REF = re.compile(r"\(\s*\d+(?:\.\d+)?(?:\s*,\s*\d+(?:\.\d+)?)*\s*\)")
_NOT_INDICATED = re.compile(r"not indicated|not recommended|limitations? of use", re.I)
_WILD = re.compile(r"wild[- ]?type", re.I)
_PRESENCE = re.compile(r"\bin the presence of\b", re.I)
_EFFICACY = re.compile(r"efficacy|indication", re.I)


def _key(params: dict) -> dict:
    k = api_key("OPENFDA_API_KEY")
    return dict(params, api_key=k) if k else params


def label_sentences(text: str | None) -> list[str]:
    """Sentences of an Indications and Usage section. Labels arrive flattened,
    with "( 1.1 , 2.1 )" after each indication: those mark the boundaries."""
    t = clean(text)
    t = re.sub(r"^\s*1\s+INDICATIONS\s*(?:AND|&)\s*USAGE\s*", "", t, flags=re.I)
    out = []
    for chunk in _SECTION_REF.split(t):
        for s in re.split(r"(?<=[a-z\)\]])\.\s+(?=[A-Z0-9])|\s(?=\d\.\d{1,2}\s[A-Z])|\s\u2022\s", chunk):
            s = s.strip(" .;:,")
            if len(s) > 12:
                out.append(s)
    return out


def read_label(text: str | None, t: Target, sentences: list[str] | None = None) -> dict:
    """Best sentence for and against the target in an indications section."""
    fors, against = [], []
    for s in (sentences if sentences is not None else label_sentences(text)):
        m = read_sentence(s, t)
        wild = bool(m and m.negated and _WILD.search(s))           # "wild-type RAS" says enough without a word for mutation
        if not m or m.level == "other_alteration" or (m.rank < 3 and not wild):
            continue
        negated = m.negated != bool(_NOT_INDICATED.search(s))      # "not indicated for ... RAS-mutant" turns the statement round
        if negated and _PRESENCE.search(s):                        # "in the presence of ... or in the absence of ...": both are labelled
            negated = False
        (against if negated else fors).append(m)
    pick = lambda ms: max(ms, key=lambda m: m.rank) if ms else None
    return {"for": pick(fors), "against": pick(against), "all_for": fors}


def _newest_per_drug(results: list[dict]) -> list[dict]:
    """One label per active substance: the newest version from the brand (NDA/BLA) holder."""
    best: dict[str, dict] = {}
    for x in results:
        o = x.get("openfda") or {}
        apps = o.get("application_number") or []
        if not apps or not any(a.startswith(("NDA", "BLA")) for a in apps):
            continue                      # generics repeat the brand label; unlabelled repackager entries carry no application
        k = "|".join(sorted(s.upper() for s in o.get("substance_name") or o.get("generic_name") or [x.get("set_id")]))
        if k not in best or (x.get("effective_time") or "") > (best[k].get("effective_time") or ""):
            best[k] = x
    return list(best.values())


def _iso(d: str | None) -> str | None:
    return f"{d[:4]}-{d[4:6]}-{d[6:8]}" if d and len(d) >= 8 else None


def application_history(app: str, fx: Fetcher) -> tuple[dict | None, dict | None]:
    """First approval and latest efficacy supplement of one application."""
    try:
        data, rec = fx.get_json(DRUGSFDA, _key({"search": f'application_number:"{app}"', "limit": 1}), source="openfda")
    except FetchError:
        return None, None
    if not data or not data.get("results"):
        return None, rec
    subs = data["results"][0].get("submissions") or []
    ok = [s for s in subs if s.get("submission_status") == "AP" and s.get("submission_status_date")]
    orig = sorted(s["submission_status_date"] for s in ok if s.get("submission_type") == "ORIG")
    eff = sorted(s["submission_status_date"] for s in ok if s.get("submission_type") == "SUPPL"
                 and _EFFICACY.search(s.get("submission_class_code_description") or s.get("submission_class_code") or ""))
    return {"application": app, "first_approved": _iso(orig[0]) if orig else None, "latest_efficacy_supplement": _iso(eff[-1]) if eff else None}, rec


def _item(x: dict, t: Target, read: dict, tumour_names: list[str]) -> dict:
    o = x.get("openfda") or {}
    m, a = read["for"], read["against"]
    low = lambda s: (s or "").lower()
    named = [n for n in tumour_names if any(low(n) in low(mm.sentence) for mm in read["all_for"])]
    # prefer the sentence that names this tumour type, when one does
    if named and m:
        same = [mm for mm in read["all_for"] if any(low(n) in low(mm.sentence) for n in tumour_names)]
        top = max(same, key=lambda mm: mm.rank)
        if top.rank >= m.rank:
            m = top
    return {
        "drug": "; ".join(o.get("generic_name") or []) or None, "brand": "; ".join(o.get("brand_name") or []) or None,
        "applications": o.get("application_number") or [], "manufacturer": "; ".join(o.get("manufacturer_name") or []) or None,
        "label_set_id": x.get("set_id"), "label_version": x.get("version"), "label_date": _iso(x.get("effective_time")),
        "link": f'https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid={x.get("set_id")}',
        "polarity": "for" if m and not (a and a.rank > m.rank) else "against",
        "match": {"level": m.level, "matched": m.detail, "sentence": m.sentence} if m else None,
        "restriction": {"level": a.level, "matched": a.detail, "sentence": a.sentence} if a else None,
        "names_tumour_type": bool(named) if tumour_names else None,
    }


def for_variant(t: Target, fx: Fetcher, tumour_type: str | None = None, tumour_terms: list[str] | None = None,
                known_therapies: list[str] | None = None) -> dict:
    """Labels whose indications name the gene.

    known_therapies  drug names already in the curated evidence for this
                     variant; a labelled drug not among them is flagged, since
                     that is how a new approval shows up
    """
    from .trials import broader_terms
    tumour_names = ([tumour_type] + (tumour_terms if tumour_terms is not None else broader_terms(tumour_type))) if tumour_type else []
    recs, found = [], {}
    for name in dict.fromkeys(t.names):
        data, rec = fx.get_json(LABEL, _key({"search": f'indications_and_usage:"{name}"', "limit": 200}), source="openfda")
        recs.append(rec)
        for x in (data or {}).get("results", []):
            found[x.get("id") or x.get("set_id")] = x
    items = []
    for x in _newest_per_drug(list(found.values())):
        read = read_label(" ".join(x.get("indications_and_usage") or []), t)
        if not read["for"] and not read["against"]:
            continue
        it = _item(x, t, read, tumour_names)
        hist = None
        for app in it["applications"][:1]:
            hist, rec = application_history(app, fx)
            if rec:
                recs.append(rec)
        it["approval"] = hist
        if known_therapies is not None:
            known = {k.lower() for k in known_therapies}
            parts = [p.strip().lower() for p in re.split(r";| and |,", it["drug"] or "") if p.strip()]
            it["in_curated_evidence"] = any(p in known or any(p in k or k in p for k in known) for p in parts)
        items.append(it)
    order = lambda i: (0 if i["names_tumour_type"] else 1, -LEVELS[i["match"]["level"]] if i["match"] else 0, i["drug"] or "")
    fors = sorted((i for i in items if i["polarity"] == "for"), key=order)
    against = sorted((i for i in items if i["polarity"] == "against"), key=lambda i: i["drug"] or "")
    return {"target": t.label, "tumour_type": tumour_type, "regulator": "FDA (United States)",
            "searched": {"gene_names": list(dict.fromkeys(t.names)), "section": "indications_and_usage", "labels_found": len(found), "requests": recs},
            "indications": fors, "restrictions": against}


def watch(since: str, until: str | None, genes: dict[str, list[str]], fx: Fetcher, known: dict[str, set[str]] | None = None) -> dict:
    """Approvals and new indications between two dates (YYYY-MM-DD) whose
    label names one of `genes` (symbol -> aliases).

    known   gene -> therapy names already in the knowledge base; a drug not in
            that set for a gene it is labelled for is marked new_to_knowledge_base
    """
    until = until or date.today().isoformat()
    rng = f"[{since.replace('-', '')} TO {until.replace('-', '')}]"
    apps, recs, skip, total = [], [], 0, None
    while True:
        data, rec = fx.get_json(DRUGSFDA, _key({"search": f"submissions.submission_status_date:{rng}", "limit": 1000, "skip": skip or None}), source="openfda")
        recs.append(rec)
        if not data:
            break
        total = data["meta"]["results"]["total"]
        apps += data["results"]
        skip += 1000
        if skip >= total or skip > 25000:
            break
    lo, hi = since.replace("-", ""), until.replace("-", "")
    events = []
    for a in apps:
        num = a.get("application_number") or ""
        if not num.startswith(("NDA", "BLA")):
            continue
        for s in a.get("submissions") or []:
            d = s.get("submission_status_date") or ""
            if s.get("submission_status") != "AP" or not (lo <= d <= hi):
                continue
            desc = s.get("submission_class_code_description") or s.get("submission_class_code") or ""
            kind = "new approval" if s.get("submission_type") == "ORIG" else "new or changed indication" if _EFFICACY.search(desc) else None
            if kind:
                events.append({"application": num, "date": _iso(d), "kind": kind, "submission": f'{s.get("submission_type")}-{s.get("submission_number")}',
                               "class": desc or None, "sponsor": a.get("sponsor_name"),
                               "brand": sorted({p.get("brand_name") for p in a.get("products") or [] if p.get("brand_name")})})
    targets = {g: target(g, aliases={g: al}) for g, al in genes.items()}
    any_gene = re.compile(r"(?<![A-Za-z0-9])(?:" + "|".join(sorted({re.escape(n) for t in targets.values() for n in t.names}, key=len, reverse=True)) + r")(?![a-z])")
    out, seen_app = [], {}
    for e in sorted(events, key=lambda e: e["date"], reverse=True):
        num = e["application"]
        if num not in seen_app:
            try:
                data, rec = fx.get_json(LABEL, _key({"search": f'openfda.application_number:"{num}"', "limit": 5}), source="openfda")
            except FetchError as err:
                data, rec = None, {"source": "openfda", "url": err.url, "error": err.reason}
            recs.append(rec)
            res = sorted((data or {}).get("results", []), key=lambda x: x.get("effective_time") or "", reverse=True)
            seen_app[num] = res[0] if res else None
        x = seen_app[num]
        if not x:
            e["label"] = None
            e["biomarkers"] = []
            continue
        text = " ".join(x.get("indications_and_usage") or [])
        o = x.get("openfda") or {}
        e.update(drug="; ".join(o.get("generic_name") or []) or None, label_set_id=x.get("set_id"), label_date=_iso(x.get("effective_time")),
                 link=f'https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid={x.get("set_id")}')
        hits = []
        if any_gene.search(clean(text)):
            for g, t in targets.items():
                r = read_label(text, t)
                m = r["for"] or r["against"]
                if m:
                    drugs = [p.strip().lower() for p in re.split(r";| and |,", e["drug"] or "") if p.strip()]
                    kn = {k.lower() for k in (known or {}).get(g, set())}
                    hits.append({"gene": g, "statement": "indication" if r["for"] else "restriction", "sentence": m.sentence,
                                 "new_to_knowledge_base": (not any(d in kn or any(d in k or k in d for k in kn) for d in drugs)) if known is not None else None})
        e["biomarkers"] = hits
        if hits:
            out.append(e)
    return {"since": since, "until": until, "regulator": "FDA (United States)",
            "searched": {"applications_with_activity": total, "approvals_and_efficacy_supplements": len(events), "genes_checked": len(genes), "requests": recs},
            "events": out,
            "without_label": [e for e in events if e.get("label", "x") is None]}
