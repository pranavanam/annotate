"""Medicines authorised in the European Union whose indication names a biomarker.

The European Medicines Agency publishes one table of every centrally
authorised medicine with its therapeutic indication, and one of opinions on
changes after authorisation. Both are read whole; nothing about the variant is
sent. EMA allows reuse, commercial use included, when it is named as the
source. Medicines authorised by a single member state are not in these tables.
"""
from __future__ import annotations

import re
from dataclasses import replace
from datetime import date

from .approvals import _NOT_INDICATED, read_label
from .fetch import Fetcher
from .mentions import LEVELS, Target, clean, target

MEDICINES = "https://www.ema.europa.eu/en/documents/report/medicines-output-medicines_json-report_en.json"
POST_AUTH = "https://www.ema.europa.eu/en/documents/report/medicines-output-post_authorisation_json-report_en.json"
REGULATOR = "EMA (European Union)"


def _iso(d: str | None) -> str | None:
    m = re.fullmatch(r"(\d{2})/(\d{2})/(\d{4})", (d or "").strip())
    return f"{m[3]}-{m[2]}-{m[1]}" if m else None


def indication_sentences(text: str | None) -> list[str]:
    """The indication arrives as one flattened paragraph in which list items
    are separated by two spaces or a full stop and start in lower case."""
    t = (text or "").replace("&nbsp;", "  ").replace("\u00a0", "  ")
    out = []
    for chunk in re.split(r"\s{2,}|(?<=[a-z0-9\)\]])\.\s+(?!g\.|e\.)", t):
        s = clean(chunk).strip(" .;:,")
        if len(s) > 12:
            out.append(s)
    return out


# gene names the indications spell out without giving the symbol
_SPELLED = {"EGFR": re.compile(r"epidermal[- ]growth[- ]factor[- ]receptor(?![- ]2)(?: tyrosine kinase)?", re.I),
            "ALK": re.compile(r"anaplastic lymphoma kinase", re.I),
            "ERBB2": re.compile(r"human epidermal growth factor receptor 2", re.I)}


def _with_symbol(s: str, t: Target) -> str:
    rx = _SPELLED.get(t.gene)
    if rx and not any(n in s for n in t.names):
        return rx.sub(lambda m: f"{m[0]} ({t.gene})", s, count=1)
    return s


def medicines(fx: Fetcher) -> tuple[list[dict], dict]:
    data, rec = fx.get_json(MEDICINES, None, source="ema")
    return [x for x in (data or {}).get("data", []) if x.get("category") == "Human"], rec


def _read(x: dict, t: Target) -> dict:
    fors, against = [], []
    for s in indication_sentences(x.get("therapeutic_indication")):
        marked = _with_symbol(s, t)
        r = read_label(None, t, sentences=[marked])
        same = marked == s or len(s) > 400
        fors += r["all_for"] if same else [replace(m, sentence=s) for m in r["all_for"]]          # quote the indication as published
        against += [r["against"]] if r["against"] and same else [replace(r["against"], sentence=s)] if r["against"] else []
    pick = lambda ms: max(ms, key=lambda m: m.rank) if ms else None
    return {"for": pick(fors), "against": pick(against), "all_for": fors}


def _original_first(rows: list[dict]) -> list[dict]:
    """One row per active substance: the originator rather than its generics and biosimilars."""
    best = {}
    for x in rows:
        k = (x.get("international_non_proprietary_name_common_name") or x.get("name_of_medicine") or "").lower()
        rank = (x.get("generic") == "Yes" or x.get("biosimilar") == "Yes", _iso(x.get("marketing_authorisation_date")) or "9999")
        if k not in best or rank < best[k][0]:
            best[k] = (rank, x)
    return [x for _, x in best.values()]


def _item(x: dict, read: dict, tumour_names: list[str]) -> dict:
    m, a = read["for"], read["against"]
    low = lambda s: (s or "").lower()
    words = [[w for w in re.findall(r"[a-z]+", low(n)) if len(w) > 3] for n in tumour_names]       # "ovarian cancer" in "epithelial ovarian ... cancer"
    same = [mm for mm in read["all_for"] if any(ws and all(w in low(mm.sentence) for w in ws) for ws in words)]
    if same and m:
        top = max(same, key=lambda mm: mm.rank)
        if top.rank >= m.rank:
            m = top
    return {
        "drug": x.get("international_non_proprietary_name_common_name") or None, "brand": x.get("name_of_medicine"),
        "applications": [x["ema_product_number"]] if x.get("ema_product_number") else [], "manufacturer": x.get("marketing_authorisation_developer_applicant_holder"),
        "label_date": _iso(x.get("last_updated_date")) or _iso(x.get("first_published_date")), "link": x.get("medicine_url"),
        "status": x.get("medicine_status"), "conditional": x.get("conditional_approval") == "Yes",
        "polarity": "for" if m and not (a and a.rank > m.rank) else "against",
        "match": {"level": m.level, "matched": m.detail, "sentence": m.sentence} if m else None,
        "restriction": {"level": a.level, "matched": a.detail, "sentence": a.sentence} if a else None,
        "names_tumour_type": bool(same) if tumour_names else None,
        "approval": {"first_approved": _iso(x.get("marketing_authorisation_date")), "latest_decision": _iso(x.get("european_commission_decision_date"))},
    }


def for_variant(t: Target, fx: Fetcher, tumour_type: str | None = None, tumour_terms: list[str] | None = None,
                known_therapies: list[str] | None = None) -> dict:
    """Authorised medicines whose indication names the gene: the same shape as approvals.for_variant."""
    from .trials import broader_terms
    tumour_names = ([tumour_type] + (tumour_terms if tumour_terms is not None else broader_terms(tumour_type))) if tumour_type else []
    rows, rec = medicines(fx)
    current = [x for x in rows if x.get("medicine_status") == "Authorised"]
    items = []
    for x in _original_first(current):
        read = _read(x, t)
        if not read["for"] and not read["against"]:
            continue
        it = _item(x, read, tumour_names)
        if known_therapies is not None:
            known = {k.lower() for k in known_therapies}
            parts = [p.strip().lower() for p in re.split(r";|/| and |,", it["drug"] or "") if p.strip()]
            it["in_curated_evidence"] = any(p in known or any(p in k or k in p for k in known) for p in parts)
        items.append(it)
    order = lambda i: (0 if i["names_tumour_type"] else 1, -LEVELS[i["match"]["level"]] if i["match"] else 0, i["drug"] or "")
    return {"target": t.label, "tumour_type": tumour_type, "regulator": REGULATOR,
            "searched": {"gene_names": list(dict.fromkeys(t.names)), "section": "therapeutic_indication", "labels_found": len(current), "requests": [rec]},
            "indications": sorted((i for i in items if i["polarity"] == "for"), key=order),
            "restrictions": sorted((i for i in items if i["polarity"] == "against"), key=lambda i: i["drug"] or "")}


def watch(since: str, until: str | None, genes: dict[str, list[str]], fx: Fetcher, known: dict[str, set[str]] | None = None) -> dict:
    """New EU authorisations, positive opinions on new medicines and opinions on
    changes after authorisation between two dates, for medicines whose
    indication names one of `genes`.

    A change after authorisation is matched on the medicine's published
    indication, which may not yet show the change: the link leads to the opinion.
    """
    until = until or date.today().isoformat()
    rows, rec = medicines(fx)
    post, rec2 = fx.get_json(POST_AUTH, None, source="ema")
    by_number = {x.get("ema_product_number"): x for x in rows}
    inside = lambda d: bool(d) and since <= d <= until
    found = []
    for x in rows:
        auth, opinion = _iso(x.get("marketing_authorisation_date")), _iso(x.get("opinion_adopted_date"))
        if x.get("generic") == "Yes" or x.get("biosimilar") == "Yes":
            continue
        if x.get("medicine_status") == "Authorised" and inside(auth):
            found.append((auth, "new authorisation", x, x.get("medicine_url")))
        elif x.get("medicine_status") == "Opinion" and inside(opinion):
            found.append((opinion, f'{(x.get("opinion_status") or "").lower() or "pending"} opinion, not yet authorised', x, x.get("medicine_url")))
    for p in (post or {}).get("data", []):
        d = _iso(p.get("post_authorisation_opinion_date"))
        if p.get("category") == "Human" and inside(d) and p.get("post_authorisation_opinion_status") == "Positive":
            x = by_number.get(p.get("ema_product_number"))
            if x:
                found.append((d, "positive opinion on a change to the indication", x, p.get("medicine_url")))
    targets = {g: target(g, aliases={g: al}) for g, al in genes.items()}
    events = []
    for d, kind, x, link in sorted(found, key=lambda f: f[0], reverse=True):
        text = x.get("therapeutic_indication") or ""
        marks = []
        for g, t in targets.items():
            if not any(n in text for n in t.names):
                continue
            read = _read(x, t)
            m = read["for"] or read["against"]
            if not m:
                continue
            drug = (x.get("international_non_proprietary_name_common_name") or "").lower()
            b = {"gene": g, "polarity": "for" if read["for"] else "against", "sentence": m.sentence}
            if known is not None:
                k = known.get(g, set())
                b["new_to_knowledge_base"] = bool(read["for"]) and not any(p.strip() in k or any(p.strip() in y or y in p.strip() for y in k)
                                                                         for p in re.split(r";|/| and |,", drug) if p.strip())
            marks.append(b)
        if marks:
            events.append({"date": d, "kind": kind, "drug": x.get("international_non_proprietary_name_common_name"), "brand": x.get("name_of_medicine"),
                           "application": x.get("ema_product_number"), "link": link, "biomarkers": marks})
    return {"regulator": REGULATOR, "since": since, "until": until,
            "searched": {"medicines_read": len(rows), "with_activity_in_period": len(found), "requests": [rec, rec2]}, "events": events}
