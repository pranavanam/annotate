"""The evidence sections of a report.

attach() adds the saved searches to the report data; variant_html() and
footer_html() draw them. Each block is headed by what it is and is not:
papers that name the variant (not a summary of them), trials whose record
asks for the alteration (not an eligibility decision), FDA label text (not
advice to prescribe).
"""
from __future__ import annotations

import html
import json
from datetime import datetime, timezone
from pathlib import Path

STALE_DAYS = 30
ATTRIBUTION = {
    "europepmc": "Citations and open-access text from Europe PMC (europepmc.org). Quoted sentences are from articles published under CC BY or CC0 and are credited to the cited paper.",
    "clinicaltrials_gov": "Trial records from ClinicalTrials.gov, U.S. National Library of Medicine. Records were matched and excerpted by varanno and are otherwise unchanged; "
                          "they are current as of the search date shown, not today.",
    "openfda": "Drug label text and approval dates from openFDA (open.fda.gov), U.S. Food and Drug Administration. Data provided by the U.S. Food and Drug Administration. "
               "Labels are those in force in the United States on the search date.",
    "ema": "Therapeutic indications and authorisation dates from the European Medicines Agency (ema.europa.eu), reproduced with EMA named as the source. "
           "Centrally authorised medicines only, as published on the search date.",
}
LEVEL_WORDS = {"variant": "names this variant", "residue": "names this residue, any change", "exon_class": "names this exon and kind of change",
               "gene_mutation": "names mutations of the gene in general",
               "high_status": "names this status", "fusion_pair": "names this fusion", "gene_fusion": "names a fusion or rearrangement of the gene, partner not named",
               "amplification": "names amplification of the gene", "deletion": "names deletion or loss of the gene",
               "positive_status": "names positive status or overexpression, which is a different test",
               "gene_alteration": "names alterations of the gene in general"}
NOT_SEARCHED = ("Literature, clinical trials and drug approvals were not searched for this report. "
                "Run `varanno evidence` on the result table and rebuild the report to add them.")


def _e(x) -> str:
    return html.escape("" if x is None else str(x))


def _link(url: str | None, text: str) -> str:
    return f'<a href="{_e(url)}">{_e(text)}</a>' if (url or "").startswith("https://") else _e(text)


def load(result_parquet) -> dict | None:
    p = Path(str(result_parquet) + ".evidence.json")
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def _strip(section: dict | None) -> dict | None:
    """A section without its request log (kept in the evidence file, too long for a report)."""
    if not section:
        return section
    out = dict(section)
    if isinstance(out.get("searched"), dict):
        s = dict(out["searched"])
        s["requests"] = len(s.get("requests") or [])
        out["searched"] = s
    return out


def attach(rep: dict, result_parquet, papers: int = 6, trials: int = 8, labels: int = 10) -> dict:
    """Add the saved evidence to a report built by report.build()."""
    ev = load(result_parquet)
    if ev is None:
        rep["evidence"] = None
        rep["limits"].append(NOT_SEARCHED)
        return rep
    age = None
    try:
        age = (datetime.now(timezone.utc) - datetime.fromisoformat(ev["oldest_answer_used"] or ev["generated_at"])).days
    except (TypeError, ValueError):
        pass
    found = 0
    for s in rep["sections"]:
        for v in s["variants"]:
            e = ev["variants"].get(v["genomic"]) or (ev["variants"].get((v.get("name") or "").replace(" deep deletion", " deletion")) if v.get("event") else None)
            if not e:
                continue
            found += 1
            pub = {"finding": e.get("finding"), "names_searched": e.get("names_searched"), "gene_names_searched": e.get("gene_names_searched")}
            for k in ("literature", "trials", "approvals", "approvals_eu"):
                if k in e:
                    pub[k] = _strip(e[k])
            lit, tr, ap = pub.get("literature"), pub.get("trials"), pub.get("approvals")
            if lit and "papers" in lit:
                lit["papers_not_shown"] = lit.get("papers_not_shown", 0) + max(0, len(lit["papers"]) - papers)
                lit["papers"] = lit["papers"][:papers]
                lit["found_by_index_only"] = lit.get("found_by_index_only", [])[:3]
                if (lit.get("curated") or {}).get("papers"):
                    lit["curated"] = dict(lit["curated"], papers=lit["curated"]["papers"][:papers], papers_not_shown=max(0, len(lit["curated"]["papers"]) - papers))
            if tr and "trials" in tr:
                tr["trials_not_shown"] = tr.get("trials_not_shown", 0) + max(0, len(tr["trials"]) - trials)
                tr["trials"] = tr["trials"][:trials]
                tr["conflicting"] = tr.get("conflicting", [])[:3]
                tr["excluding"] = tr.get("excluding", [])[:3]
            for ap in (ap, pub.get("approvals_eu")):
                if ap and "indications" in ap:
                    ap["indications_not_shown"] = max(0, len(ap["indications"]) - labels)
                    ap["indications"] = ap["indications"][:labels]
            v["published_evidence"] = pub
    marks = []
    for name in ev.get("biomarkers") or []:
        e = ev["variants"][name]
        pub = {"finding": "status", "names_searched": e.get("names_searched")}
        for k in ("literature", "trials", "approvals", "approvals_eu"):
            if k in e:
                pub[k] = _strip(e[k])
        if "papers" in (pub.get("literature") or {}):
            pub["literature"]["papers"] = pub["literature"]["papers"][:papers]
            pub["literature"]["found_by_index_only"] = []
        if "trials" in (pub.get("trials") or {}):
            tr = pub["trials"]
            tr["trials_not_shown"] = tr.get("trials_not_shown", 0) + max(0, len(tr["trials"]) - trials)
            tr["trials"], tr["conflicting"], tr["excluding"] = tr["trials"][:trials], tr.get("conflicting", [])[:3], tr.get("excluding", [])[:3]
        for k in ("approvals", "approvals_eu"):
            if "indications" in (pub.get(k) or {}):
                pub[k]["indications_not_shown"] = max(0, len(pub[k]["indications"]) - labels)
                pub[k]["indications"] = pub[k]["indications"][:labels]
        marks.append({"name": name, "basis": e.get("basis"), "published_evidence": pub})
    rep["biomarkers"] = marks
    rep["evidence"] = {
        "searched_at": ev.get("generated_at"), "oldest_answer_used": ev.get("oldest_answer_used"), "age_days": age,
        "stale": age is not None and age > STALE_DAYS, "tumour_type": ev.get("tumour_type"), "tumour_names_searched": ev.get("tumour_names_searched"),
        "country": ev.get("country"), "kinds": ev.get("kinds"), "skipped_by_licence": ev.get("skipped_by_licence"),
        "sources": [dict(s, attribution=ATTRIBUTION.get(s["source"])) for s in ev.get("sources", [])],
        "errors": ev.get("errors", []), "variants_with_evidence": found, "variants_left_out": ev.get("variants_left_out", 0),
        "sent_to_services": ev.get("sent_to_services"),
    }
    rep["limits"].append(
        "Papers, trials and drug labels are found by matching the names of the gene and variant in text. The lists are a starting point for "
        "the reviewer: a paper that names a variant may report it as harmless, a trial that asks for an alteration has other criteria, and a "
        "label or authorisation in one region is not an approval elsewhere. No statement in those sections is a conclusion of this report.")
    if rep["evidence"]["stale"]:
        rep["limits"].append(f"The literature, trial and label searches are {age} days old. Trials open and close weekly: search again before use.")
    return rep


# --- HTML ------------------------------------------------------------------
CSS = """
.pe{margin-top:8px;border-top:1px dashed #d5d9de;padding-top:6px} .pe h4{font-size:13px;margin:8px 0 2px}
.pe .how{color:#5b6470;font-size:12px;margin:0 0 4px} .pe table{width:100%} .pe q{color:#3a4250}
.pe .warn{color:#8c1d18} .pe .new{background:#e6f4ea;color:#14532d;border-radius:8px;padding:0 6px;font-size:11px;margin-left:4px}
"""


def _failed(x: dict, what: str) -> str:
    why = "the network policy of this environment refused the request" if x.get("blocked") else x.get("error")
    return f'<h4>{_e(what)}</h4><div class="how warn">Not searched: {_e(why)}. This is not a negative result.</div>'


def _papers(lit: dict, what: str = "variant") -> str:
    if "error" in lit:
        return _failed(lit, f"Published papers naming this {what}")
    c = lit.get("counts") or {}
    n_named = (c.get("named_in_title_or_abstract") or 0) + (c.get("named_in_full_text_read_here") or 0)
    out = [f"<h4>Published papers naming this {what}</h4>"]
    if lit.get("note"):
        return out[0] + f'<div class="how">{_e(lit["note"])}</div>'
    how = (f'Europe PMC lists {c.get("index_hits_title_or_abstract", 0)} papers with {"the gene and variant" if what == "variant" else "this finding"} in the title or abstract; '
           f'{c.get("read_here", 0)} were read here and the name was confirmed in {c.get("named_in_title_or_abstract", 0)}.')
    if c.get("index_hits_full_text_only") is not None:
        how += (f' A further {c["index_hits_full_text_only"]} name it only in the full text; the name was confirmed in '
                f'{c.get("named_in_full_text_read_here", 0)} of those whose text may be reused.')
    if c.get("retracted_left_out"):
        how += f' {c["retracted_left_out"]} retracted papers were left out.'
    out.append(f'<div class="how">{_e(how)} The list shows where the name was found, not what the paper concludes.</div>')
    if not lit.get("papers"):
        out.append(f'<div class="none">No paper naming this {what} was found.</div>')
    else:
        out.append('<table class="ev"><tr><th>Paper</th><th>Kind</th><th>Variant named in</th><th>Cited by</th></tr>')
        for p in lit["papers"]:
            ref = f'{_e(p.get("authors"))} {_link(p.get("link"), p.get("title") or "")}. <i>{_e(p.get("journal"))}</i> {_e(p.get("year"))}.'
            ids = " ".join(x for x in (f'PMID {p["pmid"]}' if p.get("pmid") else "", p.get("pmcid") or "", f'doi:{p["doi"]}' if p.get("doi") and not p.get("pmid") else "") if x)
            quote = f'<br><q>{_e(p["quote"])}</q>' if p.get("quote") else ""
            tum = " · names the tumour type" if p.get("names_tumour_type") else ""
            if p.get("curated"):
                tum += " · cited by curated evidence " + ", ".join(sorted({x["record"] for x in p["curated"]}))
            out.append(f'<tr><td>{ref} <span class="sub">{_e(ids)}</span>{quote}</td><td>{_e(", ".join(p.get("types") or []) or "article")}</td>'
                       f'<td>{_e(p.get("found_in"))}{_e(tum)}</td><td>{_e(p.get("cited_by"))}</td></tr>')
        out.append("</table>")
        if lit.get("papers_not_shown"):
            out.append(f'<div class="sub">and {lit["papers_not_shown"]} more confirmed papers in the evidence file</div>')
    idx = lit.get("found_by_index_only") or []
    if idx:
        more = len(idx) + (lit.get("found_by_index_only_not_shown") or 0)
        out.append(f'<div class="sub">{more} more papers were returned by the index but the name could not be confirmed here (text not open for reuse, '
                   f'or named only in a table or supplement), for example: '
                   + "; ".join(f'{_link(p.get("link"), (p.get("authors") or "").split(",")[0] + " " + str(p.get("year") or ""))}' for p in idx) + ".</div>")
    cu = lit.get("curated") or {}
    if cu.get("cited"):
        out.append(f'<div class="sub">The curated evidence for this {what} cites {cu["cited"]} papers; {cu.get("found_by_search", 0)} of them are among the papers the search read above.'
                   + (" The others follow. Most name it only in full text, a table or a figure that is not open to search; where the title or abstract does name it, "
                      "that is said:" if cu.get("papers") else "") + "</div>")
        if cu.get("papers"):
            out.append('<table class="ev"><tr><th>Paper cited by curated evidence</th><th>Record</th><th>Cited for</th></tr>')
            for p in cu["papers"]:
                ref = f'{_e(p.get("authors"))} {_link(p.get("link"), p.get("title") or "")}. <i>{_e(p.get("journal"))}</i> {_e(p.get("year"))}. <span class="sub">PMID {_e(p.get("pmid"))}'
                ref += (f' · named in the {_e(p["found_in"])}' if p.get("found_in") in ("title", "abstract") else "") + "</span>"
                recs = ", ".join(_link(x.get("link"), x.get("record") or "") for x in p["curated"])
                why = "; ".join(dict.fromkeys(" ".join(y for y in ((x.get("type") or "").lower(), (x.get("significance") or "").lower().replace("sensitivityresponse", "sensitivity or response"),
                                                                    ("to " + x["therapies"].replace("|", " + ")) if x.get("therapies") else "",
                                                                    ("in " + x["disease"]) if x.get("disease") else "") if y) for x in p["curated"]))
                out.append(f"<tr><td>{ref}</td><td>{recs}</td><td>{_e(why)}</td></tr>")
            out.append("</table>")
            if cu.get("papers_not_shown") or cu.get("not_looked_up"):
                out.append(f'<div class="sub">and {(cu.get("papers_not_shown") or 0) + (cu.get("not_looked_up") or 0)} more in the curated records</div>')
    rs = lit.get("residue") or {}
    if rs.get("papers"):
        out.append(f'<div class="sub">Europe PMC lists {_e(rs.get("index_hits"))} further papers that name the residue ({_e(", ".join(rs.get("names") or []))}) '
                   "in the title or abstract without naming this exact change, most cited first: "
                   + "; ".join(f'{_link(p.get("link"), (p.get("authors") or "").split(",")[0] + " " + str(p.get("year") or ""))}' for p in rs["papers"]) + ".</div>")
    return "".join(out)


def _trial_row(t: dict, country: str | None) -> str:
    m = t.get("match") or {}
    phase = "/".join(p.replace("PHASE", "").replace("EARLY_", "early ").replace("NA", "n/a") for p in t.get("phases") or []) or "n/a"
    where = f'{LEVEL_WORDS.get(m.get("level"), m.get("level"))}, in the {m.get("where")}'
    sites = ""
    if country:
        s = t.get("sites_in_country") or []
        sites = f'<br><span class="sub">Sites in {_e(country)}: {_e("; ".join(s)) if s else "none listed"}</span>'
    return (f'<tr><td>{_link(t.get("link"), t.get("nct") or "")}<br><span class="sub">phase {_e(phase)} · {_e((t.get("status") or "").replace("_", " ").lower())}'
            f' · updated {_e(t.get("last_update"))}</span></td>'
            f'<td>{_e(t.get("title"))}<br><span class="sub">{_e("; ".join((t.get("interventions") or [])[:4]))}</span>{sites}</td>'
            f'<td>{_e(t.get("tumour_scope") or "")}<br><span class="sub">{_e("; ".join((t.get("conditions") or [])[:3]))}</span></td>'
            f'<td>{_e(where)}:<br><q>{_e(m.get("sentence"))}</q></td></tr>')


def _trials(tr: dict) -> str:
    if "error" in tr:
        return _failed(tr, "Open clinical trials")
    c, s = tr.get("counts") or {}, tr.get("searched") or {}
    out = ["<h4>Open clinical trials whose record asks for this alteration</h4>"]
    how = (f'{s.get("records_read", 0)} open interventional trials naming {", ".join(s.get("gene_names") or [])} were read'
           + (f' (tumour type searched as: {", ".join(s.get("condition_names") or [])})' if s.get("condition_names") else "") + ". "
           f'{c.get("asks_for_alteration", 0)} ask for the alteration, {c.get("excludes_alteration", 0)} exclude it or ask for its absence, '
           f'{c.get("conflicting", 0)} say both, and {c.get("gene_named_only_or_other_alteration", 0)} name the gene for another reason.')
    if s.get("other_tumour_types_narrowed_to"):
        how += (f' The gene is named in {s.get("records_naming_gene_any_tumour_type")} open trials; outside this tumour type only those naming '
                f'{", ".join(s["other_tumour_types_narrowed_to"])} were read.')
    if s.get("truncated"):
        how += " The search returned more records than were read: the list may be incomplete."
    out.append(f'<div class="how">{_e(how)} Matching is by text. Eligibility has to be confirmed in the trial record.</div>')
    if not tr.get("trials"):
        out.append('<div class="none">No open trial asking for this alteration was found.</div>')
    else:
        out.append('<table class="ev"><tr><th>Trial</th><th>Title and treatment</th><th>Tumour type</th><th>What the record says</th></tr>')
        out += [_trial_row(t, tr.get("country")) for t in tr["trials"]]
        out.append("</table>")
        if tr.get("trials_not_shown"):
            out.append(f'<div class="sub">and {tr["trials_not_shown"]} more in the evidence file</div>')
    for t in tr.get("conflicting") or []:
        a = t.get("against") or {}
        out.append(f'<div class="sub warn">{_link(t.get("link"), t.get("nct") or "")} asks for the alteration and also excludes it '
                   f'({_e(a.get("where"))}: <q>{_e(a.get("sentence"))}</q>). Read the record.</div>')
    ex = tr.get("excluding") or []
    if ex:
        out.append('<div class="sub">Trials for this tumour type that exclude the alteration or ask for its absence: '
                   + ", ".join(_link(t.get("link"), t.get("nct") or "") for t in ex)
                   + (f' and {tr["excluding_not_shown"]} more' if tr.get("excluding_not_shown") else "") + ".</div>")
    return "".join(out)


def _labels(ap: dict, eu: bool = False) -> str:
    title = ("EMA-authorised indications naming this biomarker (European Union)" if eu
             else "FDA-labelled indications naming this biomarker (United States)")
    if "error" in ap:
        return _failed(ap, title.split(" (")[0])
    s = ap.get("searched") or {}
    names = _e(", ".join(s.get("gene_names") or []))
    how = (f"The therapeutic indication of every medicine with a current central EU authorisation ({s.get('labels_found', 0)}) was read for {names}. "
           "Sentences are quoted from the European Medicines Agency. Generics and biosimilars are listed under the original medicine. "
           "Medicines authorised by one member state only are not covered." if eu else
           f"The Indications and Usage section of every current US drug label was searched for {names} ({s.get('labels_found', 0)} labels). "
           "Sentences are quoted from the label. Not an approval outside the United States.")
    out = [f"<h4>{title}</h4>", f'<div class="how">{how} A drug marked new is not among the curated therapy evidence above, which is how a recent approval shows up.</div>']
    if not ap.get("indications") and not ap.get("restrictions"):
        out.append(f'<div class="none">No current {"EU indication" if eu else "US label"} names this biomarker{"" if eu else " in its indications"}.</div>')
        return "".join(out)
    if ap.get("indications"):
        out.append('<table class="ev"><tr><th>Drug</th><th>' + ("Medicine and authorisation" if eu else "Label and approval") + "</th><th>What the "
                   + ("indication" if eu else "label") + " says</th></tr>")
        for i in ap["indications"]:
            m, a = i.get("match") or {}, i.get("approval") or {}
            new = '<span class="new">new</span>' if i.get("in_curated_evidence") is False else ""
            dates = f'{"page updated" if eu else "label of"} {i.get("label_date")}'
            if a.get("first_approved"):
                dates += f'; {"authorised" if eu else "first approved"} {a["first_approved"]}'
            if i.get("conditional"):
                dates += "; conditional authorisation"
            if a.get("latest_efficacy_supplement"):
                dates += f'; indications last changed {a["latest_efficacy_supplement"]}'
            tum = "names this tumour type" if i.get("names_tumour_type") else "other tumour type, or none named" if i.get("names_tumour_type") is False else ""
            out.append(f'<tr><td>{_e((i.get("drug") or "").title())}{new}<br><span class="sub">{_e(i.get("brand"))}</span></td>'
                       f'<td>{_link(i.get("link"), ", ".join(i.get("applications") or []) or "label")}<br><span class="sub">{_e(dates)}</span></td>'
                       f'<td>{_e(LEVEL_WORDS.get(m.get("level"), m.get("level")))}{_e("; " + tum if tum else "")}:<br><q>{_e(m.get("sentence"))}</q></td></tr>')
        out.append("</table>")
        if ap.get("indications_not_shown"):
            out.append(f'<div class="sub">and {ap["indications_not_shown"]} more in the evidence file</div>')
    for i in ap.get("restrictions") or []:
        r = i.get("restriction") or {}
        out.append(f'<div class="sub warn">{_e((i.get("drug") or "").title())} ({_link(i.get("link"), ("page updated " if eu else "label of ") + str(i.get("label_date")))}) '
                   f'is {"authorised" if eu else "labelled"} for tumours without this alteration, or not for tumours with it: <q>{_e(r.get("sentence"))}</q></div>')
    return "".join(out)


def variant_html(v: dict) -> str:
    pub = v.get("published_evidence")
    if not pub:
        return ""
    parts = []
    if pub.get("approvals"):
        parts.append(_labels(pub["approvals"]))
    if pub.get("approvals_eu"):
        parts.append(_labels(pub["approvals_eu"], eu=True))
    if pub.get("trials"):
        parts.append(_trials(pub["trials"]))
    if pub.get("literature"):
        parts.append(_papers(pub["literature"], "finding" if pub.get("finding") else "variant"))
    return '<div class="pe">' + "".join(parts) + "</div>" if parts else ""


def footer_html(rep: dict) -> str:
    ev = rep.get("evidence")
    if not ev:
        return ""
    out = []
    if rep.get("biomarkers"):
        out.append('<h2>Tumour-wide biomarkers</h2><div class="note">Trials, labels and papers that name the biomarker in its high state. '
                   "Records that ask for the opposite state (stable, proficient, low) are counted as excluding it.</div>")
        for b in rep["biomarkers"]:
            out.append(f'<div class="v"><h3>{_e(b["name"])}</h3><div class="sub">{_e(b.get("basis"))}</div>{variant_html(b)}</div>')
    out += ["<h2>Literature, trial and drug label searches</h2>",
           f'<div class="note">Searched {_e(ev.get("searched_at"))}' + (f'; the oldest answer used is from {_e(ev.get("oldest_answer_used"))}' if ev.get("oldest_answer_used") else "")
           + f'. Sent to the services: {_e(ev.get("sent_to_services"))}.</div>']
    if ev.get("stale"):
        out.append(f'<div class="status">These searches are {ev["age_days"]} days old. Search again before use.</div>')
    if ev.get("errors"):
        out.append('<div class="status">Some searches failed and are marked "Not searched" above: '
                   + _e("; ".join(sorted({f'{x["source"]} ({x["reason"]})' for x in ev["errors"]}))) + ".</div>")
    if ev.get("skipped_by_licence"):
        out.append(f'<div class="note">Not searched under this licence profile: {_e(", ".join(ev["skipped_by_licence"]))}.</div>')
    if ev.get("variants_left_out"):
        out.append(f'<div class="status">{ev["variants_left_out"]} listed variants were not searched (limit per run).</div>')
    out.append('<table class="src"><tr><th>Source</th><th>Licence</th><th>Requests</th><th>Credit</th></tr>')
    out += [f'<tr><td>{_e(s["source"])}</td><td>{_e(s["licence"])}</td><td>{_e(s["requests"])}</td><td>{_e(s.get("attribution"))}</td></tr>' for s in ev.get("sources", [])]
    out.append("</table>")
    return "".join(out)
