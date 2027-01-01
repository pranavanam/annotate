"""Papers that name a variant, from Europe PMC.

Europe PMC indexes every PubMed citation and the full text of millions of
articles, and its search and metadata may be used commercially. The engine
asks it two questions per variant:

1. Which papers name the gene and the variant in the title or abstract?
   Each hit is then checked against the title and abstract themselves, so a
   listed paper is one where the name was actually found, and the result says
   where.
2. For a variant few papers name up front: which papers name it anywhere in
   the full text? Full text we may reuse (CC BY or CC0) is fetched and the
   sentence naming the variant is quoted; other hits are listed as "found by
   the index" so the reviewer knows the text was not read here.

What is stored is the citation (identifiers, title, authors, journal, year),
where the name was found, and, only for CC BY or CC0 articles, the quoted
sentence. Abstracts of other articles are read for the check and not kept:
most are the publisher's copyright.

The engine does not say what a paper concludes. It finds and sorts; reading
is the reviewer's work.
"""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET

from .fetch import FetchError, Fetcher
from .mentions import AA3, Target, _gene_re, clean, exact_re, sentences

SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
QUOTABLE = ("cc by", "cc0")        # licences that allow quoting in a commercial report, with attribution
WEEK = 7 * 86400.0
_TYPES = {"Practice Guideline": "guideline", "Guideline": "guideline", "Meta-Analysis": "meta-analysis", "Systematic Review": "systematic review",
          "Randomized Controlled Trial": "randomised trial", "Clinical Trial, Phase III": "phase 3 trial", "Clinical Trial, Phase II": "phase 2 trial",
          "Clinical Trial, Phase I": "phase 1 trial", "Clinical Trial": "clinical trial", "Review": "review", "Case Reports": "case report",
          "Preprint": "preprint", "Retracted Publication": "retracted", "Retraction of Publication": "retraction notice",
          "Published Erratum": "erratum"}
_TYPE_WEIGHT = {"guideline": 6, "meta-analysis": 5, "systematic review": 5, "randomised trial": 5, "phase 3 trial": 5, "phase 2 trial": 4,
                "clinical trial": 4, "phase 1 trial": 3, "review": 2, "case report": 1}
_WHERE_WEIGHT = {"title": 4, "abstract": 3, "full text": 2, "index": 0}


def _q(field: str, terms: list[str]) -> str:
    return "(" + " OR ".join(f'{field}:"{t}"' if field else f'"{t}"' for t in terms) + ")"


def _joined(t: Target) -> list[str]:
    """Gene and variant run together, as text comes out when the variant was
    set as a superscript ("BRAFV600E")."""
    genes = [g for g in dict.fromkeys(t.names) if g.isupper() and "-" not in g][:2]      # kept short: the query travels in a URL
    return [g + v for g in genes for v in t.protein if re.match(r"[A-Z*]\d", v)]


def residue_names(t: Target) -> list[str]:
    """The residue without its change ("G12", "Gly12", "codon 12"), for a single-residue change."""
    if t.kind not in ("sub", "nonsense") or not t.ref or not t.pos:
        return []
    return [f"{t.ref}{t.pos}", f"{AA3[t.ref]}{t.pos}", f"codon {t.pos}"]


def queries(t: Target) -> dict[str, str]:
    if t.event:      # the phrases carry the gene ("MET amplification", "EML4-ALK")
        named, anywhere = _q("TITLE_ABS", t.search_terms), _q("", t.search_terms)
        return {"title_abstract": named, "full_text": f"{anywhere} NOT {named}"}
    genes, names, joined = list(dict.fromkeys(t.names)), t.search_terms, _joined(t)
    named = f"({_q('TITLE_ABS', genes)} AND {_q('TITLE_ABS', names)})" + (f" OR {_q('TITLE_ABS', joined)}" if joined else "")
    anywhere = f"({_q('', genes)} AND {_q('', names)})" + (f" OR {_q('', joined)}" if joined else "")
    out = {"title_abstract": named, "full_text": f"({anywhere}) NOT ({named})"}
    if res := residue_names(t):
        out["residue"] = f"{_q('TITLE_ABS', genes)} AND {_q('TITLE_ABS', res)} NOT ({named})"
    return out


def names_residue(record: dict, t: Target) -> bool:
    """Title or abstract names the gene and the residue (any change at it)."""
    text = clean(record.get("title")) + " . " + clean(record.get("abstractText"))
    if not _gene_re(t).search(text):
        return False
    return bool(re.search(rf"(?<![A-Za-z0-9])(?:p\.)?(?:{re.escape(t.ref)}|{AA3[t.ref]}){t.pos}(?!\d)|\bcodons?\s{t.pos}(?!\d)", text))


def _citation(r: dict) -> dict:
    types = [_TYPES[p] for p in (r.get("pubTypeList") or {}).get("pubType", []) if p in _TYPES]
    if r.get("source") == "PPR" and "preprint" not in types:
        types.append("preprint")
    authors = [a.get("fullName") for a in (r.get("authorList") or {}).get("author", []) if a.get("fullName")]
    j = (r.get("journalInfo") or {}).get("journal") or {}
    pmid, pmcid = r.get("pmid"), r.get("pmcid")
    return {
        "pmid": pmid, "pmcid": pmcid, "doi": r.get("doi"), "europepmc_id": f'{r.get("source")}/{r.get("id")}',
        "title": clean(r.get("title")).rstrip("."),
        "authors": ", ".join(authors[:3]) + (" et al." if len(authors) > 3 else ""),
        "journal": j.get("medlineAbbreviation") or j.get("title") or (r.get("bookOrReportDetails") or {}).get("publisher"),
        "year": int(r["pubYear"]) if str(r.get("pubYear") or "").isdigit() else None,
        "types": types, "retracted": "retracted" in types, "cited_by": r.get("citedByCount") or 0,
        "open_access": r.get("isOpenAccess") == "Y", "licence": r.get("license"),
        "link": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else f'https://europepmc.org/article/{r.get("source")}/{r.get("id")}',
    }


def _find(text: str, t: Target, need_gene: bool) -> str | None:
    """The first sentence of `text` that names the variant (and, when asked, the gene)."""
    ex, gene = exact_re(t), _gene_re(t)
    if not ex:
        return None
    for s in sentences(text):
        m = ex.search(s)
        if m and (not need_gene or gene.search(s)):
            if len(s) <= 500:
                return s
            a = max(0, m.start() - 220)
            b = min(len(s), a + 460)
            return ("\u2026" if a else "") + s[a:b].strip() + ("\u2026" if b < len(s) else "")
    return None


def check(record: dict, t: Target) -> tuple[str, str | None]:
    """Where the title and abstract name the variant: ('title'|'abstract'|'index', sentence).
    The gene has to be named in the title or abstract too, though not in the same sentence."""
    title, abstract = clean(record.get("title")), clean(record.get("abstractText"))
    if not _gene_re(t).search(title + " . " + abstract):
        return "index", None
    if s := _find(title, t, False):
        return "title", s
    if s := _find(abstract, t, False):
        return "abstract", s
    return "index", None


def body_text(xml: str) -> str:
    """Paragraph text of a JATS article body, one paragraph per line."""
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return ""
    body = root.find(".//body")
    if body is None:
        return ""
    return "\n".join(" ".join("".join(p.itertext()).split()) for p in body.iter("p"))


def _page(fx: Fetcher, query: str, size: int, sort: str | None) -> tuple[list[dict], int, dict]:
    p = {"query": query, "format": "json", "resultType": "core", "pageSize": size}
    if sort:
        p["sort"] = sort
    data, rec = fx.get_json(SEARCH, p, source="europepmc")
    return (data.get("resultList") or {}).get("result", []), int(data.get("hitCount") or 0), rec


CURATED_MAX = 60      # curated citations looked up for one variant


def curated_papers(curated: dict[str, list[dict]], seen_pmids: set[str], t: Target, fx: Fetcher, tumour_names: list[str]) -> tuple[list[dict], list[dict], int]:
    """The papers the curated evidence cites that the search did not return:
    their citations from Europe PMC, with where the variant is named if the
    title or abstract does. Papers are listed in the order of the evidence."""
    todo = [p for p in curated if p not in seen_pmids]
    rows, recs = [], []
    tn = [n.lower() for n in tumour_names]
    for i in range(0, len(todo[:CURATED_MAX]), 15):
        ids = todo[i:i + 15]
        data, rec = fx.get_json(SEARCH, {"query": "(" + " OR ".join(f"EXT_ID:{p}" for p in ids) + ") AND SRC:MED", "format": "json", "resultType": "core",
                                         "pageSize": 100}, source="europepmc")
        recs.append(rec)
        got = {str(r.get("pmid") or r.get("id")): r for r in ((data or {}).get("resultList") or {}).get("result", [])}
        for p in ids:
            r = got.get(p)
            if not r:
                continue
            c = _citation(r)
            where, _ = check(r, t)
            text = (clean(r.get("title")) + " " + clean(r.get("abstractText"))).lower()
            c["found_in"] = where if where != "index" else "not in title or abstract"
            c["quote"], c["names_tumour_type"], c["curated"] = None, (any(n in text for n in tn) if tn else None), curated[p]
            if not c["retracted"]:
                rows.append(c)
    return rows, recs, max(0, len(todo) - CURATED_MAX)


def search(t: Target, fx: Fetcher, tumour_names: list[str] | None = None, limit: int = 12, full_text_checks: int = 6,
           min_before_full_text: int = 5, curated: dict[str, list[dict]] | None = None) -> dict:
    """Papers naming one variant.

    tumour_names          papers that also name one of these are listed first
    full_text_checks      how many reusable full texts to fetch and read
    min_before_full_text  the full-text search runs when fewer papers than
                          this name the variant in title or abstract
    """
    if not t.search_terms:
        return {"target": t.label, "searched": None, "counts": {"named_in_title_or_abstract": 0}, "papers": [],
                "note": "This variant has no protein or coding name to search for."}
    qs = queries(t)
    recs, seen, rows = [], {}, []
    total = 0
    # the most relevant, the most cited and the newest: three views of the same hit list
    for sort, size in ((None, 100), ("CITED desc", 50), ("P_PDATE_D desc", 50)):
        res, total, rec = _page(fx, qs["title_abstract"], size, sort)
        recs.append(rec)
        for r in res:
            key = f'{r.get("source")}/{r.get("id")}'
            if key not in seen:
                seen[key] = r
        if total <= 100:
            break
    tn = [n.lower() for n in (tumour_names or [])]
    for key, r in seen.items():
        where, sentence = check(r, t)
        c = _citation(r)
        c["found_in"] = where
        text = (clean(r.get("title")) + " " + clean(r.get("abstractText"))).lower()
        c["names_tumour_type"] = any(n in text for n in tn) if tn else None
        c["quote"] = sentence if where == "abstract" and (c["licence"] or "").lower() in QUOTABLE else None
        rows.append(c)
    confirmed = [c for c in rows if c["found_in"] in ("title", "abstract") and not c["retracted"]]
    ft_total, ft_rows = None, []
    if len(confirmed) < min_before_full_text:
        res, ft_total, rec = _page(fx, qs["full_text"], 50, None)
        recs.append(rec)
        fetched = 0
        for r in res:
            key = f'{r.get("source")}/{r.get("id")}'
            if key in seen:
                continue
            c = _citation(r)
            c["found_in"], c["quote"], c["names_tumour_type"] = "index", None, None
            if r.get("pmcid") and (c["licence"] or "").lower() in QUOTABLE and fetched < full_text_checks:
                fetched += 1
                try:
                    xml, rec2 = fx.get(FULLTEXT.format(pmcid=r["pmcid"]), source="europepmc", missing_ok=True)
                    recs.append(rec2)
                except FetchError:
                    xml = None
                if xml:
                    body = body_text(xml)
                    s = _find(body, t, True) or (_find(body, t, False) if _gene_re(t).search(body) else None)
                    if s:
                        c["found_in"], c["quote"] = "full text", s
                        c["names_tumour_type"] = any(n in body.lower() for n in tn) if tn else None
            ft_rows.append(c)
    res_total, res_rows = None, []
    if "residue" in qs:
        res, res_total, rec = _page(fx, qs["residue"], 50, "CITED desc")
        recs.append(rec)
        for r in res:
            if f'{r.get("source")}/{r.get("id")}' not in seen and names_residue(r, t):
                c = _citation(r)
                if not c["retracted"]:
                    res_rows.append(c)
    everything = rows + ft_rows
    # a preprint whose published version is also in the list adds nothing
    norm = lambda c: re.sub(r"[^a-z0-9]", "", c["title"].lower())[:80]
    published = {norm(c) for c in everything if "preprint" not in c["types"]}
    everything = [c for c in everything if "preprint" not in c["types"] or norm(c) not in published]

    def order(c):
        return (-_WHERE_WEIGHT[c["found_in"]], 0 if c["names_tumour_type"] else 1,
                -max((_TYPE_WEIGHT.get(x, 0) for x in c["types"]), default=0), -c["cited_by"], -(c["year"] or 0))
    named = sorted((c for c in everything if c["found_in"] != "index" and not c["retracted"]),
                   key=lambda c: (0 if c["names_tumour_type"] else 1, -max((_TYPE_WEIGHT.get(x, 0) for x in c["types"]), default=0),
                                  -c["cited_by"], -(c["year"] or 0)))
    # a mix, not only the most cited: the best of each kind first, then by citations
    picked, used = [], set()
    for kind in ("guideline", "meta-analysis", "systematic review", "randomised trial", "phase 3 trial", "phase 2 trial", "clinical trial", "case report"):
        for c in named:
            if kind in c["types"] and c["europepmc_id"] not in used:
                picked.append(c)
                used.add(c["europepmc_id"])
                break
    rest = [c for c in named if c["europepmc_id"] not in used]
    recent = sorted(rest, key=lambda c: -(c["year"] or 0))[:2]
    for c in recent:
        used.add(c["europepmc_id"])
    papers = (picked + [c for c in rest if c["europepmc_id"] not in used] + recent)
    papers.sort(key=order)
    index_only = [c for c in everything if c["found_in"] == "index" and not c["retracted"]]
    # papers cited by the curated evidence for this variant: marked where the search found them, added where it did not
    cur = None
    if curated:
        by_pmid = {c["pmid"]: c for c in everything + res_rows if c.get("pmid")}
        for p, records in curated.items():
            if p in by_pmid:
                by_pmid[p]["curated"] = records
        extra, crecs, skipped = curated_papers(curated, set(by_pmid), t, fx, tumour_names or [])
        recs += crecs
        found = [c for c in named if c.get("curated")]
        papers = [c for c in found if c not in papers[:limit]][:max(0, 4)] + papers      # a curated paper the search also found is always shown
        cur = {"cited": len(curated), "found_by_search": sum(p in by_pmid for p in curated), "not_looked_up": skipped,
               "papers": sorted(extra, key=lambda c: (0 if c["names_tumour_type"] else 1, -(c["year"] or 0)))}
    years = [c["year"] for c in named if c["year"]]
    return {
        "target": t.label,
        "searched": {"service": "Europe PMC", "title_abstract_query": qs["title_abstract"],
                     "full_text_query": qs["full_text"] if ft_total is not None else None, "residue_query": qs.get("residue"), "requests": recs},
        "counts": {"index_hits_title_or_abstract": total, "read_here": len(rows), "named_in_title_or_abstract": len(confirmed),
                   "index_hits_full_text_only": ft_total, "named_in_full_text_read_here": sum(c["found_in"] == "full text" for c in ft_rows),
                   "by_type": {k: sum(k in c["types"] for c in named) for k in _TYPE_WEIGHT if any(k in c["types"] for c in named)},
                   "years": [min(years), max(years)] if years else None,
                   "retracted_left_out": sum(c["retracted"] for c in everything)},
        "papers": papers[:limit], "papers_not_shown": max(0, len(named) - limit),
        "found_by_index_only": sorted(index_only, key=lambda c: (-c["cited_by"], -(c["year"] or 0)))[:8],
        "found_by_index_only_not_shown": max(0, len(index_only) - 8),
        "curated": cur,
        # the same residue with any change ("KRAS codon 12 mutations"): related, not a statement about this variant
        "residue": {"names": residue_names(t), "index_hits": res_total, "papers": res_rows[:8]} if res_total is not None else None,
    }
