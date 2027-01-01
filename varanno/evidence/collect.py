"""Gather literature, trials and labelled indications for the variants a
report lists, and keep them beside the result table.

`varanno evidence RESULT.parquet` writes RESULT.parquet.evidence.json. The
report reads that file if it is there. Keeping the search a separate step
means a classification run never depends on the network, the searches can be
refreshed on their own (new trials open every week), and the file is the
audit record: every request made, and when.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import pyarrow.parquet as pq

from ..bundle import find_bundles
from ..registry import load_registry
from . import approvals, ema, literature, trials
from .fetch import FetchError, Fetcher
from .literature import WEEK
from .mentions import from_biomarker, from_event, from_row, load_aliases

SCHEMA = 1
KINDS = ("literature", "trials", "approvals", "approvals_eu")
SOURCE_OF = {"literature": "europepmc", "trials": "clinicaltrials_gov", "approvals": "openfda", "approvals_eu": "ema"}
P_LP = ("pathogenic", "likely_pathogenic")
ONC = ("oncogenic", "likely_oncogenic")


def genomic(r: dict) -> str:
    """The key a report uses for a variant."""
    return f"chr{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']} (GRCh38)"


def reportable(rows: list[dict], mode: str) -> list[dict]:
    """The variants a report lists (see report.build): these get evidence."""
    out = []
    for r in rows:
        cls = r.get("reported_class")
        if mode == "tumour" and r.get("report_as") == "somatic":
            keep = (r.get("amp_tier") or "").startswith(("I-", "II-")) or cls in ONC
        else:
            keep = cls in P_LP or (mode != "tumour" and cls == "uncertain" and (r.get("germline_points") or 0) >= 3
                                   and json.loads(r.get("germline_evidence") or "[]"))
        if keep and r.get("csq_gene"):
            out.append(r)
    return out


def _therapies(r: dict) -> list[str]:
    names = []
    for rec in json.loads(r.get("amp_tier_records") or "[]"):
        names += [x for x in (rec.get("therapies") or "").split("|") if x]
    return sorted(set(names))


def _cited(records: list[dict], pmids: dict[str, str]) -> dict[str, list[dict]]:
    """PubMed id -> the curated records that cite it, for one variant's evidence records."""
    out: dict[str, list[dict]] = {}
    for rec in records:
        p = pmids.get(rec.get("record") or "")
        if p:
            out.setdefault(p, []).append({k: rec.get(k) for k in ("record", "type", "significance", "disease", "therapies", "link")})
    return out


def collect(result_parquet, out=None, country: str | None = None, cache_dir=None, offline: bool = False, kinds=KINDS,
            max_variants: int = 60, fetcher: Fetcher | None = None, tumour_terms: list[str] | None = None, bundle_root=None,
            biomarkers: list[str] | None = None) -> dict:
    """bundle_root: when it holds the Disease Ontology, the parents of the
    reported tumour type are searched with it (as well as the built-in names)."""
    result_parquet = Path(result_parquet)
    rows = pq.read_table(result_parquet).to_pylist()
    meta_path = Path(str(result_parquet) + ".run.json")
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
    run = meta.get("run") or {}
    profile = meta.get("profile") or "commercial"
    mode = run.get("mode") or ("tumour" if rows and "report_as" in rows[0] else "germline")
    tumour_type = run.get("tumour_type")
    reg = load_registry()
    skipped = [k for k in kinds if not reg[SOURCE_OF[k]].allowed(profile)]
    kinds = [k for k in kinds if k not in skipped]
    fx = fetcher or Fetcher(cache_dir or Path(str(result_parquet) + ".evidence-cache"), offline=offline)
    lit_fx = fx
    aliases = load_aliases()
    if tumour_terms is None and tumour_type:
        tumour_terms = trials.broader_terms(tumour_type)
        doid = next((b for b in find_bundles(bundle_root) if b["source"] == "doid"), None) if bundle_root else None
        if doid:
            from ..somatic.disease import Diseases
            low = {x.lower() for x in tumour_terms + [tumour_type]}
            tumour_terms += [x for x in trials.ontology_terms(Diseases.load(doid["path"]), tumour_type) if x.lower() not in low]
    tnames = ([tumour_type] + tumour_terms) if tumour_type else []
    # PubMed ids of the curated evidence, when the CIViC bundle carries them
    pmids: dict[str, str] = {}
    civic = next((b for b in find_bundles(bundle_root) if b["source"] == "civic"), None) if bundle_root else None
    if civic:
        t_civic = pq.read_table(civic["path"])
        if "pmid" in t_civic.column_names:
            pmids = {r: p for r, p in zip(t_civic.column("record").to_pylist(), t_civic.column("pmid").to_pylist()) if p}
    chosen = reportable(rows, mode)
    left_out = max(0, len(chosen) - max_variants)
    variants, errors, memo = {}, [], {}
    # copy number changes and fusions of a tumour run are searched like variants, under their name
    events = [(from_event(e, aliases), e) for e in ((run.get("structural") or {}).get("events") or [])] if mode == "tumour" else []
    todo_list = [(from_row(r, aliases), genomic(r), _therapies(r), _cited(json.loads(r.get("amp_tier_records") or "[]"), pmids)) for r in chosen[:max_variants]]
    todo_list += [(t, t.label, sorted({x for rec in e.get("records") or [] for x in (rec.get("therapies") or "").split("|") if x}), _cited(e.get("records") or [], pmids))
                  for t, e in events[:max(0, max_variants - len(todo_list))] if t]
    left_out = len(chosen) + sum(1 for t, _ in events if t) - len(todo_list)
    # tumour-wide biomarkers: a high mutation burden found by the run, and any the laboratory states (MSI comes from another test)
    marks = list(biomarkers or [])
    if mode == "tumour" and (run.get("tmb") or {}).get("high") and not any(b.lower().startswith("tmb") for b in marks):
        marks.append("tmb-high")
    stated = [b for b in (biomarkers or [])]
    for b in marks if mode == "tumour" else []:
        bt = from_biomarker(b)
        todo_list.append((bt, bt.label, None, {}))
    for t, key_name, known, cited in todo_list:
        entry = {"label": t.label, "gene": t.gene, "names_searched": t.search_terms, "gene_names_searched": list(t.names)}
        # trials and labelled indications are for tumours; a germline report gets the literature only
        todo = [k for k in kinds if k == "literature" or mode == "tumour"]
        for k in todo:
            key = (k, t) if k != "literature" else (k, t, tuple(sorted(cited)))
            if key not in memo:
                try:
                    if k == "literature":
                        old, lit_fx.max_age = lit_fx.max_age, WEEK
                        try:
                            memo[key] = literature.search(t, lit_fx, tnames, curated=cited)
                        finally:
                            lit_fx.max_age = old
                    elif k == "trials":
                        memo[key] = trials.match(t, tumour_type, fx, country, tumour_terms=tumour_terms)
                    elif k == "approvals_eu":
                        memo[key] = ema.for_variant(t, fx, tumour_type, tumour_terms, known_therapies=known)
                    else:
                        memo[key] = approvals.for_variant(t, fx, tumour_type, tumour_terms, known_therapies=known)
                except FetchError as e:
                    memo[key] = {"error": e.reason, "blocked": e.blocked, "url": e.url}
                    errors.append({"variant": t.label, "kind": k, "source": SOURCE_OF[k], "reason": e.reason, "url": e.url})
            entry[k] = memo[key]
        if t.event:
            entry["finding"] = t.event
        if t.event == "status":
            entry["basis"] = ("stated by the laboratory when the searches were run" if any(b.upper().startswith(t.gene) for b in stated)
                              else f'{run["tmb"]["per_megabase"]} mutations per megabase in this run, at or above the setting of {run["tmb"]["high_at"]}')
        variants[key_name] = entry
    stamps = [x["retrieved_at"] for x in fx.log if x.get("retrieved_at")]
    by_source = {}
    for x in fx.log:
        s = by_source.setdefault(x["source"], {"requests": 0, "from_cache": 0})
        s["requests"] += 1
        s["from_cache"] += bool(x.get("from_cache"))
    doc = {
        "schema": SCHEMA, "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "result": result_parquet.name, "profile": profile, "mode": mode, "tumour_type": tumour_type, "tumour_names_searched": tnames,
        "country": country, "kinds": list(kinds), "skipped_by_licence": skipped,
        "sources": [{"source": s, "licence": reg[s].licence, "url": reg[s].url, **by_source.get(s, {"requests": 0, "from_cache": 0})}
                    for s in dict.fromkeys(SOURCE_OF[k] for k in kinds)],
        "oldest_answer_used": min(stamps) if stamps else None, "newest_answer_used": max(stamps) if stamps else None,
        "variants_searched": len(variants), "variants_left_out": left_out, "errors": errors, "variants": variants,
        "biomarkers": [k for k, v in variants.items() if v.get("finding") == "status"],
        "sent_to_services": "gene names, variant names and the tumour type only; no patient or sample identifier",
    }
    out = Path(out) if out else Path(str(result_parquet) + ".evidence.json")
    out.write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    summary = {"evidence": str(out), "variants_searched": len(variants), "variants_left_out": left_out, "errors": len(errors),
               "skipped_by_licence": skipped, "requests": {s: v for s, v in by_source.items()}}
    for k in kinds:
        got = [v[k] for v in variants.values() if k in v and "error" not in v[k]]
        if k == "literature":
            summary[k] = {"papers_naming_a_variant": sum(g["counts"]["named_in_title_or_abstract"] + (g["counts"].get("named_in_full_text_read_here") or 0) for g in got)}
        elif k == "trials":
            summary[k] = {"trials_asking_for_an_alteration": sum(g["counts"]["asks_for_alteration"] for g in got)}
        elif k == "approvals_eu":
            summary[k] = {"authorised_indications": sum(len(g["indications"]) for g in got)}
        else:
            summary[k] = {"labelled_indications": sum(len(g["indications"]) for g in got)}
    return summary
