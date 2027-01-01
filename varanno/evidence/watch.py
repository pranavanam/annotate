"""`varanno approvals`: what the FDA approved lately that the knowledge base
may not hold yet.

Genes and the therapies already recorded for each come from the CIViC bundle
when there is one; without it the genes of aliases.yaml are checked and
nothing is marked as new.
"""
from __future__ import annotations

import json
from pathlib import Path

from ..bundle import find_bundles
from ..registry import load_registry
from . import approvals, ema
from .fetch import FetchError, Fetcher
from .mentions import load_aliases


def knowledge(bundle_root) -> tuple[dict[str, list[str]], dict[str, set[str]] | None, str | None]:
    """(gene -> aliases, gene -> known therapy names, CIViC version)."""
    aliases = load_aliases()
    civic = next((b for b in find_bundles(bundle_root) if b["source"] == "civic"), None)
    if not civic:
        return aliases, None, None
    import duckdb
    known: dict[str, set[str]] = {}
    for gene, therapies in duckdb.sql(f"SELECT gene, therapies FROM read_parquet('{civic['path']}') WHERE gene IS NOT NULL").fetchall():
        s = known.setdefault(gene, set())
        s.update(x.lower() for x in (therapies or "").split("|") if x)
    genes = {g: aliases.get(g, []) for g in sorted(set(known) | set(aliases))}
    return genes, known, civic["version"]


def run_watch(since: str, until: str | None, bundle_root, out=None, cache_dir=".evidence-cache", fetcher: Fetcher | None = None,
              regulators=("fda", "ema")) -> dict:
    reg = load_registry()
    genes, known, version = knowledge(bundle_root)
    fx = fetcher or Fetcher(cache_dir)
    full, summary = {"since": since, "until": until, "knowledge_base": {"source": "civic", "version": version} if version else None}, {}
    brief = lambda e: {"date": e["date"], "kind": e["kind"], "drug": e.get("drug"), "application": e["application"],
                       "genes": sorted({b["gene"] for b in e["biomarkers"]}),
                       "new_for": sorted({b["gene"] for b in e["biomarkers"] if b.get("new_to_knowledge_base")})}
    new = lambda events: sum(any(b.get("new_to_knowledge_base") for b in e["biomarkers"]) for e in events) if known is not None else None
    for name, source in (("fda", "openfda"), ("ema", "ema")):
        if name not in regulators:
            continue
        src = reg[source]
        try:
            res = (approvals.watch if name == "fda" else ema.watch)(since, until, genes, fx, known)
        except FetchError as e:
            full[name] = summary[name] = {"error": e.reason, "url": e.url}       # not searched, which is not the same as nothing new
            continue
        res["source"] = {"source": src.name, "licence": src.licence, "url": src.url}
        full[name], full["until"] = res, res["until"]
        summary[name] = {"naming_a_gene": len(res["events"]), "of_which_new_to_knowledge_base": new(res["events"]),
                         "events": [brief(e) for e in res["events"]]}
        if name == "fda":
            summary[name] |= {"approvals_and_new_indications": res["searched"]["approvals_and_efficacy_supplements"],
                              "label_not_yet_published": len(res["without_label"])}
        else:
            summary[name] |= {"authorisations_and_opinions": res["searched"]["with_activity_in_period"]}
    if out:
        Path(out).write_text(json.dumps(full, indent=1) + "\n", encoding="utf-8")
    return {"since": since, "until": full["until"], "written": str(out) if out else None, **summary}
