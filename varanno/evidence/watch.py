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
from . import approvals
from .fetch import Fetcher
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


def run_watch(since: str, until: str | None, bundle_root, out=None, cache_dir=".evidence-cache", fetcher: Fetcher | None = None) -> dict:
    src = load_registry()["openfda"]
    genes, known, version = knowledge(bundle_root)
    res = approvals.watch(since, until, genes, fetcher or Fetcher(cache_dir), known)
    res["knowledge_base"] = {"source": "civic", "version": version} if version else None
    res["source"] = {"source": src.name, "licence": src.licence, "url": src.url}
    if out:
        Path(out).write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    new = [e for e in res["events"] if any(b.get("new_to_knowledge_base") for b in e["biomarkers"])]
    return {"since": res["since"], "until": res["until"], "written": str(out) if out else None,
            "approvals_and_new_indications": res["searched"]["approvals_and_efficacy_supplements"],
            "naming_a_gene": len(res["events"]), "of_which_new_to_knowledge_base": len(new) if known is not None else None,
            "label_not_yet_published": len(res["without_label"]),
            "events": [{"date": e["date"], "kind": e["kind"], "drug": e.get("drug"), "application": e["application"],
                        "genes": sorted({b["gene"] for b in e["biomarkers"]}),
                        "new_for": sorted({b["gene"] for b in e["biomarkers"] if b.get("new_to_knowledge_base")})} for e in res["events"]]}
