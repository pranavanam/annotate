"""What changed between two runs of the same sample.

Sources move: ClinVar every week, CIViC every day. Running the sample again
against new bundles and comparing the two tables shows which results changed,
which of those change what a report would say, and which source versions
differ between the runs.
"""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

FIELDS = ("reported_class", "reported_basis", "germline_class", "oncogenicity_class", "amp_tier", "report_as")
_P = ("pathogenic", "likely_pathogenic", "oncogenic", "likely_oncogenic")


def _reportable(r: dict) -> bool:
    return r.get("reported_class") in _P or (r.get("amp_tier") or "").startswith(("I-", "II-"))


def _meta(path) -> dict:
    p = Path(str(path) + ".run.json")
    return json.loads(p.read_text()) if p.exists() else {}


def _name(r: dict) -> str:
    c, p = r.get("csq_hgvs_c"), r.get("csq_hgvs_p")
    return f"{r.get('csq_gene') or 'no gene'} " + (f"{c} ({p})" if c and p else c or r.get("csq_consequence") or "")


def diff(old_parquet, new_parquet) -> dict:
    key = lambda r: (r["chrom"], r["pos"], r["ref"], r["alt"])
    old = {key(r): r for r in pq.read_table(old_parquet).to_pylist()}
    new = {key(r): r for r in pq.read_table(new_parquet).to_pylist()}
    changed = []
    for k in old.keys() & new.keys():
        a, b = old[k], new[k]
        d = {f: [a.get(f), b.get(f)] for f in FIELDS if f in a and f in b and a.get(f) != b.get(f)}
        if not d or set(d) == {"reported_basis"}:
            continue
        was, now = _reportable(a), _reportable(b)
        changed.append({"variant": "-".join(map(str, k)), "name": _name(b), "changes": d,
                        "report_effect": "newly reportable" if now and not was else "no longer reportable" if was and not now
                        else "reportable, details changed" if now else "not reportable before or after"})
    rank = {"newly reportable": 0, "no longer reportable": 1, "reportable, details changed": 2}
    changed.sort(key=lambda c: (rank.get(c["report_effect"], 3), c["name"]))
    ma, mb = _meta(old_parquet), _meta(new_parquet)
    va = {s["source"]: s.get("version") for s in ma.get("sources_used", [])}
    vb = {s["source"]: s.get("version") for s in mb.get("sources_used", [])}
    sources = {s: [va.get(s), vb.get(s)] for s in sorted(va.keys() | vb.keys()) if va.get(s) != vb.get(s)}
    rules = {k: [(ma.get("run") or {}).get(k), (mb.get("run") or {}).get(k)] for k in ("germline_rules", "somatic_rules")
             if (ma.get("run") or {}).get(k) != (mb.get("run") or {}).get(k)}
    effects: dict[str, int] = {}
    for c in changed:
        effects[c["report_effect"]] = effects.get(c["report_effect"], 0) + 1
    return {"variants_in_both": len(old.keys() & new.keys()), "only_in_old": len(old.keys() - new.keys()), "only_in_new": len(new.keys() - old.keys()),
            "changed": len(changed), "by_report_effect": effects, "sources_that_differ": sources, "rules_that_differ": rules,
            "needs_review": any(c["report_effect"] != "not reportable before or after" for c in changed), "changes": changed}
