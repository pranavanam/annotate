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


def sources_moved(result_parquet, bundle_root) -> dict:
    """Sources whose version in the bundle folder differs from the one the run used: {source: [used, current]}."""
    from .bundle import find_bundles
    m = _meta(result_parquet)
    profile = m.get("profile", "commercial")
    used = {s["source"]: s.get("version") for s in m.get("sources_used", [])}
    now = {b["source"]: b.get("version") for b in find_bundles(bundle_root) if profile == "research" or b.get("commercial_use") == "yes"}
    return {s: [used.get(s), now.get(s)] for s in sorted(used.keys() | now.keys()) if used.get(s) != now.get(s)}


_NAMED = {"profile", "genome", "cnv", "fusions", "purity", "ploidy", "germline_cnv", "include_filtered"}


def _run_takes() -> set:
    import inspect
    from . import pipeline
    return set(inspect.signature(pipeline.run).parameters)


def reanalyse(old_parquet, vcf, bundle_root, out_parquet) -> dict:
    """Run the sample again with the settings of the old run, against the
    sources as they are now, and return what changed."""
    from .pipeline import run
    m = _meta(old_parquet)
    r = m.get("run")
    if not r:
        raise ValueError(f"{old_parquet} has no run record beside it: it was not written by `varanno run`")
    roles, st = r.get("samples") or {}, r.get("settings") or {}
    run(vcf, out_parquet, bundle_root, sample=roles.get("sample"), tumour=roles.get("tumour"), normal=roles.get("normal"),
        ancestry=r.get("ancestry"), tumour_type=r.get("tumour_type"), profile=st.get("profile") or m.get("profile", "commercial"),
        regions=r.get("regions"), genome=st.get("genome"), cnv=st.get("cnv"), fusions=st.get("fusions"),
        purity=st.get("purity"), ploidy=st.get("ploidy") or 2.0, germline_cnv=st.get("germline_cnv"),
        # a run made before the switch existed kept the records its caller had failed
        include_filtered=bool(st.get("include_filtered", True)),
        # every other stored setting run() takes (sv, hrd_segments, msi_result, and whatever is added later)
        **{k: v for k, v in st.items() if k in _run_takes() and k not in _NAMED})
    return diff(old_parquet, out_parquet)


def sweep(data_dir, bundle_root, rerun: bool = True) -> dict:
    """Go through the runs a service has stored (one folder each, with its
    input and result) and rerun those whose sources have moved. The latest
    result replaces `result.parquet`; the one before is kept as
    `result.<n>.parquet`, and every comparison is appended to `changes.json`."""
    out = {"runs": 0, "up_to_date": 0, "rerun": 0, "need_review": [], "failed": {}}
    for d in sorted(p for p in Path(data_dir).iterdir() if (p / "result.parquet").exists()):
        out["runs"] += 1
        res = d / "result.parquet"
        moved = sources_moved(res, bundle_root)
        if not moved:
            out["up_to_date"] += 1
            continue
        if not rerun:
            out["need_review"].append({"run": d.name, "sources_moved": moved, "not_rerun": True})
            continue
        vcf = next((d / n for n in ("input.vcf.gz", "input.vcf") if (d / n).exists()), None)
        try:
            if vcf is None:
                raise ValueError("the input VCF is no longer stored")
            new = d / "result.new.parquet"
            change = reanalyse(res, vcf, bundle_root, new)
            n = 1 + sum(1 for _ in d.glob("result.[0-9]*.parquet"))
            for suffix in ("", ".run.json"):
                (d / f"result.parquet{suffix}").rename(d / f"result.{n}.parquet{suffix}")
                (d / f"result.new.parquet{suffix}").rename(d / f"result.parquet{suffix}")
            log = d / "changes.json"
            history = json.loads(log.read_text()) if log.exists() else []
            history.append({"replaced": f"result.{n}.parquet"} | change)
            log.write_text(json.dumps(history, indent=2) + "\n")
            out["rerun"] += 1
            if change["needs_review"]:
                out["need_review"].append({"run": d.name, "by_report_effect": change["by_report_effect"], "sources_moved": change["sources_that_differ"]})
        except Exception as e:                       # one bad run must not stop the night's sweep
            out["failed"][d.name] = f"{type(e).__name__}: {e}"
    return out
