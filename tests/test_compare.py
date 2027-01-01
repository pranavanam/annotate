"""Changes between two runs of the same sample."""
import json

import pyarrow as pa
import pyarrow.parquet as pq

from varanno.compare import diff


def _write(path, rows, sources):
    pq.write_table(pa.Table.from_pylist(rows), path)
    (path.parent / (path.name + ".run.json")).write_text(json.dumps({"sources_used": sources, "run": {"germline_rules": "0.5"}}))


def _v(pos, cls, tier=None, gene="G"):
    return {"chrom": "1", "pos": pos, "ref": "A", "alt": "T", "csq_gene": gene, "csq_hgvs_c": f"c.{pos}A>T", "csq_hgvs_p": None,
            "reported_class": cls, "reported_basis": "computed by varanno", "amp_tier": tier}


def test_changes_are_ranked_by_what_they_do_to_a_report(tmp_path):
    old, new = tmp_path / "old.parquet", tmp_path / "new.parquet"
    _write(old, [_v(1, "uncertain"), _v(2, "pathogenic"), _v(3, "uncertain"), _v(4, "benign"), _v(5, "uncertain", "III"), _v(9, "benign")],
           [{"source": "clinvar", "version": "2026-12-01"}, {"source": "civic", "version": "a"}])
    _write(new, [_v(1, "likely_pathogenic"), _v(2, "uncertain"), _v(3, "likely_benign"), _v(4, "benign"), _v(5, "uncertain", "I-A"), _v(7, "benign")],
           [{"source": "clinvar", "version": "2026-12-28"}, {"source": "civic", "version": "a"}])
    d = diff(old, new)
    assert (d["variants_in_both"], d["only_in_old"], d["only_in_new"], d["changed"]) == (5, 1, 1, 4)
    assert d["by_report_effect"] == {"newly reportable": 2, "no longer reportable": 1, "not reportable before or after": 1}
    assert [c["report_effect"] for c in d["changes"]][:3] == ["newly reportable", "newly reportable", "no longer reportable"]
    assert d["sources_that_differ"] == {"clinvar": ["2026-12-01", "2026-12-28"]} and d["needs_review"] is True
    assert d["changes"][0]["changes"]["reported_class"] in (["uncertain", "likely_pathogenic"], [None, None]) or d["changes"][0]["changes"].get("amp_tier")


def test_identical_runs_need_no_review(tmp_path):
    a, b = tmp_path / "a.parquet", tmp_path / "b.parquet"
    rows = [_v(1, "pathogenic"), _v(2, "benign")]
    _write(a, rows, []); _write(b, rows, [])
    d = diff(a, b)
    assert d["changed"] == 0 and d["needs_review"] is False and d["sources_that_differ"] == {}


VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t1000\t.\tA\tG\t.\t.\t.\tGT:DP\t0/1:40\n"


def _bundle(root, version):
    d = root / "notes" / version
    d.mkdir(parents=True)
    pq.write_table(pa.table({"x": [1]}), d / "data.parquet")
    (d / "manifest.json").write_text(json.dumps({"source": "notes", "version": version, "commercial_use": "yes", "key": "knowledge", "licence": "CC0"}))


def test_sweep_reruns_only_the_runs_whose_sources_moved(tmp_path):
    from varanno.compare import sources_moved, sweep
    from varanno.pipeline import run
    bundles, runs = tmp_path / "bundles", tmp_path / "runs"
    _bundle(bundles, "2026-01")
    d = runs / "r1"
    d.mkdir(parents=True)
    (d / "input.vcf").write_text(VCF)
    run(d / "input.vcf", d / "result.parquet", bundles, ancestry="sas")
    assert sources_moved(d / "result.parquet", bundles) == {}
    assert sweep(runs, bundles) == {"runs": 1, "up_to_date": 1, "rerun": 0, "need_review": [], "failed": {}}
    _bundle(bundles, "2026-02")                                   # a new release arrives
    assert sources_moved(d / "result.parquet", bundles) == {"notes": ["2026-01", "2026-02"]}
    look = sweep(runs, bundles, rerun=False)
    assert look["rerun"] == 0 and look["need_review"][0]["not_rerun"] is True and not (d / "result.1.parquet").exists()
    done = sweep(runs, bundles)
    assert done["rerun"] == 1 and done["failed"] == {} and done["need_review"] == []      # rerun, nothing changed for the report
    assert (d / "result.1.parquet").exists() and (d / "result.1.parquet.run.json").exists()
    history = json.loads((d / "changes.json").read_text())
    assert history[0]["replaced"] == "result.1.parquet" and history[0]["sources_that_differ"] == {"notes": ["2026-01", "2026-02"]}
    assert json.loads((d / "result.parquet.run.json").read_text())["run"]["ancestry"] == "sas"        # the settings carried over
    assert sweep(runs, bundles)["up_to_date"] == 1
    (d / "input.vcf").unlink()
    _bundle(bundles, "2026-03")
    assert "no longer stored" in sweep(runs, bundles)["failed"]["r1"]
