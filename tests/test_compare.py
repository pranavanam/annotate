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
