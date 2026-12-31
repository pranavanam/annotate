"""Splice evidence: position against exon junctions, PP3/BP4/BP7, ingest."""
import copy

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from tests.test_consequence import build
from varanno.germline.engine import classify, load_rules, splice_evidence
from varanno.ingest import splice

R = load_rules()
COL = "openspliceai_ds_max"


def _other(base):
    return "A" if base != "A" else "C"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_intron_offset_and_exon_edge(strand):
    gm, g, row = build(strand)
    e1, s2 = row["exon_ends"][0], row["exon_starts"][1]
    right_is_donor = strand == "+"          # the right end of a + strand exon is its donor
    sign = lambda d, donor: d if donor else -d
    c = gm.annotate("1", e1 + 7, g[e1 + 6], _other(g[e1 + 6]))
    assert (c.intron_offset, c.exon_edge) == (sign(7, right_is_donor), None)
    c = gm.annotate("1", s2 - 21, g[s2 - 22], _other(g[s2 - 22]))
    assert (c.intron_offset, c.exon_edge) == (sign(21, not right_is_donor), None)
    c = gm.annotate("1", s2 + 4, g[s2 + 3], _other(g[s2 + 3]))      # fifth base of exon 2
    assert (c.intron_offset, c.exon_edge) == (None, sign(5, not right_is_donor))
    # the outer end of the first exon is not a junction: nearest is its inner end
    s1 = row["exon_starts"][0]
    c = gm.annotate("1", s1 + 1, g[s1], _other(g[s1]))
    assert c.exon_edge == sign(e1 - s1, right_is_donor)


def ev(row):
    return [(e.code, e.points) for e in splice_evidence(row, R, [])]


def test_low_score_gives_bp4_and_bp7_only_where_the_guideline_allows():
    assert ev({"csq_consequence": "synonymous", COL: 0.02}) == [("BP4", -1), ("BP7", -1)]
    assert ev({"csq_consequence": "intron", "csq_intron_offset": 7, COL: 0.1}) == [("BP4", -1), ("BP7", -1)]
    assert ev({"csq_consequence": "intron", "csq_intron_offset": -21, COL: 0.0}) == [("BP4", -1), ("BP7", -1)]
    assert ev({"csq_consequence": "splice_region", "csq_intron_offset": 6, COL: 0.0}) == [("BP4", -1)]
    assert ev({"csq_consequence": "intron", "csq_intron_offset": -20, COL: 0.0}) == [("BP4", -1)]
    assert ev({"csq_consequence": "splice_region", "csq_exon_edge": 2, COL: 0.0}) == [("BP4", -1)]
    assert ev({"csq_consequence": "utr", COL: 0.0}) == [("BP4", -1)]


def test_high_score_gives_pp3_and_the_middle_gives_nothing():
    assert ev({"csq_consequence": "synonymous", COL: 0.2}) == [("PP3", 1)]
    assert ev({"csq_consequence": "intron", "csq_intron_offset": 300, COL: 0.9}) == [("PP3", 1)]
    assert ev({"csq_consequence": "synonymous", COL: 0.15}) == []
    assert ev({"csq_consequence": "synonymous"}) == []


def test_loss_of_function_variants_get_no_splice_evidence():
    assert ev({"csq_consequence": "splice_donor", "csq_lof_type": "splice", COL: 0.99}) == []


def test_missense_counts_pp3_and_bp4_once():
    am = "alphamissense_am_pathogenicity"
    codes = lambda row: [(e.code, e.source) for e in classify(row, R).evidence]
    # benign missense score but a splice signal: BP4 goes, PP3 comes from splicing
    assert codes({"csq_consequence": "missense", am: 0.03, COL: 0.6}) == [("PP3", "openspliceai")]
    # missense predictor already gives PP3: splicing does not add a second one
    assert codes({"csq_consequence": "missense", am: 0.99, COL: 0.6}) == [("PP3", "alphamissense")]
    # no splice signal: the missense predictor stands
    assert codes({"csq_consequence": "missense", am: 0.03, COL: 0.01}) == [("BP4", "alphamissense")]


def test_classes_from_splice_evidence():
    silent = {"csq_consequence": "synonymous", COL: 0.01}
    assert classify(silent, R).classification == "likely_benign"                       # BP4 + BP7
    assert classify(silent | {"gnomad_af": 0.0}, R, have_frequency_data=True).classification == "likely_benign"  # PM2 does not undo it
    assert classify({"csq_consequence": "utr", COL: 0.01}, R).classification == "uncertain"      # a prediction alone
    assert classify({"csq_consequence": "synonymous", COL: 0.9}, R).classification == "uncertain"


def test_a_licensed_score_column_takes_precedence_and_rule_can_be_switched_off():
    row = {"csq_consequence": "synonymous", "spliceai_ds_max": 0.5, COL: 0.0}
    assert [e.source for e in splice_evidence(row, R, [])] == ["spliceai"]
    r = copy.deepcopy(R)
    del r["splice"]
    assert classify({"csq_consequence": "synonymous", COL: 0.0}, r).evidence == []


def test_ingest_keeps_one_row_per_variant(tmp_path):
    rows = [{"chrom": "1", "pos": 100, "ref": "a", "alt": "G", "ds_ag": 0.1, "ds_al": 0.0, "ds_dg": 0.0, "ds_dl": 0.3, "ds_max": 0.3},
            {"chrom": "1", "pos": 100, "ref": "A", "alt": "G", "ds_ag": 0.2, "ds_al": 0.0, "ds_dg": 0.0, "ds_dl": 0.1, "ds_max": 0.2}]
    src = tmp_path / "scores.parquet"
    pq.write_table(pa.Table.from_pylist(rows), src)
    m = splice.ingest(src, tmp_path / "bundles", "test-model")
    assert m["rows"] == 1 and m["commercial_use"] == "yes" and "GPL" in m["licence"]
    out = pq.read_table(tmp_path / "bundles" / "openspliceai" / "test-model" / "data.parquet").to_pylist()
    assert out[0]["ref"] == "A" and abs(out[0]["ds_max"] - 0.3) < 1e-6 and abs(out[0]["ds_ag"] - 0.2) < 1e-6


def test_coding_in_another_transcript_blocks_benign_splice_evidence():
    from varanno.consequence import GeneModels
    from varanno.ingest.genemodels import merge_regions
    assert merge_regions({"1": [(10, 20), (19, 30), (40, 50)], "2": [(5, 6)]}, pad=2) == [
        {"chrom": "1", "start": 8, "end": 32}, {"chrom": "1", "start": 38, "end": 52}, {"chrom": "2", "start": 3, "end": 8}]
    gm, g, row = build("+")
    mid = row["exon_ends"][0] + 50
    alt = _other(g[mid - 1])
    assert gm.annotate("1", mid, g[mid - 1], alt).other_coding is None          # regions not loaded: unknown
    gm2 = GeneModels([row], other_cds=[{"chrom": "1", "start": mid - 5, "end": mid + 5}])
    c = gm2.annotate("1", mid, g[mid - 1], alt)
    assert c.consequence == "intron" and c.other_coding is True
    assert gm2.annotate("1", mid + 20, g[mid + 19], _other(g[mid + 19])).other_coding is False
    quiet = {"csq_consequence": "intron", "csq_intron_offset": 50, COL: 0.0}
    assert ev(quiet | {"csq_other_coding": True}) == []
    assert ev(quiet | {"csq_other_coding": False}) == [("BP4", -1), ("BP7", -1)]
    assert ev({"csq_consequence": "intron", "csq_other_coding": True, COL: 0.5}) == [("PP3", 1)]
