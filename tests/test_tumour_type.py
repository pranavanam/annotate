"""Tumour type hierarchy, its use in tiers, and mutation burden."""
from varanno.ingest.disease import read_obo
from varanno.somatic import burden as tmb
from varanno.somatic.disease import Diseases
from varanno.somatic.engine import Knowledge, load_rules, tumour_match

OBO = """format-version: 1.2
data-version: releases/2026-12-22/doid.obo

[Term]
id: DOID:162
name: cancer

[Term]
id: DOID:1324
name: lung cancer
synonym: "lung neoplasm" EXACT []
is_a: DOID:162 ! cancer

[Term]
id: DOID:3908
name: lung non-small cell carcinoma
synonym: "non-small cell lung cancer" EXACT []
synonym: "something loosely related" RELATED []
is_a: DOID:1324 ! lung cancer

[Term]
id: DOID:3910
name: lung adenocarcinoma
is_a: DOID:3908 ! lung non-small cell carcinoma

[Term]
id: DOID:1909
name: melanoma
is_a: DOID:162 ! cancer

[Term]
id: DOID:999
name: retired term
is_obsolete: true

[Typedef]
id: part_of
name: part of
"""


def _diseases(tmp_path):
    f = tmp_path / "doid.obo"
    f.write_text(OBO)
    rows, release = read_obo(f)
    assert release == "releases/2026-12-22/doid.obo"
    assert {r["doid"] for r in rows} == {"162", "1324", "3908", "3910", "1909"}      # the retired term is left out
    return Diseases(rows)


def test_names_as_written_on_a_request_are_placed(tmp_path):
    d = _diseases(tmp_path)
    assert d.resolve("Lung Adenocarcinoma") == "3910"
    assert d.resolve("non-small cell lung cancer") == "3908"       # exact synonym
    assert d.resolve("NSCLC") == "3908"                            # common short form
    assert d.resolve("adenocarcinoma, lung") == "3910"             # same words, other order
    assert d.resolve("DOID:1909") == "1909"
    assert d.resolve("something loosely related") is None          # only exact synonyms count
    assert d.resolve("unheard-of tumour") is None


def test_evidence_in_a_broader_disease_covers_the_subtype(tmp_path):
    d = _diseases(tmp_path)
    assert d.relation("3910", "3910") == "same"
    assert d.relation("3910", "1324") == "narrower"
    assert d.relation("3910", "162") == "narrower"                 # evidence in any cancer
    assert d.relation("1324", "3910") == "broader"
    assert d.relation("3910", "1909") == "different"
    assert d.relation("3910", None) is None


def test_tier_matching_uses_the_hierarchy_and_falls_back_to_words(tmp_path):
    d = _diseases(tmp_path)
    kb = Knowledge([], [], diseases=d)
    cfg = dict(load_rules()["tiers"])
    adeno = d.resolve("lung adenocarcinoma")
    assert tumour_match(kb, "lung adenocarcinoma", adeno, {"doid": "3908", "disease": "Lung Non-small Cell Carcinoma"}, cfg) == (True, "narrower")
    assert tumour_match(kb, "lung adenocarcinoma", adeno, {"doid": "1909", "disease": "Melanoma"}, cfg) == (False, "different")
    # the words would have matched "lung", the hierarchy knows better
    assert tumour_match(kb, "melanoma", "1909", {"doid": "1324", "disease": "Lung Cancer"}, cfg) == (False, "different")
    lung = d.resolve("lung cancer")
    assert tumour_match(kb, "lung cancer", lung, {"doid": "3910", "disease": "Lung Adenocarcinoma"}, cfg) == (True, "broader")
    cfg["broader_tumour_type_counts"] = False
    assert tumour_match(kb, "lung cancer", lung, {"doid": "3910", "disease": "Lung Adenocarcinoma"}, cfg) == (False, "broader")
    # a type the hierarchy cannot place, or evidence without an id, is matched by words as before
    assert tumour_match(kb, "odd lung tumour", None, {"doid": "1324", "disease": "Lung Cancer"}, cfg) == (True, "words")
    assert tumour_match(Knowledge([], []), "melanoma", None, {"doid": "1909", "disease": "Melanoma"}, cfg) == (True, "words")


def test_territory_arithmetic(tmp_path):
    a = {"1": tmb._merge([(100, 199), (150, 299), (1000, 1099)])}
    assert a == {"1": [(100, 299), (1000, 1099)]} and tmb.size(a) == 300
    bed = tmp_path / "p.bed"
    bed.write_text("track name=x\nchr1\t249\t1049\n2\t0\t10\n")
    b = tmb.read_bed(bed)
    assert b == {"1": [(250, 1049)], "2": [(1, 10)]}
    both = tmb.intersect(a, b)
    assert both == {"1": [(250, 299), (1000, 1049)]} and tmb.size(both) == 100


def _row(pos, csq="missense", origin="somatic", vaf=0.3, dp=100, af=None):
    return {"chrom": "1", "pos": pos, "csq_consequence": csq, "origin": origin, "tumour_vaf": vaf, "tumour_dp": dp, "max_af": af}


def test_burden_counts_somatic_coding_changes_in_the_territory():
    rules = load_rules()
    territory = {"1": [(1, 2_000_000)]}                            # 2 megabases
    rows = [_row(10), _row(20, "frameshift"), _row(30, "synonymous"), _row(40, origin="germline"),
            _row(50, origin="undetermined"), _row(60, vaf=0.01), _row(70, dp=5), _row(3_000_000), _row(80, "intron")]
    r = tmb.burden(rows, rules, territory, has_normal=True, whole_coding=False)
    assert r["mutations"] == 2 and r["coding_megabases"] == 2.0 and r["per_megabase"] == 1.0
    assert r["left_out_low_reads"] == 2 and r["left_out_outside_territory"] == 1 and r["high"] is False
    many = [_row(i) for i in range(1, 41)]
    assert tmb.burden(many, rules, territory, True, False)["high"] is True         # 20 per megabase


def test_burden_without_a_normal_and_on_a_small_panel_says_so():
    rules = load_rules()
    rows = [_row(10, origin=None), _row(20, origin=None, af=0.001), _row(30, origin=None, af=0.0)]
    r = tmb.burden(rows, rules, {"1": [(1, 100_000)]}, has_normal=False, whole_coding=False)
    assert r["mutations"] == 2                                     # the one seen in the population is dropped
    assert r["high"] is False                                      # 20 per megabase, but the panel is too small to judge
    assert any("No matched normal" in n for n in r["notes"]) and any("too small" in n for n in r["notes"])
