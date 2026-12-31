"""PVS1 strength from consequence, decay prediction and gene mechanism."""
import copy

import pytest

from varanno.germline.engine import classify, load_rules, lof_evidence, lof_mechanism

R = load_rules()
EST = {"clingen_hi_score": 3}
PRES = {"gencc_best_classification": "Definitive"}


def codes(row):
    return [(e.code, e.points) for e in lof_evidence(row, R)]


def test_mechanism_levels():
    assert lof_mechanism(EST, R) == "established"
    assert lof_mechanism(PRES, R) == "presumed"
    assert lof_mechanism({"clingen_hi_score": 30, "gencc_best_classification": "Limited"}, R) is None
    assert lof_mechanism({}, R) is None


@pytest.mark.parametrize("row,want", [
    ({"csq_lof_type": "nonsense", "csq_nmd": "predicted", "csq_frac_lost": 0.5}, ("PVS1", 8)),
    ({"csq_lof_type": "frameshift", "csq_nmd": "escape", "csq_frac_lost": 0.3}, ("PVS1_Strong", 4)),
    ({"csq_lof_type": "nonsense", "csq_nmd": "escape", "csq_frac_lost": 0.05}, ("PVS1_Moderate", 2)),
    ({"csq_lof_type": "splice", "csq_nmd": "inframe", "csq_frac_lost": 0.2}, ("PVS1_Strong", 4)),
    ({"csq_lof_type": "splice", "csq_nmd": "inframe", "csq_frac_lost": 0.02}, ("PVS1_Moderate", 2)),
    ({"csq_lof_type": "start_loss"}, ("PVS1_Supporting", 1)),
    ({"csq_lof_type": "splice_first_exon", "csq_nmd": "escape"}, ("PVS1_Moderate", 2)),
])
def test_decision_tree_in_established_gene(row, want):
    assert codes(row | EST) == [want]


def test_presumed_mechanism_lowers_strength_one_level():
    assert codes({"csq_lof_type": "nonsense", "csq_nmd": "predicted"} | PRES) == [("PVS1_Strong", 4)]
    assert codes({"csq_lof_type": "nonsense", "csq_nmd": "escape", "csq_frac_lost": 0.05} | PRES) == [("PVS1_Supporting", 1)]
    assert codes({"csq_lof_type": "start_loss"} | PRES) == []


def test_no_pvs1_without_mechanism_or_without_lof():
    assert codes({"csq_lof_type": "nonsense", "csq_nmd": "predicted"}) == []
    assert codes({"csq_consequence": "missense"} | EST) == []


def test_presumed_can_be_switched_off():
    r = copy.deepcopy(R)
    r["lof"]["presumed_gencc"] = []
    assert lof_evidence({"csq_lof_type": "nonsense", "csq_nmd": "predicted"} | PRES, r) == []


def test_truncating_variant_absent_from_population_is_likely_pathogenic():
    row = {"csq_gene": "G", "csq_lof_type": "frameshift", "csq_nmd": "predicted"} | EST
    r = classify(row, R, have_frequency_data=True)
    assert r.classification == "likely_pathogenic" and r.points == 9
    # in a gene where loss of function is only presumed it stays uncertain
    r = classify({"csq_gene": "G", "csq_lof_type": "frameshift", "csq_nmd": "predicted"} | PRES, R, have_frequency_data=True)
    assert r.classification == "uncertain" and r.points == 5


def test_common_truncating_variant_is_benign():
    row = {"csq_gene": "G", "csq_lof_type": "nonsense", "csq_nmd": "predicted", "max_af": 0.2} | EST
    assert classify(row, R, have_frequency_data=True).classification == "benign"
