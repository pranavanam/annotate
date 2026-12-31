import copy

import pytest

from varanno.germline.engine import class_for, classify, load_rules

R = load_rules()
AM = "alphamissense_am_pathogenicity"


@pytest.mark.parametrize("pts,want", [(10, "pathogenic"), (25, "pathogenic"), (9, "likely_pathogenic"), (6, "likely_pathogenic"),
                                      (5, "uncertain"), (0, "uncertain"), (-1, "likely_benign"), (-6, "likely_benign"),
                                      (-7, "benign"), (-20, "benign")])
def test_point_ranges_cover_every_integer(pts, want):
    assert class_for(pts, R) == want


# Boundaries from Bergquist et al. 2025, Table 1
@pytest.mark.parametrize("score,code,pts", [(0.990, "PP3", 4), (0.989, "PP3", 3), (0.972, "PP3", 3), (0.971, "PP3", 2),
                                            (0.906, "PP3", 2), (0.905, "PP3", 1), (0.792, "PP3", 1),
                                            (0.169, "BP4", -1), (0.100, "BP4", -1), (0.099, "BP4", -2),
                                            (0.071, "BP4", -2), (0.070, "BP4", -3), (0.001, "BP4", -3)])
def test_alphamissense_calibrated_boundaries(score, code, pts):
    r = classify({AM: score}, R)
    assert [(e.code, e.points) for e in r.evidence] == [(code, pts)]


@pytest.mark.parametrize("score", [0.170, 0.5, 0.791])
def test_indeterminate_scores_give_no_evidence(score):
    assert classify({AM: score}, R).evidence == []


def test_predictor_alone_never_reaches_likely_pathogenic():
    r = classify({AM: 0.999}, R)
    assert (r.points, r.classification) == (4, "uncertain")


def test_no_frequency_data_means_no_pm2():
    assert classify({AM: 0.95}, R, have_frequency_data=False).points == 2
    r = classify({AM: 0.95, "max_af": None}, R, have_frequency_data=True)
    assert r.points == 3 and "PM2_Supporting(+1)" in r.to_dict()["codes"]


def test_ba1_is_standalone_and_beats_a_pathogenic_prediction():
    r = classify({AM: 0.999, "max_af": 0.12}, R, have_frequency_data=True)
    assert r.classification == "benign" and [e.code for e in r.evidence] == ["BA1"]


def test_common_but_below_ba1_gets_no_frequency_evidence_by_default():
    r = classify({"max_af": 0.01}, R, have_frequency_data=True)
    assert r.evidence == [] and r.classification == "uncertain"


def test_gene_override_enables_bs1():
    rules = copy.deepcopy(R)
    rules["genes"] = {"GENE1": {"frequency": {"bs1_min_af": 0.001}}}
    r = classify({"gene": "GENE1", "max_af": 0.002, AM: 0.05}, rules, have_frequency_data=True)
    assert r.to_dict()["codes"] == "BS1(-4),BP4(-3)" and r.classification == "benign"
    assert classify({"gene": "OTHER", "max_af": 0.002}, rules, have_frequency_data=True).evidence == []


def test_broken_interval_table_is_refused(tmp_path):
    rules = copy.deepcopy(R)
    rules["predictors"]["alphamissense"]["intervals"][3]["max"] = 0.6  # leaves a gap
    import yaml
    p = tmp_path / "r.yaml"; p.write_text(yaml.safe_dump(rules))
    with pytest.raises(ValueError, match="contiguous"):
        load_rules(p)


def test_benign_prediction_alone_stays_uncertain_but_counts_with_other_evidence():
    alone = classify({AM: 0.01}, R)
    assert (alone.points, alone.classification) == (-3, "uncertain")
    rules = copy.deepcopy(R)
    rules["genes"] = {"G": {"frequency": {"bs1_min_af": 0.001}}}
    both = classify({"gene": "G", "max_af": 0.002, AM: 0.01}, rules, have_frequency_data=True)
    assert both.classification == "benign"
    rules["predictor_alone_is_uncertain"] = False
    assert classify({AM: 0.01}, rules).classification == "likely_benign"
