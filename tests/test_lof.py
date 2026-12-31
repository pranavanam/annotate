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


def test_presumed_mechanism_strength_follows_the_rule_setting():
    row = {"csq_lof_type": "nonsense", "csq_nmd": "predicted"} | PRES
    assert "presumed" in lof_evidence(row, R)[0].detail
    r = copy.deepcopy(R)
    r["lof"]["presumed_strength_drop"] = 0
    assert [(e.code, e.points) for e in lof_evidence(row, r)] == [("PVS1", 8)]
    r["lof"]["presumed_strength_drop"] = 1
    assert [(e.code, e.points) for e in lof_evidence(row, r)] == [("PVS1_Strong", 4)]
    small = {"csq_lof_type": "nonsense", "csq_nmd": "escape", "csq_frac_lost": 0.05} | PRES
    assert [(e.code, e.points) for e in lof_evidence(small, r)] == [("PVS1_Supporting", 1)]
    assert lof_evidence({"csq_lof_type": "start_loss"} | PRES, r) == []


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
    # with the cautious setting, a gene where loss of function is only presumed stays uncertain
    r2 = copy.deepcopy(R)
    r2["lof"]["presumed_strength_drop"] = 1
    r = classify({"csq_gene": "G", "csq_lof_type": "frameshift", "csq_nmd": "predicted"} | PRES, r2, have_frequency_data=True)
    assert r.classification == "uncertain" and r.points == 5


def test_common_truncating_variant_is_benign():
    row = {"csq_gene": "G", "csq_lof_type": "nonsense", "csq_nmd": "predicted", "max_af": 0.2} | EST
    assert classify(row, R, have_frequency_data=True).classification == "benign"


def test_ps1_and_pm5_never_use_the_variants_own_record():
    from varanno.germline.engine import KnownMissense
    k = KnownMissense([{"gene": "G", "protein_pos": 50, "aa_change": "R50W", "chrom": "1", "pos": 100, "ref": "C", "alt": "T",
                        "record": "VCV1", "stars": 2, "strength": "pathogenic"},
                       {"gene": "G", "protein_pos": 70, "aa_change": "A70T", "chrom": "1", "pos": 160, "ref": "G", "alt": "A",
                        "record": "VCV2", "stars": 1, "strength": "likely_pathogenic"}])
    base = {"csq_gene": "G", "csq_consequence": "missense", "chrom": "1"}
    own = base | {"pos": 100, "ref": "C", "alt": "T", "csq_aa_change": "R50W", "csq_protein_pos": 50}
    assert classify(own, R, known=k).evidence == []
    same_aa = base | {"pos": 100, "ref": "CG", "alt": "TA", "csq_aa_change": "R50W", "csq_protein_pos": 50}
    assert [(e.code, e.points) for e in classify(same_aa, R, known=k).evidence] == [("PS1", 4)]
    neighbour = base | {"pos": 101, "ref": "G", "alt": "A", "csq_aa_change": "R50Q", "csq_protein_pos": 50}
    assert [(e.code, e.points) for e in classify(neighbour, R, known=k).evidence] == [("PM5", 2)]
    weaker = base | {"pos": 161, "ref": "C", "alt": "T", "csq_aa_change": "A70V", "csq_protein_pos": 70}
    assert [(e.code, e.points) for e in classify(weaker, R, known=k).evidence] == [("PM5_Supporting", 1)]
    assert classify(neighbour, R).evidence == []          # no table loaded, no evidence


def test_pm1_hotspot_counts_neighbouring_pathogenic_residues_and_respects_benign_ones():
    from varanno.germline.engine import KnownMissense, hotspot_evidence
    k = lambda pos: {"gene": "G", "protein_pos": pos, "aa_change": f"A{pos}V", "chrom": "1", "pos": pos, "ref": "C", "alt": "T",
                     "record": f"VCV{pos}", "stars": 2, "strength": "pathogenic"}
    row = {"csq_gene": "G", "csq_consequence": "missense", "csq_protein_pos": 100, "csq_aa_change": "A100V"}
    code = lambda known, r=row: [(e.code, e.points) for e in hotspot_evidence(r, R, known)]
    assert code(KnownMissense([k(p) for p in (95, 97, 103, 108)])) == [("PM1", 2)]
    assert code(KnownMissense([k(p) for p in (95, 103)])) == [("PM1_Supporting", 1)]
    assert code(KnownMissense([k(95)])) == []
    # the variant's own residue belongs to PS1/PM5, and residues beyond the window do not count
    assert code(KnownMissense([k(100), k(100), k(109), k(91), k(95)])) == []
    # a benign missense change in the window switches the criterion off
    assert code(KnownMissense([k(p) for p in (95, 97, 103, 108)], [{"gene": "G", "protein_pos": 99}])) == []
    assert code(KnownMissense([k(p) for p in (95, 97, 103, 108)], [{"gene": "G", "protein_pos": 150}])) == [("PM1", 2)]
    assert code(KnownMissense([k(p) for p in (95, 97, 103, 108)]), row | {"csq_consequence": "synonymous"}) == []
    assert code(None) == []
