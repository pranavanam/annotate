"""Rule fixes from the January 2027 audit of the somatic engine."""
from varanno.germline.engine import load_rules as germline_rules
from varanno.somatic.engine import Knowledge, load_rules, oncogenicity

R, G = load_rules(), germline_rules()
EMPTY = Knowledge([], [])


def codes(row, kb=EMPTY, **kw):
    return {e.code: e.points for e in oncogenicity(row, kb, R, G, **kw).evidence}


def test_stop_loss_counts_only_in_a_tumour_suppressor():
    row = {"csq_gene": "G", "csq_consequence": "stop_lost"}
    assert "OM2" not in codes(row | {"generoles_oncogene": True})
    assert codes(row | {"generoles_tsg": True}) == {"OM2": 2}
    # an in-frame deletion counts in either kind of cancer gene
    assert codes({"csq_gene": "G", "csq_consequence": "inframe_deletion", "generoles_oncogene": True}) == {"OM2": 2}


def test_a_silent_variant_needs_a_splice_prediction_to_be_benign_evidence():
    row = {"csq_gene": "G", "csq_consequence": "synonymous"}
    res = oncogenicity(row, EMPTY, R, G)
    assert res.evidence == [] and res.classification == "uncertain"        # silent alone: no SBP2, so no Tier IV by default
    assert codes(row | {"openspliceai_ds_max": 0.02}) == {"SBP2": -1}
    assert codes(row | {"openspliceai_ds_max": 0.60}) == {}
    # silent on MANE Select but coding in another transcript: no benign evidence
    assert codes(row | {"openspliceai_ds_max": 0.02, "csq_other_coding": True}) == {}


def test_absence_is_evidence_only_where_the_frequency_data_looks():
    assert codes({"csq_consequence": "missense"}, have_frequency_data=True) == {"OP4": 1}
    assert codes({"csq_consequence": "intron"}, have_frequency_data=True) == {}
    assert codes({"csq_consequence": "intron", "gnomad_af_grpmax": 1e-7}, have_frequency_data=True) == {"OP4": 1}


def test_failed_population_site_gives_no_frequency_evidence():
    row = {"csq_consequence": "missense", "gnomad_af_grpmax": 0.2, "gnomad_filter": "AS_VQSR"}
    res = oncogenicity(row, EMPTY, R, G, have_frequency_data=True)
    assert {e.code for e in res.evidence} == {"frequency_not_used"} and res.classification == "uncertain"
    assert oncogenicity(row | {"gnomad_filter": "PASS"}, EMPTY, R, G, have_frequency_data=True).classification == "benign"


def test_benchmark_mode_leaves_out_civic_records_of_the_same_change():
    known = [{"gene": "BRAF", "protein_pos": 600, "aa_change": "V600E", "consequence": "missense", "chrom": None, "pos": None, "ref": None,
              "alt": None, "source": "civic", "record": "AID7", "strength": "oncogenic"}]
    kb = Knowledge([], known)
    row = {"chrom": "7", "pos": 140753336, "ref": "A", "alt": "T", "csq_gene": "BRAF", "csq_consequence": "missense", "csq_protein_pos": 600, "csq_aa_change": "V600E"}
    assert codes(row, kb) == {"OS1": 4}                                   # production: the standard allows it
    assert codes(row, kb, leave_out_same_change=True) == {}              # benchmark: the variant's own record must not score it
    # a different change at the residue is another variant and still counts
    assert codes(row | {"csq_aa_change": "V600K"}, kb, leave_out_same_change=True) == {"OM4": 2}
