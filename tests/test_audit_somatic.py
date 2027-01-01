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


def _civic(profile, **kw):
    from varanno.ingest.civic import parse_profile
    return {"record": "EID1", "kind": "evidence", "profile": profile, "evidence_type": "PREDICTIVE", "level": "A",
            "direction": "SUPPORTS", "significance": "SENSITIVITYRESPONSE", "rating": 4, "disease": "Lung Cancer", "doid": None,
            "therapies": "Drug", "amp_level": None, "link": None} | parse_profile(profile) | kw


def test_profiles_the_matcher_could_not_read_before():
    from varanno.ingest.civic import parse_profile, short_protein_name
    from varanno.somatic.engine import matches
    assert parse_profile("TERT C228T")["match_type"] == "hgvs_c" and parse_profile("TERT C228T")["aa_change"] == "c.-124C>T"
    assert parse_profile("TERT Promoter Mutation")["match_type"] == "promoter"
    assert parse_profile("MGMT Promoter Methylation")["match_type"] == "other"
    assert parse_profile("MET Exon 14 Skipping Mutation") | {"gene": None} == {"gene": None, "match_type": "exon_skipping", "aa_change": None, "codons": None, "exon": 14}
    assert parse_profile("VHL Splice Site (c.340+1G>A)")["aa_change"] == "c.340+1G>A"
    assert parse_profile("FLCN c.1285dupC")["aa_change"] == "c.1285dup"
    assert parse_profile("ERBB2 Y772_A775DUP")["aa_change"] == "Y772_A775DUP"
    assert parse_profile("EGFR A763_Y764insFQEA")["aa_change"] == "A763_Y764INSFQEA"
    assert parse_profile("BRAF V600E")["match_type"] == "aa_sub"                    # unchanged
    assert short_protein_name("p.Glu746_Ala750del") == "E746_A750DEL"
    assert short_protein_name("p.Tyr772_Ala775dup") == "Y772_A775DUP"

    kb = Knowledge([_civic("TERT C228T"), _civic("TERT Promoter Mutation"), _civic("MET Exon 14 Skipping Mutation"),
                    _civic("EGFR E746_A750del"), _civic("MET Splice Site (c.3028+1G>T)")], [])
    hit = lambda row: sorted((r["profile"], how) for r, how in matches(row, kb, R))
    assert hit({"csq_gene": "TERT", "csq_consequence": "upstream", "csq_hgvs_c": "c.-124C>T"}) == [
        ("TERT C228T", "exact"), ("TERT Promoter Mutation", "category")]
    assert hit({"csq_gene": "TERT", "csq_consequence": "upstream", "csq_hgvs_c": "c.-300C>T"}) == [("TERT Promoter Mutation", "category")]
    assert hit({"csq_gene": "TERT", "csq_consequence": "missense", "csq_aa_change": "C228T"}) == []   # not a protein change
    assert hit({"csq_gene": "MET", "csq_consequence": "splice_donor", "csq_exon": "14/21", "csq_hgvs_c": "c.3028+1G>T", "csq_lof_type": "splice"}) == [
        ("MET Exon 14 Skipping Mutation", "category"), ("MET Splice Site (c.3028+1G>T)", "exact")]
    assert hit({"csq_gene": "MET", "csq_consequence": "splice_donor", "csq_exon": "13/21", "csq_hgvs_c": "c.2942+1G>T"}) == []
    assert hit({"csq_gene": "EGFR", "csq_consequence": "inframe_deletion", "csq_hgvs_p": "p.Glu746_Ala750del"}) == [("EGFR E746_A750del", "exact")]
    assert hit({"csq_gene": "EGFR", "csq_consequence": "inframe_deletion", "csq_hgvs_p": "p.Leu747_Thr751del"}) == []


def test_a_promoter_variant_gets_no_evidence_from_its_position_alone():
    row = {"csq_gene": "TERT", "csq_consequence": "upstream", "generoles_oncogene": True}
    assert oncogenicity(row, EMPTY, R, G).evidence == []
    from varanno.germline.engine import classify
    res = classify(row | {"clingen_hi_score": 3, "gencc_best_classification": "Definitive"}, G, have_frequency_data=True)
    assert res.classification == "uncertain" and not [e for e in res.evidence if e.points]


def test_a_trial_for_every_change_but_this_one_is_not_a_match():
    """'Any KRAS mutation other than G12C' was read as asking for G12C."""
    from varanno.evidence.mentions import read_sentence, target
    kras = target("KRAS", hgvs_p="p.Gly12Cys", aa_change="G12C", exon=2, consequence="missense", aliases={})
    for s in ("Any KRAS mutation other than G12C.", "KRAS mutations except for G12C are allowed.", "KRAS mutation, but not G12C."):
        assert read_sentence(s, kras).negated, s
    for s in ("Documented KRAS G12C mutation.", "KRAS G12C mutation, not previously treated.", "KRAS mutation (G12C, G12D or G12V)."):
        assert not read_sentence(s, kras).negated, s
