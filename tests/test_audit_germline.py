"""Rule fixes from the January 2027 audit of the germline engine."""
from varanno.germline.engine import KnownMissense, classify, load_rules

R = load_rules()


def codes(res):
    return {e.code: e.points for e in res.evidence}


def test_ba1_exception_list_is_the_nine_clingen_variants():
    ex = R["frequency"]["ba1_exceptions"]
    assert len(ex) == 9 and {x["clinvar"] for x in ex} == {1018, 17023, 10, 9, 2551, 2552, 217689, 3830, 1900}


def test_hfe_c282y_is_not_called_benign_by_frequency():
    row = {"csq_gene": "HFE", "csq_hgvs_c": "c.845G>A", "csq_consequence": "missense", "gnomad_af_grpmax": 0.06, "gnomad_filter": "PASS"}
    res = classify(row, R, have_frequency_data=True)
    assert res.classification == "uncertain" and codes(res) == {"BA1_not_applied": 0}
    # the same frequency in any other variant is stand-alone benign
    other = classify(row | {"csq_hgvs_c": "c.846C>T"}, R, have_frequency_data=True)
    assert other.classification == "benign" and "BA1" in codes(other)


def test_ba1_exception_matches_by_clinvar_id_when_the_name_is_missing():
    row = {"clinvar_variation_id": "17023", "csq_consequence": "missense", "gnomad_af_grpmax": 0.08}
    assert "BA1_not_applied" in codes(classify(row, R, have_frequency_data=True))


def test_rarity_does_not_turn_a_benign_prediction_into_likely_benign():
    base = {"csq_consequence": "missense", "alphamissense_am_pathogenicity": 0.03}
    # prediction alone: uncertain (this was already so)
    assert classify(base | {"gnomad_af_grpmax": 0.001}, R, have_frequency_data=True).classification == "uncertain"
    # the same prediction in a rarer variant must not be MORE benign
    rare = classify(base | {"gnomad_af_grpmax": 0.00001}, R, have_frequency_data=True)
    assert codes(rare) == {"PM2_Supporting": 1, "BP4": -3} and rare.classification == "uncertain"
    absent = classify(base, R, have_frequency_data=True)
    assert absent.classification == "uncertain"


def test_bp4_with_bp7_is_still_likely_benign():
    row = {"csq_consequence": "synonymous", "openspliceai_ds_max": 0.01, "gnomad_af_grpmax": 0.001}
    res = classify(row, R, have_frequency_data=True)
    assert codes(res) == {"BP4": -1, "BP7": -1} and res.classification == "likely_benign"


def test_pp3_and_pm1_together_stop_at_strong():
    known = KnownMissense([{"gene": "G", "protein_pos": p, "aa_change": f"A{p}V", "chrom": "1", "pos": 100 + p, "ref": "C", "alt": "T",
                            "record": f"VCV{p}", "stars": 2, "strength": "pathogenic"} for p in (46, 47, 48, 52, 53)])
    row = {"chrom": "1", "pos": 150, "ref": "C", "alt": "T", "csq_gene": "G", "csq_consequence": "missense", "csq_protein_pos": 50,
           "csq_aa_change": "A50V", "alphamissense_am_pathogenicity": 0.995}
    res = classify(row, R, known=known)
    assert codes(res) == {"PP3": 4, "PM1_not_counted": 0} and res.points == 4 and res.classification == "uncertain"
    # a weaker prediction leaves room for part of PM1
    res = classify(row | {"alphamissense_am_pathogenicity": 0.98}, R, known=known)
    assert codes(res) == {"PP3": 3, "PM1_Supporting": 1}
    res = classify(row | {"alphamissense_am_pathogenicity": 0.80}, R, known=known)
    assert codes(res) == {"PP3": 1, "PM1": 2}


def test_absence_outside_coding_sequence_is_not_evidence_with_exome_frequency_data():
    deep = {"csq_consequence": "intron", "csq_intron_offset": 300}
    assert classify(deep, R, have_frequency_data=True).evidence == []
    assert "PM2_Supporting" in codes(classify({"csq_consequence": "missense"}, R, have_frequency_data=True))
    assert "PM2_Supporting" in codes(classify({"csq_consequence": "splice_donor"}, R, have_frequency_data=True))
    # found and rare is evidence wherever it is
    assert "PM2_Supporting" in codes(classify(deep | {"gnomad_af_grpmax": 1e-6}, R, have_frequency_data=True))


def test_failed_gnomad_site_gives_no_rarity_evidence():
    row = {"csq_consequence": "missense", "gnomad_af_grpmax": 1e-6, "gnomad_filter": "AS_VQSR"}
    res = classify(row, R, have_frequency_data=True)
    assert codes(res) == {"frequency_not_used": 0}


def test_no_rarity_evidence_on_a_chromosome_whose_frequency_data_is_not_loaded(tmp_path):
    from pathlib import Path

    import pyarrow.parquet as pq

    from varanno.annotate import annotate
    from varanno.bundle import frequency_chromosomes
    from varanno.germline.run import classify_file
    from varanno.ingest import clinvar, gnomad

    data = Path(__file__).parent / "data"
    b = tmp_path / "bundles"
    clinvar.ingest(data / "clinvar_mini.vcf", b)
    gnomad.ingest(data / "gnomad_mini.vcf.gz", b, "vtest", part="chr1")     # holds chromosomes 1 and 7 only
    assert frequency_chromosomes(b) == {"1", "7"}
    out = tmp_path / "o.parquet"
    annotate(data / "sample.vcf", b, out)
    summary = classify_file(out, out, bundle_root=b)
    assert summary["frequency_chromosomes"] == ["1", "7"]
    rows = {r["input_id"]: r for r in pq.read_table(out).to_pylist()}
    assert rows["chr1:1000:G>A"]["germline_codes"] == "PM2_Supporting(+1)"
    assert rows["chr2:42:C>G"]["germline_codes"] == ""      # chromosome 2 was never loaded: not "absent"


def test_two_predictors_never_give_the_same_criterion_twice():
    """A variant that is intronic on MANE Select can carry a missense
    predictor's score from another transcript. With a splice score as well it
    got BP4 twice (seen in the hold-out re-run, January 2027)."""
    from varanno.germline.engine import classify, load_rules
    R = load_rules()
    row = {"csq_gene": "G", "csq_consequence": "intron", "csq_intron_offset": 30, "alphamissense_am_pathogenicity": 0.03,
           "openspliceai_ds_max": 0.01, "gnomad_af_grpmax": 0.0001}
    codes = [e.code for e in classify(row, R, have_frequency_data=True).evidence]
    assert codes.count("BP4") == 1
    row |= {"alphamissense_am_pathogenicity": 0.999, "openspliceai_ds_max": 0.9}
    codes = [e.code for e in classify(row, R, have_frequency_data=True).evidence]
    assert codes.count("PP3") == 1 and "BP4" not in codes
