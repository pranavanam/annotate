"""Defaults set from published consensus guidance (rules 0.12): each is a
switch in the rules file, and each test shows the switch restores the rule
before it."""
import copy

from varanno.germline.engine import classify, frequency_evidence, load_rules, lof_evidence

R = load_rules()
STOP = {"csq_consequence": "stop_gained", "csq_lof_type": "stop_gained", "csq_nmd": "predicted", "csq_frac_lost": 0.6, "csq_gene": "G"}


def codes(ev):
    return [e.code for e in ev]


def test_ba1_reads_the_filtering_frequency_not_the_raw_one():
    # 6% among 40 alleles: the cautious estimate stays far below 5%
    row = {"gnomad_af_grpmax": 0.06, "gnomad_faf95_max": 0.012, "gnomad_filter": "PASS"}
    ev = frequency_evidence(0.06, None, R, True, row)
    assert codes(ev) == ["BA1_not_reached"] and ev[0].points == 0
    row["gnomad_faf95_max"] = 0.055
    assert codes(frequency_evidence(0.06, None, R, True, row)) == ["BA1"]


def test_ba1_founder_population_alone_does_not_count():
    # common only among Ashkenazi or Finnish people: gnomAD gives no filtering frequency for those groups
    row = {"gnomad_af_asj": 0.07, "gnomad_af_grpmax": 0.001, "gnomad_faf95_max": 0.0008, "gnomad_filter": "PASS", "patient_population_af": 0.07}
    ev = frequency_evidence(0.07, None, R, True, row, where="the patient's population")
    assert codes(ev) == ["BA1_not_reached"]
    old = copy.deepcopy(R)
    old["frequency"]["benign_frequency"] = "af"
    assert codes(frequency_evidence(0.07, None, old, True, row, where="the patient's population")) == ["BA1"]


def test_ba1_from_exomes_and_genomes_together():
    row = {"gnomad_faf95_max": None, "gnomad_joint_af_max": 0.08, "gnomad_joint_faf95_max": 0.074}
    assert codes(frequency_evidence(0.08, None, R, True, row, where="gnomAD exomes and genomes together")) == ["BA1"]


def test_ba1_without_the_estimate_needs_two_thousand_alleles():
    few = {"gnomad_af_grpmax": 0.2, "gnomad_grpmax": "eas", "gnomad_an_eas": 40}
    assert codes(frequency_evidence(0.2, None, R, True, few)) == ["BA1_not_reached"]
    many = few | {"gnomad_an_eas": 40000}
    assert codes(frequency_evidence(0.2, None, R, True, many)) == ["BA1"]
    # a hand-made row with only a frequency is judged on it, as before
    assert codes(frequency_evidence(0.2, None, R, True, {})) == ["BA1"]


def test_rare_variant_still_gets_pm2_and_exceptions_still_hold():
    assert codes(frequency_evidence(0.00001, None, R, True, {"gnomad_faf95_max": 0.0})) == ["PM2_Supporting"]
    hfe = {"csq_gene": "HFE", "csq_hgvs_c": "c.845G>A", "gnomad_faf95_max": 0.06}
    assert codes(frequency_evidence(0.064, "HFE", R, True, hfe)) == ["BA1_not_applied"]


def lof(validity, path=0, reported=0, total=0, places=0, single=False, **more):
    return STOP | {"gencc_best_classification": validity, "lofcounts_pathogenic_lof": path, "lofcounts_reported_lof": reported,
                   "lofcounts_pathogenic_all": total, "lofcounts_lof_locations": places, "lofcounts_single_exon": single} | more


def test_pvs1_full_strength_needs_the_clingen_mechanism_test():
    ev = lof_evidence(lof("Definitive", path=12, reported=30, total=60, places=9), R)
    assert codes(ev) == ["PVS1"] and ev[0].points == 8 and "12 loss-of-function variants" in ev[0].detail


def test_pvs1_not_applied_when_no_loss_of_function_variant_is_known():
    # the gene-disease link is definitive, but nothing shows that loss of function is how the disease arises
    assert lof_evidence(lof("Definitive"), R) == []
    assert lof_evidence(lof("Definitive", path=1, reported=1, total=40, places=1), R) == []


def test_pvs1_lowered_two_levels_with_partial_evidence():
    ev = lof_evidence(lof("Moderate", path=5, reported=6, total=10, places=4), R)
    assert codes(ev) == ["PVS1_Moderate"] and ev[0].points == 2
    # strong validity, but loss-of-function variants are under 10% of the pathogenic ones (a missense disease)
    ev = lof_evidence(lof("Strong", path=4, reported=4, total=80, places=3), R)
    assert codes(ev) == ["PVS1_Moderate"]
    # all known ones in a single exon of a gene with several
    assert lof_evidence(lof("Definitive", path=5, reported=5, total=10, places=1), R) == []
    assert codes(lof_evidence(lof("Definitive", path=5, reported=5, total=10, places=1, single=True), R)) == ["PVS1"]


def test_clingen_haploinsufficiency_still_decides_first():
    ev = lof_evidence(lof(None, clingen_hi_score=3), R)
    assert codes(ev) == ["PVS1"] and "ClinGen haploinsufficiency established" in ev[0].detail


def test_mechanism_switch_restores_the_older_rule():
    old = copy.deepcopy(R)
    old["lof"]["mechanism"] = "gencc_only"
    assert codes(lof_evidence(lof("Definitive"), old)) == ["PVS1"]
    # counts not loaded at all: the older rule, and the reason says the number was not checked
    ev = lof_evidence(STOP | {"gencc_best_classification": "Strong"}, R)
    assert codes(ev) == ["PVS1"] and "not loaded" in ev[0].detail


def test_stop_in_gene_without_known_lof_is_no_longer_likely_pathogenic():
    row = lof("Definitive", gnomad_af_grpmax=0.00001, gnomad_faf95_max=0.0)
    assert classify(row, R, have_frequency_data=True).classification == "uncertain"


# --- tumour tiers -------------------------------------------------------------
from varanno.germline.engine import load_rules as _grules
from varanno.ingest.civic import parse_profile
from varanno.somatic.engine import Knowledge, load_rules as somatic_rules, oncogenicity, tier

S0, G = somatic_rules(), _grules()
# the strict reading of gene-wide evidence is a switch; the tests below turn it on
S = copy.deepcopy(S0)
S["tiers"]["category_needs_oncogenic"] = True


def _ev(profile, level="B", disease="Colorectal Cancer", record="EID3", **kw):
    p = parse_profile(profile)
    return {"record": record, "kind": "evidence", "gene": p["gene"], "profile": profile, "match_type": p["match_type"],
            "aa_change": p["aa_change"], "codons": p["codons"], "exon": p["exon"], "evidence_type": "PREDICTIVE", "level": level,
            "direction": "SUPPORTS", "significance": "RESISTANCE", "rating": 4, "origin": "SOMATIC",
            "disease": disease, "doid": None, "therapies": "Cetuximab", "amp_level": None, "citation": None, "link": None} | kw


KB = Knowledge([_ev("KRAS Mutation"), _ev("KRAS A146T", level="C", record="EID9")], [])
NOVEL = {"chrom": "12", "pos": 25245300, "ref": "C", "alt": "A", "csq_gene": "KRAS", "csq_consequence": "missense",
         "csq_aa_change": "Q22K", "csq_protein_pos": 22, "generoles_oncogene": True}


def test_gene_wide_evidence_is_held_back_while_oncogenicity_is_uncertain():
    o = oncogenicity(NOVEL, KB, S, G)
    assert o.classification == "uncertain"
    t = tier(NOVEL, KB, S, o, "colorectal cancer")
    assert t.tier == "III" and "would give Tier I-B" in t.basis and "EID3" in t.basis
    assert t.records and t.records[0]["held"] is True


def test_gene_wide_evidence_applies_once_an_expert_classification_exists():
    o = oncogenicity(NOVEL, KB, S, G)
    t = tier(NOVEL, KB, S, o, "colorectal cancer", established="the variant is classified oncogenic by ClinVar VCV1 (somatic classification)")
    assert t.tier == "I-B" and "applied because the variant is classified oncogenic" in t.basis


def test_default_still_applies_gene_wide_evidence_to_any_protein_change():
    # left for the molecular pathologist: the guidance does not say it outright and the measured cost is large
    assert S0["tiers"]["category_needs_oncogenic"] is False
    assert tier(NOVEL, KB, S0, oncogenicity(NOVEL, KB, S0, G), "colorectal cancer").tier == "I-B"


def test_case_report_evidence_is_amp_level_d():
    row = NOVEL | {"csq_aa_change": "A146T", "csq_protein_pos": 146}
    # evidence naming the exact variant always counts; a case report gives II-D, in the same tumour type or another
    assert tier(row, KB, S, oncogenicity(row, KB, S, G), "colorectal cancer").tier == "II-D"
    old = copy.deepcopy(S)
    old["tiers"]["same_tumour"]["C"] = "II-C"
    assert tier(row, KB, old, oncogenicity(row, KB, S, G), "colorectal cancer").tier == "II-C"


# --- report: findings whose call is in doubt ---------------------------------
import pyarrow as pa
import pyarrow.parquet as pq

from varanno import report


def _table(tmp_path, **more):
    n = 3
    cols = {"chrom": ["1", "2", "3"], "pos": [100, 200, 300], "ref": ["A"] * n, "alt": ["T"] * n, "csq_gene": ["G1", "G2", "G3"],
            "reported_class": ["pathogenic", "likely_pathogenic", "likely_pathogenic"], "germline_class": ["uncertain"] * n,
            "germline_points": [0] * n, "germline_evidence": ["[]"] * n, "reported_basis": ["ClinVar VCV1 (2 stars)"] * n,
            "gnomad_filter": ["PASS", "AS_VQSR", None], "in_segmental_duplication": [False, False, True]} | more
    f = tmp_path / "run.parquet"
    pq.write_table(pa.table(cols), f)
    return f


def test_finding_at_a_site_the_population_data_failed_moves_to_the_confirmation_section(tmp_path):
    rep = report.build(_table(tmp_path))
    by_title = {s["title"]: [v["gene"] for v in s["variants"]] for s in rep["sections"]}
    assert by_title["Pathogenic and likely pathogenic variants"] == ["G1", "G3"]
    assert by_title[report.CONFIRM_TITLE] == ["G2"]
    assert rep["counts"]["pathogenic_or_likely"] == 2 and rep["counts"]["pathogenic_or_likely_to_confirm_first"] == 1
    page = report.to_html(rep)
    assert "confirm by a second method" in page and "orthogonal confirmation" in page


def test_confirmation_reasons_are_a_setting(tmp_path, monkeypatch):
    monkeypatch.setattr(report, "_confirm_reasons", lambda: ["gnomad_failed_site", "segmental_duplication"])
    rep = report.build(_table(tmp_path))
    assert [v["gene"] for s in rep["sections"] if s["title"] == report.CONFIRM_TITLE for v in s["variants"]] == ["G2", "G3"]
    monkeypatch.setattr(report, "_confirm_reasons", lambda: [])
    rep = report.build(_table(tmp_path))
    assert rep["counts"]["pathogenic_or_likely"] == 3 and all(s["title"] != report.CONFIRM_TITLE for s in rep["sections"])


# --- counting known loss-of-function variants per gene ------------------------
from types import SimpleNamespace


def test_lof_counts_per_gene_from_clinvar(tmp_path):
    from varanno.somatic.knowledge import build_lof_counts
    rows = [  # pos, clnsig, stars
        (10, "Pathogenic", 2), (20, "Pathogenic/Likely_pathogenic", 1), (30, "Likely_pathogenic", 1), (40, "Pathogenic", 1),
        (50, "Pathogenic", 0), (60, "Benign", 2), (70, "Uncertain_significance", 1)]
    src = tmp_path / "clinvar.parquet"
    pq.write_table(pa.table({"chrom": ["1"] * 7, "pos": [r[0] for r in rows], "ref": ["A"] * 7, "alt": ["T"] * 7,
                             "clnsig": [r[1] for r in rows], "stars": pa.array([r[2] for r in rows], pa.int8())}), src)
    # positions 10, 20, 30 are stops in exons 1, 2, 2; 40 is a missense change
    what = {10: ("stop_gained", "1/3"), 20: ("stop_gained", "2/3"), 30: ("stop_gained", "2/3"), 40: (None, "3/3"), 50: ("stop_gained", "3/3")}

    class GM:
        by_chrom = {"1": [SimpleNamespace(gene="G", exons=[(1, 5), (8, 25), (28, 60)])]}

        def annotate(self, c, p, r, a):
            return SimpleNamespace(gene="G", lof_type=what[p][0], exon=what[p][1], intron_offset=None)

    m = build_lof_counts(tmp_path / "b", "t", gm=GM(), clinvar_parquet=src)
    got = pq.read_table(tmp_path / "b" / "lofcounts" / "t" / "data.parquet").to_pylist()
    # the zero-star record, the benign and the uncertain one are not counted; likely pathogenic counts as reported, not as pathogenic
    assert got == [{"gene": "G", "pathogenic_lof": 2, "reported_lof": 3, "pathogenic_all": 4, "lof_locations": 2, "single_exon": False}]
    assert m["key"] == "gene" and m["commercial_use"] == "yes"
