"""Sample-aware runs: genotypes from the VCF, matched normal, patient ancestry."""
from pathlib import Path

import pyarrow.parquet as pq
import pytest

from varanno.germline.engine import classify, load_rules
from varanno.ingest import clinvar
from varanno.pipeline import run
from varanno.somatic.engine import load_rules as somatic_rules, origin
from varanno.vcf import _call, read_vcf_calls, sample_names

DATA = Path(__file__).parent / "data"
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def test_call_reads_genotype_depth_and_fraction():
    fmt = ["GT", "AD", "DP"]
    assert _call(fmt, "0/1:12,8:20", 1) == {"gt": "het", "dp": 20, "alt_reads": 8, "vaf": 0.4}
    assert _call(fmt, "1/1:0,30:30", 1)["gt"] == "hom"
    assert _call(fmt, "1:0,30:30", 1)["gt"] == "hemi"
    assert _call(fmt, "0/0:25,0:25", 1) == {"gt": "ref", "dp": 25, "alt_reads": 0, "vaf": 0.0}
    # two alternate alleles: each reads its own count
    assert _call(fmt, "1/2:0,6,14:20", 2) == {"gt": "het", "dp": 20, "alt_reads": 14, "vaf": 0.7}
    assert _call(fmt, "1/2:0,6,14:20", 1)["alt_reads"] == 6
    assert _call(fmt, "0/2:5,0,5:10", 1)["gt"] == "other_allele"
    # Mutect2 style: fraction given directly; missing call stays empty
    assert _call(["GT", "AF", "DP"], "0/1:0.07:150", 1) == {"gt": "het", "dp": 150, "alt_reads": None, "vaf": 0.07}
    assert _call(fmt, "./.:.:.", 1) == {"gt": None, "dp": None, "alt_reads": None, "vaf": None}


def _vcf(tmp_path, samples, lines):
    f = tmp_path / "s.vcf"
    f.write_text(HEAD + "\t".join(samples) + "\n" + "".join("\t".join(x) + "\n" for x in lines))
    return f


def test_sample_names_and_unknown_sample(tmp_path):
    f = _vcf(tmp_path, ["T1", "N1"], [("chr1", "1000", ".", "G", "A", ".", ".", ".", "GT:AD", "0/1:10,10", "0/0:20,0")])
    assert sample_names(f) == ["T1", "N1"]
    with pytest.raises(ValueError, match="not in the VCF"):
        list(read_vcf_calls(f, ["nobody"]))


def test_origin_from_the_matched_normal():
    R = somatic_rules()
    assert origin({"tumour_vaf": 0.4}, R) == ("undetermined", "no matched normal")
    assert origin({"normal_dp": 40, "normal_vaf": 0.48, "normal_alt_reads": 19}, R)[0] == "germline"
    assert origin({"normal_dp": 40, "normal_vaf": 0.0, "normal_alt_reads": 0}, R)[0] == "somatic"
    assert origin({"normal_dp": 100, "normal_vaf": 0.01, "normal_alt_reads": 1}, R)[0] == "somatic"
    assert origin({"normal_dp": 6, "normal_vaf": 0.0, "normal_alt_reads": 0}, R)[0] == "undetermined"       # too shallow to say
    assert origin({"normal_dp": 100, "normal_vaf": 0.08, "normal_alt_reads": 8}, R)[0] == "undetermined"    # low-level in the normal
    assert origin({"normal_dp": None, "normal_vaf": None}, R)[0] == "undetermined"


def test_tumour_normal_run_routes_each_variant(tmp_path):
    clinvar.ingest(DATA / "clinvar_mini.vcf", tmp_path / "bundles")
    f = _vcf(tmp_path, ["T1", "N1"], [
        ("chr1", "1000", ".", "G", "A", ".", ".", ".", "GT:AD:DP", "0/1:30,28:58", "0/1:22,20:42"),   # inherited
        ("chr7", "3000", ".", "A", "T", ".", ".", ".", "GT:AD:DP", "0/1:80,20:100", "0/0:50,0:50"),   # acquired
        ("chr2", "42", ".", "C", "G", ".", ".", ".", "GT:AD:DP", "0/0:60,0:60", "0/0:40,0:40"),       # carried by neither
    ])
    out = tmp_path / "r.parquet"
    s = run(f, out, tmp_path / "bundles", tumour="T1", normal="N1")
    assert s["mode"] == "tumour" and s["annotation"]["variants_not_carried_by_the_samples"] == 1
    rows = {r["input_id"]: r for r in pq.read_table(out).to_pylist()}
    assert len(rows) == 2
    a, b = rows["chr1:1000:G>A"], rows["chr7:3000:A>T"]
    assert (a["origin"], a["report_as"], a["normal_gt"]) == ("germline", "germline", "het")
    assert (b["origin"], b["report_as"]) == ("somatic", "somatic") and abs(b["tumour_vaf"] - 0.2) < 1e-6
    assert "germline_class" in a and "oncogenicity_class" in b and b["clinvar_oncogenicity"] == "Oncogenic"
    # tumour only: nothing is concluded about origin
    s = run(f, out, tmp_path / "bundles", tumour="T1")
    assert {r["origin"] for r in pq.read_table(out).to_pylist()} == {"undetermined"}
    with pytest.raises(ValueError, match="several samples"):
        run(f, out, tmp_path / "bundles")
    with pytest.raises(ValueError, match="needs a tumour"):
        run(f, out, tmp_path / "bundles", normal="N1")


def test_germline_run_keeps_only_carried_variants_and_zygosity(tmp_path):
    clinvar.ingest(DATA / "clinvar_mini.vcf", tmp_path / "bundles")
    f = _vcf(tmp_path, ["P1"], [
        ("chr1", "1000", ".", "G", "A,T", ".", ".", ".", "GT:AD:DP", "1/1:0,31,0:31"),
        ("chr2", "42", ".", "C", "G", ".", ".", ".", "GT:AD:DP", "0/0:30,0:30"),
    ])
    out = tmp_path / "g.parquet"
    s = run(f, out, tmp_path / "bundles", ancestry="sas")
    rows = pq.read_table(out).to_pylist()
    assert s["mode"] == "germline" and [r["input_id"] for r in rows] == ["chr1:1000:G>A"]
    assert rows[0]["sample_gt"] == "hom" and rows[0]["patient_population"] == "sas" and "report_as" not in rows[0]
    # a VCF without sample columns still runs
    assert run(DATA / "sample.vcf", out, tmp_path / "bundles")["annotation"]["variants"] == 6


def test_patient_population_frequency_can_only_raise_the_frequency_used():
    R = load_rules()
    codes = lambda row: [e.code for e in classify(row, R, have_frequency_data=True).evidence]
    rare = {"gnomad_af_grpmax": 0.00002}
    assert codes(rare) == ["PM2_Supporting"]
    assert codes(rare | {"patient_population_af": 0.06}) == ["BA1"]          # common in the patient's own group
    assert codes(rare | {"patient_population_af": 0.002}) == []              # too frequent there for PM2
    assert codes({"gnomad_af_grpmax": 0.08, "patient_population_af": 0.0}) == ["BA1"]   # common elsewhere still counts
    import copy
    r2 = copy.deepcopy(R); r2["frequency"]["patient_population"] = "report_only"
    assert [e.code for e in classify(rare | {"patient_population_af": 0.06}, r2, have_frequency_data=True).evidence] == ["PM2_Supporting"]
    from varanno.germline.run import classify_file
    with pytest.raises(ValueError, match="ancestry must be one of"):
        classify_file("x", "y", ancestry="martian")


def test_reported_class_prefers_expert_curation_and_keeps_the_computed_one(tmp_path):
    from varanno.pipeline import known_germline, known_somatic
    from varanno.somatic.engine import Knowledge
    assert known_germline({"clinvar_clnsig": "Pathogenic", "clinvar_stars": 3, "clinvar_variation_id": "7"}) == ("pathogenic", "ClinVar VCV7 (3 stars)")
    assert known_germline({"clinvar_clnsig": "Pathogenic", "clinvar_stars": 1}) == (None, None)        # one submitter is not enough
    assert known_germline({"clinvar_clnsig": "Conflicting_classifications_of_pathogenicity", "clinvar_stars": 2}) == (None, None)
    assert known_germline({}) == (None, None)
    kb = Knowledge([], [{"gene": "BRAF", "aa_change": "V600E", "source": "civic", "record": "AID270", "strength": "oncogenic"},
                        {"gene": "BRAF", "aa_change": "G469A", "source": "civic", "record": "EID9", "strength": "likely_oncogenic"}])
    assert known_somatic({"csq_gene": "BRAF", "csq_aa_change": "V600E"}, kb) == ("oncogenic", "CIViC assertion AID270")
    assert known_somatic({"csq_gene": "BRAF", "csq_aa_change": "G469A"}, kb) == (None, None)           # a single evidence item is not a classification
    onc = {"csq_gene": "X", "csq_aa_change": "A1T", "clinvar_oncogenicity": "Likely_oncogenic", "clinvar_variation_id": "5"}
    assert known_somatic(onc | {"clinvar_onc_review_status": "criteria_provided,_single_submitter"}, kb)[0] == "likely_oncogenic"
    # a ClinVar somatic record with no stated criteria is not an expert classification
    assert known_somatic(onc | {"clinvar_onc_review_status": "no_assertion_criteria_provided"}, kb) == (None, None)
    assert known_somatic(onc, kb) == (None, None)
    # the whole ClinVar term reaches the reviewer when it says more than the class
    assert known_germline({"clinvar_clnsig": "Pathogenic,_low_penetrance", "clinvar_stars": 2, "clinvar_variation_id": "8"}) == \
        ("pathogenic", "ClinVar VCV8 (2 stars): Pathogenic, low penetrance")
    assert known_germline({"clinvar_clnsig": "Benign|other", "clinvar_stars": 2, "clinvar_variation_id": "9"})[1].endswith(": Benign; other")
    clinvar.ingest(DATA / "clinvar_mini.vcf", tmp_path / "bundles")
    f = _vcf(tmp_path, ["P1"], [("chr1", "1000", ".", "G", "A", ".", ".", ".", "GT:AD:DP", "0/1:15,16:31"),
                                ("chr2", "42", ".", "C", "G", ".", ".", ".", "GT:AD:DP", "0/1:15,16:31")])
    out = tmp_path / "g.parquet"
    s = run(f, out, tmp_path / "bundles")
    rows = {r["input_id"]: r for r in pq.read_table(out).to_pylist()}
    a, b = rows["chr1:1000:G>A"], rows["chr2:42:C>G"]
    assert a["reported_class"] == "pathogenic" and a["reported_basis"].startswith("ClinVar VCV") and a["germline_class"] == "uncertain"
    assert (b["reported_class"], b["reported_basis"]) == (b["germline_class"], "computed by varanno")
    assert s["reported_from_existing_expert_classification"] == 1
