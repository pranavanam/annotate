"""ACMG secondary findings: the list and its per-gene reporting rules."""
from varanno.germline.secondary import findings, load_list


def v(gene, cls="pathogenic", gt="het", csq="missense", aa=None, pos=1):
    return {"csq_gene": gene, "reported_class": cls, "sample_gt": gt, "csq_consequence": csq, "csq_aa_change": aa, "pos": pos}


def genes(rows):
    return [f["gene"] for f in findings(rows)["findings"]]


def test_the_list_is_version_3_3_with_84_genes():
    sf = load_list()
    assert sf["version"] == "3.3" and len(sf["genes"]) == 84
    for g in ("BRCA1", "PLN", "ABCD1", "CYP27A1", "TTN", "HFE", "CALM3", "TTR"):
        assert g in sf["genes"]
    assert "RUNX1" not in sf["genes"] and "GCK" not in sf["genes"]          # considered for 3.3 and not added


def test_dominant_genes_report_any_pathogenic_or_likely_pathogenic_variant():
    assert genes([v("BRCA1"), v("MYH7", "likely_pathogenic")]) == ["BRCA1", "MYH7"]
    assert genes([v("BRCA1", "uncertain"), v("TP53", "likely_benign")]) == []    # uncertain is never a secondary finding
    assert genes([v("CFTR")]) == []                                                # not on the list
    assert genes([v("BRCA1", gt="ref")]) == []                                     # the sample does not carry it


def test_recessive_genes_need_two_variants_or_a_homozygote():
    assert genes([v("MUTYH")]) == []
    r = findings([v("MUTYH")])
    assert r["not_reportable"][0]["gene"] == "MUTYH" and "needs two" in r["not_reportable"][0]["why_not"]
    assert genes([v("MUTYH", pos=1), v("MUTYH", pos=2)]) == ["MUTYH"]
    assert genes([v("ATP7B", gt="hom")]) == ["ATP7B"]
    assert genes([v("ATP7B", gt=None)]) == []                                      # no genotype: zygosity cannot be judged


def test_gene_specific_rules():
    assert genes([v("HFE", gt="hom", aa="C282Y")]) == ["HFE"]
    assert genes([v("HFE", gt="het", aa="C282Y")]) == [] and genes([v("HFE", gt="hom", aa="H63D")]) == []
    assert genes([v("TTN", csq="frameshift")]) == ["TTN"] and genes([v("TTN", csq="missense")]) == []
    assert genes([v("GLA"), v("OTC", gt="hemi")]) == ["GLA", "OTC"]               # X-linked, heterozygotes included
    assert genes([v("ABCD1", gt="het")]) == []                                     # one heterozygous variant is not reported
    assert genes([v("ABCD1", gt="hemi")]) == ["ABCD1"] and genes([v("ABCD1", pos=1), v("ABCD1", pos=2)]) == ["ABCD1"]
    f = findings([v("LMNA"), v("RYR1")])["findings"]
    assert all(x["reviewer_note"] for x in f)                                      # the two genes whose rule needs a person


def test_tumour_runs_use_the_normal_sample():
    row = v("BRCA2") | {"normal_gt": "het"}
    del row["sample_gt"]
    assert [f["gene"] for f in findings([row], role="normal")["findings"]] == ["BRCA2"]


def test_loss_of_function_is_not_returned_where_the_listed_disease_has_another_mechanism():
    """HG003 (Genome in a Bottle, healthy) carries APOB c.11840del, a frameshift in every caller and in his benchmark.
    Loss of APOB lowers cholesterol; the list names APOB for familial hypercholesterolemia."""
    lof = v("APOB", "likely_pathogenic", csq="frameshift") | {"csq_lof_type": "frameshift", "reported_basis": "computed by varanno"}
    r = findings([lof])
    assert r["findings"] == [] and "not caused by loss" in r["not_reportable"][0]["why_not"]
    assert genes([lof | {"reported_basis": "ClinVar VCV1 (2 stars)"}]) == ["APOB"]          # an expert classification is shown, with the reviewer note
    assert genes([v("APOB", csq="missense") | {"reported_basis": "computed by varanno"}]) == ["APOB"]
    assert genes([v("BRCA1", csq="frameshift") | {"csq_lof_type": "frameshift", "reported_basis": "computed by varanno"}]) == ["BRCA1"]
