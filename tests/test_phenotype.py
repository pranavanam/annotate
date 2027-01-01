"""HPO ontology, gene-phenotype ingest and the phenotype matching model."""
import json
import zipfile

import pyarrow.parquet as pq
import pytest

from varanno.bundle import find_bundles
from varanno.ingest import phenotype as ing
from varanno.phenotype import CALIBRATION, Ontology, PhenotypeModel, calibrate

OBO = """format-version: 1.2
data-version: hp/releases/2026-12-09

[Term]
id: HP:0000001
name: All

[Term]
id: HP:0000118
name: Phenotypic abnormality
is_a: HP:0000001 ! All

[Term]
id: HP:0000005
name: Mode of inheritance
is_a: HP:0000001 ! All

[Term]
id: HP:0000478
name: Abnormality of the eye
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0001083
name: Ectopia lentis
alt_id: HP:0009999
is_a: HP:0000478 ! Abnormality of the eye

[Term]
id: HP:0000518
name: Cataract
is_a: HP:0000478 ! Abnormality of the eye

[Term]
id: HP:0001626
name: Abnormality of the cardiovascular system
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0002616
name: Aortic root aneurysm
is_a: HP:0001626 ! Abnormality of the cardiovascular system

[Term]
id: HP:0001250
name: Seizure
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0007777
name: Old seizure term
is_obsolete: true
replaced_by: HP:0001250

[Typedef]
id: part_of
name: part of
"""

HPOA = """#description: "test"
#version: 2026-12-09
database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\tsex\tmodifier\taspect\tbiocuration
ORPHA:558\tMarfan syndrome\t\tHP:0001083\tORPHA:558\tTAS\t\tHP:0040282\t\t\tP\tx
ORPHA:558\tMarfan syndrome\t\tHP:0002616\tORPHA:558\tTAS\t\tHP:0040281\t\t\tP\tx
ORPHA:558\tMarfan syndrome\t\tHP:0000005\tORPHA:558\tTAS\t\t\t\t\tI\tx
ORPHA:100\tBroad epilepsy\t\tHP:0001250\tORPHA:100\tTAS\t\tHP:0040281\t\t\tP\tx
ORPHA:100\tBroad epilepsy\tNOT\tHP:0000518\tORPHA:100\tTAS\t\t\t\t\tP\tx
OMIM:154700\tMARFAN SYNDROME\t\tHP:0001083\tOMIM:154700\tIEA\t\t3/4\t\t\tP\tx
OMIM:999999\tCataract 99\t\tHP:0000518\tPMID:1\tPCS\t\t\t\t\tP\tx
"""

GENCC = ("gene_symbol\tdisease_curie\tdisease_title\tdisease_original_curie\tclassification_title\tmoi_title\tsubmitted_as_notes\n"
         'FBN1\tMONDO:0007947\tMarfan syndrome\tOMIM:154700\tDefinitive\tAutosomal dominant\t"two\nlines"\n'
         "FBN1\tMONDO:0007947\tMarfan syndrome\tOrphanet:558\tSupportive\tAutosomal dominant\t\n"
         "EPI1\tMONDO:0000200\tEpilepsy type 2\tMONDO:0000200\tStrong\tAutosomal recessive\t\n"
         "CAT1\tMONDO:0000300\tCataract 99\tOMIM:999999\tModerate\tUnknown\t\n"
         "WEAK\tMONDO:0007947\tMarfan syndrome\tOMIM:154700\tLimited\tAutosomal dominant\t\n")

MONDO = """format-version: 1.2

[Term]
id: MONDO:0007947
name: Marfan syndrome
xref: OMIM:154700 {source="MONDO:equivalentTo"}
xref: Orphanet:558 {source="MONDO:equivalentTo"}

[Term]
id: MONDO:0000100
name: broad epilepsy
xref: Orphanet:100 {source="MONDO:equivalentTo"}
xref: UMLS:C1 {source="MONDO:equivalentTo"}

[Term]
id: MONDO:0000200
name: epilepsy type 2
is_a: MONDO:0000100 ! broad epilepsy
"""


@pytest.fixture()
def bundles(tmp_path):
    for name, text in (("hp.obo", OBO), ("phenotype.hpoa", HPOA), ("gencc.tsv", GENCC), ("mondo.obo", MONDO)):
        (tmp_path / name).write_text(text)
    out = ing.ingest(tmp_path / "phenotype.hpoa", tmp_path / "hp.obo", tmp_path / "gencc.tsv", tmp_path / "mondo.obo", tmp_path / "b")
    return tmp_path / "b", out


def test_frequency_forms():
    assert ing.parse_frequency("HP:0040281") == 0.90 and ing.parse_frequency("HP:0040285") == 0.0
    assert ing.parse_frequency("3/4") == pytest.approx(3.5 / 5)      # counts are smoothed
    assert ing.parse_frequency("1/1") < 1.0
    assert ing.parse_frequency("25%") == 0.25 and ing.parse_frequency("") is None and ing.parse_frequency("often") is None


def test_ingest_splits_sources_by_licence(bundles):
    root, out = bundles
    assert out["hpo"]["version"] == "2026-12-09" and out["hpo"]["key"] == "ontology" and out["hpo"]["commercial_use"] == "yes"
    assert out["pheno_orphanet"]["commercial_use"] == "yes" and out["pheno_omim"]["commercial_use"] == "no"
    orpha = pq.read_table(root / "pheno_orphanet/2026-12-09/data.parquet").to_pylist()
    omim = pq.read_table(root / "pheno_omim/2026-12-09/data.parquet").to_pylist()
    assert {r["disease_id"].split(":")[0] for r in orpha} == {"ORPHA"} and {r["disease_id"].split(":")[0] for r in omim} == {"OMIM"}
    # the inheritance row (aspect I) is not a phenotype; the limited-evidence gene gets no link
    assert {(r["gene"], r["hpo_id"]) for r in orpha if r["gene"] == "FBN1"} == {("FBN1", "HP:0001083"), ("FBN1", "HP:0002616")}
    assert not any(r["gene"] == "WEAK" for r in orpha + omim)
    assert {r["gene"] for r in omim} == {"FBN1", "CAT1"}
    fbn1 = next(r for r in orpha if r["gene"] == "FBN1")
    assert (fbn1["validity"], fbn1["moi"], fbn1["link"]) == ("Definitive", "Autosomal dominant", "same disease")


def test_gene_without_its_own_annotation_borrows_the_broader_disease(bundles):
    root, out = bundles
    rows = [r for r in pq.read_table(root / "pheno_orphanet/2026-12-09/data.parquet").to_pylist() if r["gene"] == "EPI1"]
    assert {r["disease_id"] for r in rows} == {"ORPHA:100"} and {r["link"] for r in rows} == {"broader disease entry"}
    assert out["pheno_orphanet"]["genes_only_through_a_broader_disease_entry"] == 1
    # an annotation saying the disease does NOT have the finding is kept as frequency 0
    assert next(r for r in rows if r["hpo_id"] == "HP:0000518")["frequency"] == 0.0


def test_ontology_resolves_old_ids_and_ancestors(bundles):
    root, _ = bundles
    o = Ontology.load(root / "hpo/2026-12-09/data.parquet")
    assert o.resolve("HP:0009999") == "HP:0001083" and o.resolve("HP:0007777") == "HP:0001250" and o.resolve("HP:1234567") is None
    assert o.ancestors("HP:0001083") == {"HP:0001083", "HP:0000478", "HP:0000118", "HP:0000001"}
    assert o.is_phenotype("HP:0001083") and not o.is_phenotype("HP:0000005")
    assert o.most_specific(["HP:0000478", "HP:0001083", "HP:0001250"]) == ["HP:0001083", "HP:0001250"]


def test_profiles_load_different_sources(bundles):
    root, _ = bundles
    com, res = PhenotypeModel.load(root, "commercial"), PhenotypeModel.load(root, "research")
    assert com.genes == ["EPI1", "FBN1"] and res.genes == ["CAT1", "EPI1", "FBN1"]
    assert com.sources == ["pheno_orphanet 2026-12-09"] and len(res.sources) == 2
    assert PhenotypeModel.load(root / "nothing") is None


def test_matching_ranks_the_fitting_gene_and_shares_sum_to_one(bundles):
    root, _ = bundles
    m = PhenotypeModel.load(root, "research")
    r = m.match(["HP:0001083", "HP:0002616"])
    assert r["FBN1"].rank == 1 and r["FBN1"].share > r["EPI1"].share and r["FBN1"].share > r["CAT1"].share
    assert sum(x.share for x in r.values()) == pytest.approx(1.0)
    assert r["FBN1"].matched == ["Ectopia lentis", "Aortic root aneurysm"] and r["FBN1"].moi == "Autosomal dominant"
    assert m.match(["HP:0001250"])["EPI1"].rank == 1
    # only the genes asked for come back; ranks still count every gene
    assert set(m.match(["HP:0001250"], genes=["FBN1"])) == {"FBN1"}


def test_broader_and_narrower_terms_still_match(bundles):
    root, _ = bundles
    m = PhenotypeModel.load(root, "commercial")
    # patient term broader than the annotation: eye abnormality still points at FBN1
    assert m.match(["HP:0000478"])["FBN1"].rank == 1
    # an old id is understood; a non-phenotype or unknown term is reported, not used
    ok, bad = m.clean(["HP:0009999", "HP:0000005", "HP:5555555"])
    assert ok == ["HP:0001083"] and bad == ["HP:0000005", "HP:5555555"]
    assert m.match(["HP:0000005"]) == {} and m.match([]) == {}


def test_excluded_finding_lowers_a_gene_that_needs_it(bundles):
    root, _ = bundles
    m = PhenotypeModel.load(root, "commercial")
    plain = m.match(["HP:0001083"])["FBN1"].log_lr
    without_aneurysm = m.match(["HP:0001083"], excluded=["HP:0002616"])["FBN1"].log_lr
    assert without_aneurysm < plain


def test_disease_annotated_not_to_have_a_finding_does_not_match_it(bundles):
    root, _ = bundles
    m = PhenotypeModel.load(root, "commercial")
    r = m.match(["HP:0000518"])          # cataract: EPI1's disease is annotated NOT cataract
    assert "Cataract" not in r["EPI1"].matched


def test_calibration_interpolates_and_stays_monotone():
    table = [[0.1, 0.05], [0.5, 0.4], [0.9, 0.8]]
    assert calibrate(0.05, table) == pytest.approx(0.025) and calibrate(0.3, table) == pytest.approx(0.225)
    assert calibrate(0.99, table) == pytest.approx(0.8) and calibrate(0.3, None) == 0.3
    for name, t in CALIBRATION.items():
        assert all(a[0] < b[0] and a[1] <= b[1] for a, b in zip(t, t[1:])), name


def test_case_profiles_from_phenopackets(tmp_path):
    def packet(pid, gene, present, absent=()):
        return {"id": pid, "subject": {"sex": "MALE"},
                "phenotypicFeatures": [{"type": {"id": t}} for t in present] + [{"type": {"id": t}, "excluded": True} for t in absent],
                "interpretations": [{"diagnosis": {"genomicInterpretations": [{"variantInterpretation": {"variationDescriptor": {
                    "geneContext": {"symbol": gene}, "allelicState": {"label": "heterozygous"},
                    "vcfRecord": {"genomeAssembly": "hg38", "chrom": "chr1", "pos": 5, "ref": "A", "alt": "T"}}}}]}}]}
    z = tmp_path / "pp.zip"
    with zipfile.ZipFile(z, "w") as f:
        f.writestr("0.1.0/G1/PMID_1_a.json", json.dumps(packet("PMID_1_a", "G1", ["HP:0001250", "HP:0001083"])))
        f.writestr("0.1.0/G1/PMID_1_b.json", json.dumps(packet("PMID_1_b", "G1", ["HP:0001250"], ["HP:0001083"])))
        f.writestr("0.1.0/G1/PMID_2_c.json", json.dumps(packet("PMID_2_c", "G1", ["HP:0001250"])))
        f.writestr("0.1.0/README.md", "x")
    cases, release = ing.read_phenopackets(z)
    assert release == "0.1.0" and len(cases) == 3 and {c["publication"] for c in cases} == {"PMID_1", "PMID_2"}
    assert cases[0]["variants"][0]["state"] == "heterozygous"
    rows = {r["hpo_id"]: r for r in ing.case_link_rows(cases)}
    assert rows["HP:0001250"]["frequency"] == pytest.approx(3.5 / 4)           # 3 of 3, smoothed
    assert rows["HP:0001083"]["frequency"] == pytest.approx(1.5 / 3)           # 1 of the 2 cases that looked
    m = ing.ingest_cases(z, tmp_path / "b")
    assert (m["version"], m["genes"], m["cases"], m["commercial_use"], m["key"]) == ("0.1.0", 1, 3, "yes", "phenotype")
    assert [b["source"] for b in find_bundles(tmp_path / "b")] == ["pheno_cases"]
