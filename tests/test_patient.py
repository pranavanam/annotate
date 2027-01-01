"""Patient-level evidence: de novo, in trans, in cis, segregation, phenotype."""
import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from varanno.case import Case, Member
from varanno.germline.engine import Evidence, Result, conclude, load_rules
from varanno.germline.patient import Family, inheritance, patient_evidence, read_family, strength_for, yield_points
from varanno.germline.run import classify_file

from test_phenotype import bundles  # noqa: F401  (fixture)

R = load_rules()
# Most tests here exercise the point tables with no phenotype model at hand;
# they run with the two "fit could not be judged" switches open. The shipped
# defaults (closed) are tested in test_no_phenotype_no_patient_evidence_by_default.
import copy
RP = copy.deepcopy(R)
RP["patient"]["de_novo"]["without_phenotype"] = "heterogeneous"
RP["patient"]["in_trans"]["without_phenotype"] = True
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
PM2 = Evidence("PM2_Supporting", 1, "frequency", "rare")


def row(pos, gene="GENE1", gt="het", moi="Autosomal dominant", csq="missense", chrom="1", **kw):
    r = {"chrom": chrom, "pos": pos, "ref": "A", "alt": "G", "csq_gene": gene, "csq_consequence": csq, "csq_hgvs_c": f"c.{pos}A>G",
         "sample_gt": gt, "sample_dp": 40, "sample_alt_reads": 20 if gt == "het" else 40, "sample_vaf": 0.5 if gt == "het" else 1.0,
         "gencc_moi": moi, "gencc_best_classification": "Definitive"}
    return r | kw


def res(cls="uncertain", ev=(PM2,)):
    return Result(cls, sum(e.points for e in ev), list(ev), "t")


def fam(calls, parentage=None):
    """calls: {pos: {sample: gt or (gt, dp, alt_reads)}}"""
    f = Family(parentage=parentage or {})
    for pos, by in calls.items():
        d = {}
        for s, c in by.items():
            gt, dp, alt = c if isinstance(c, tuple) else (c, 30, 0 if c == "ref" else 15)
            d[s] = {"gt": gt, "dp": dp, "alt_reads": alt, "vaf": (alt / dp) if dp else None, "phase": None}
        f.calls[("1", pos, "A", "G")] = d
    return f


TRIO = [Member("M", "mother", False, "female"), Member("F", "father", False, "male")]
CONF = {"mother": {"verdict": "confirmed"}, "father": {"verdict": "confirmed"}}


def codes(pr, i=0):
    return [(e.code, e.points) for e in pr.evidence[i]]


def run_case(rows, base, case, family=None, model=None, rules=RP):
    return patient_evidence(rows, base, case, family, rules, model, proband="P")


# ---------------------------------------------------------------- tables

def test_strength_tables_follow_the_clingen_recommendations():
    dn, it = R["patient"]["de_novo"], R["patient"]["in_trans"]
    assert dn["points"] == {"specific": [2, 1], "consistent": [1, 0.5], "heterogeneous": [0.5, 0.25], "inconsistent": [0, 0]}
    assert [strength_for(p, dn["strength"]) for p in (0.25, 0.5, 1, 2, 3, 4)] == [None, "supporting", "moderate", "strong", "strong", "very_strong"]
    assert it["confirmed"] == {"pathogenic": 1.0, "likely_pathogenic": 1.0, "uncertain": 0.25}
    assert it["phase_unknown"] == {"pathogenic": 0.5, "likely_pathogenic": 0.25, "uncertain": 0.0} and it["homozygous"] == 0.5
    # Biesecker 2024 Table 2: a yield between two rows takes the lower row
    t = R["patient"]["phenotype"]["yield_points"]
    assert [yield_points(y, t) for y in (0.10, 0.191, 0.30, 0.33, 0.70, 0.95)] == [0, 1, 1.5, 2, 4, 5]
    assert R["patient"]["locus_cap"] == 5


def test_inheritance_modes_from_gencc():
    assert inheritance({"gencc_moi": "Autosomal dominant|Autosomal recessive"}) == {"AD", "AR"}
    assert inheritance({"gencc_moi": "X-linked recessive"}) == {"XL"} and inheritance({"gencc_moi": "Semidominant"}) == {"AD", "AR"}
    assert inheritance({"gencc_moi": None}) == set() and inheritance({"gencc_moi": "Mitochondrial"}) == set()


# ---------------------------------------------------------------- de novo

def test_de_novo_confirmed_parentage_without_phenotype_is_supporting():
    c = Case(proband="P", members=TRIO)
    pr = run_case([row(100)], [res()], c, fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF))
    assert codes(pr) == [("PS2_Supporting", 1)]
    assert "parentage confirmed" in pr.evidence[0][0].detail


def test_de_novo_needs_confirmed_parentage_for_ps2_and_good_parent_calls():
    c = Case(proband="P", members=TRIO)
    f = fam({100: {"P": "het", "M": "ref", "F": "ref"}})              # parentage never checked: assumed
    pr = run_case([row(100)], [res()], c, f)
    assert codes(pr) == [] and "below the strength" in pr.notes[0][0]  # 0.25 points: nothing
    c2 = Case(proband="P", members=TRIO, parentage="confirmed")        # the laboratory confirmed it
    assert codes(run_case([row(100)], [res()], c2, f)) == [("PS2_Supporting", 1)]
    # a parent with a read carrying the variant, or too shallow, is not a clean negative
    for bad in (("ref", 40, 2), ("ref", 6, 0)):
        pr = run_case([row(100)], [res()], c2, fam({100: {"P": "het", "M": bad, "F": "ref"}}, CONF))
        assert codes(pr) == [] and "possibly de novo" in pr.notes[0][0]
    # inherited
    assert codes(run_case([row(100)], [res()], c2, fam({100: {"P": "het", "M": "het", "F": "ref"}}, CONF))) == []
    # genotypes contradict the stated parents
    ex = {"mother": {"verdict": "confirmed"}, "father": {"verdict": "excluded"}}
    pr = run_case([row(100)], [res()], Case(proband="P", members=TRIO), fam({100: {"P": "het", "M": "ref", "F": "ref"}}, ex))
    assert codes(pr) == [] and "biological parent" in pr.notes[0][0]


def test_de_novo_conditions():
    c = Case(proband="P", members=TRIO)
    f = fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF)
    assert codes(run_case([row(100)], [res(ev=())], c, f)) == []                                   # not rare
    affected_mother = Case(proband="P", members=[Member("M", "mother", True), Member("F", "father", False)])
    # an affected mother who lacks the variant: no de novo evidence, and the variant does not segregate
    assert codes(run_case([row(100)], [res()], affected_mother, f)) == [("BS4", -4)]
    assert codes(run_case([row(100, moi=None)], [res()], c, f)) == []                              # gene without a disease link
    weak = row(100, sample_vaf=0.1, sample_alt_reads=4)
    assert codes(run_case([weak], [res()], c, f)) == []                                            # possible mosaic or artefact
    # recessive-only gene, no second pathogenic variant: one level less than supporting is nothing
    pr = run_case([row(100, moi="Autosomal recessive")], [res()], c, f)
    assert codes(pr) == [] and "one level less" in pr.notes[0][0]


def test_de_novo_on_x_in_a_boy_needs_only_the_mother():
    c = Case(proband="P", sex="male", members=[Member("M", "mother", False, "female")], parentage="confirmed")
    r = row(100, chrom="X", gt="hom", moi="X-linked")
    f = Family(parentage={"mother": {"verdict": "confirmed"}})
    f.calls[("X", 100, "A", "G")] = {"P": {"gt": "hom", "dp": 30, "alt_reads": 30, "vaf": 1.0, "phase": None},
                                     "M": {"gt": "ref", "dp": 40, "alt_reads": 0, "vaf": 0.0}}
    assert codes(run_case([r], [res()], c, f)) == [("PS2_Supporting", 1)]


# ---------------------------------------------------------------- in trans, in cis

AR = "Autosomal recessive"
LOF = Evidence("PVS1", 8, "consequence", "lof")


def pair(trans_calls, partner=res("likely_pathogenic", (LOF, PM2)), members=TRIO, moi=AR):
    rows = [row(100, moi=moi), row(200, moi=moi, csq="stop_gained")]
    return run_case(rows, [res(), partner], Case(proband="P", members=members), fam(trans_calls, CONF))


def test_in_trans_with_a_pathogenic_variant_is_pm3():
    pr = pair({100: {"P": "het", "M": "het", "F": "ref"}, 200: {"P": "het", "M": "ref", "F": "het"}})
    assert codes(pr, 0) == [("PM3", 2)] and "one variant from each parent" in pr.evidence[0][0].detail
    # the pathogenic partner gets nothing from a partner of uncertain class (0.25 points)
    assert codes(pr, 1) == []


def test_one_parent_is_enough_for_phase_when_it_carries_exactly_one():
    pr = pair({100: {"P": "het", "M": "ref"}, 200: {"P": "het", "M": "het"}}, members=[Member("M", "mother", False)])
    assert codes(pr, 0) == [("PM3", 2)] and "other parent was not sequenced" in pr.evidence[0][0].detail


def test_phase_unknown_counts_half_and_only_with_a_pathogenic_partner():
    no_family = lambda partner: run_case([row(100, moi=AR), row(200, moi=AR)], [res(), partner], Case(proband="P"))
    assert codes(no_family(res("pathogenic", (LOF, PM2, PM2))), 0) == [("PM3_Supporting", 1)]
    pr = no_family(res("likely_pathogenic", (LOF, PM2)))            # 0.25 points: below supporting
    assert codes(pr, 0) == [] and "phase not determined" in pr.notes[0][0] and "below the 0.5" in pr.notes[0][0]
    # a variant that is de novo cannot be phased from the parents
    pr = pair({100: {"P": "het", "M": "het", "F": "ref"}, 200: {"P": "het", "M": "ref", "F": "ref"}})
    assert ("PM3", 2) not in codes(pr, 0)


def test_in_cis_with_a_pathogenic_variant_is_bp2():
    pr = pair({100: {"P": "het", "M": "het", "F": "ref"}, 200: {"P": "het", "M": "het", "F": "ref"}})
    assert codes(pr, 0) == [("BP2", -1)] and "both variants come from the mother" in pr.evidence[0][0].detail


def test_in_trans_conditions():
    t = {100: {"P": "het", "M": "het", "F": "ref"}, 200: {"P": "het", "M": "ref", "F": "het"}}
    assert codes(pair(t, moi="Autosomal dominant"), 0) == []                                       # not a recessive gene
    rows = [row(100, moi=AR), row(200, moi=AR)]
    partner = res("likely_pathogenic", (LOF, PM2))
    c = Case(proband="P", members=TRIO)
    assert codes(run_case(rows, [res(ev=()), partner], c, fam(t, CONF)), 0) == []                 # variant itself not rare
    assert codes(run_case(rows, [res(), res("likely_pathogenic", (LOF,))], c, fam(t, CONF)), 0) == []   # partner not rare
    unaffected = Case(proband="P", affected=False, members=TRIO)
    assert codes(run_case(rows, [res(), partner], unaffected, fam(t, CONF)), 0) == []
    # an expert ClinVar classification of the partner is used in place of its computed class
    known = [row(100, moi=AR), row(200, moi=AR, clinvar_clnsig="Pathogenic", clinvar_stars=2)]
    assert codes(run_case(known, [res(), res()], c, fam(t, CONF)), 0) == [("PM3", 2)]
    one_star = [row(100, moi=AR), row(200, moi=AR, clinvar_clnsig="Pathogenic", clinvar_stars=1)]
    assert codes(run_case(one_star, [res(), res()], c, fam(t, CONF)), 0) == []


def test_homozygous_in_a_recessive_gene_is_supporting():
    assert codes(run_case([row(100, gt="hom", moi=AR)], [res()], Case(proband="P"))) == [("PM3_Supporting", 1)]
    assert codes(run_case([row(100, gt="hom", moi="Autosomal dominant")], [res()], Case(proband="P"))) == []


def test_phasing_in_the_vcf_is_used_when_parents_cannot_tell():
    rows = [row(100, moi=AR), row(200, moi=AR)]
    f = fam({100: {"P": "het"}, 200: {"P": "het"}})
    f.calls[("1", 100, "A", "G")]["P"]["phase"] = ("77", 0)
    f.calls[("1", 200, "A", "G")]["P"]["phase"] = ("77", 1)
    pr = run_case(rows, [res(), res("pathogenic", (LOF, PM2, PM2))], Case(proband="P"), f)
    assert codes(pr, 0) == [("PM3", 2)] and "phasing in the VCF" in pr.evidence[0][0].detail
    f.calls[("1", 200, "A", "G")]["P"]["phase"] = ("77", 0)
    assert codes(run_case(rows, [res(), res("pathogenic", (LOF, PM2, PM2))], Case(proband="P"), f), 0) == [("BP2", -1)]
    f.calls[("1", 200, "A", "G")]["P"]["phase"] = ("99", 1)          # different phase sets say nothing
    assert codes(run_case(rows, [res(), res("pathogenic", (LOF, PM2, PM2))], Case(proband="P"), f), 0) == [("PM3_Supporting", 1)]


# ---------------------------------------------------------------- segregation

def test_dominant_segregation_counts_affected_carriers():
    members = [Member("M", "mother", True), Member("F", "father", False), Member("S", "sibling", True), Member("U", "other", True)]
    c = Case(proband="P", members=members)
    pr = run_case([row(100)], [res()], c, fam({100: {"P": "het", "M": "het", "F": "ref", "S": "het", "U": "het"}}))
    assert codes(pr) == [("PP1_Moderate", 3)]
    # an affected relative without the variant: BS4, and no PP1
    pr = run_case([row(100)], [res()], c, fam({100: {"P": "het", "M": "het", "F": "ref", "S": "ref", "U": "het"}}))
    assert codes(pr) == [("BS4", -4)]
    # too shallow to say the sibling lacks it: not counted either way
    pr = run_case([row(100)], [res()], c, fam({100: {"P": "het", "M": "het", "F": "ref", "S": ("ref", 3, 0), "U": "het"}}))
    assert codes(pr) == [("PP1_Moderate", 2)]


def test_first_cosegregation_only_sets_phase_when_two_candidates_are_in_play():
    c = Case(proband="P", members=[Member("M", "mother", True)])
    rows, base = [row(100), row(200)], [res(), res()]
    pr = run_case(rows, base, c, fam({100: {"P": "het", "M": "het"}, 200: {"P": "het", "M": "ref"}}))
    assert codes(pr, 0) == [] and codes(pr, 1) == [("BS4", -4)]


def test_unaffected_carriers_are_noted_not_counted():
    c = Case(proband="P", members=[Member("M", "mother", False), Member("S", "sibling", True)])
    pr = run_case([row(100)], [res()], c, fam({100: {"P": "het", "M": "het", "S": "het"}}))
    assert codes(pr) == [("PP1", 1)] and "unaffected relative(s) carry the variant" in pr.notes[0][0]


def test_recessive_segregation_needs_the_same_two_alleles():
    members = TRIO + [Member("S", "sibling", True), Member("H", "sibling", False)]
    c = Case(proband="P", members=members)
    rows, base = [row(100, moi=AR), row(200, moi=AR)], [res(), res()]
    calls = {100: {"P": "het", "M": "het", "F": "ref", "S": "het", "H": "het"},
             200: {"P": "het", "M": "ref", "F": "het", "S": "het", "H": "ref"}}
    pr = run_case(rows, base, c, fam(calls, CONF))
    assert codes(pr, 0) == [("PP1_Moderate", 2)] and codes(pr, 1) == [("PP1_Moderate", 2)]
    calls[200]["S"] = "ref"                                           # affected sibling has only one of the two
    pr = run_case(rows, base, c, fam(calls, CONF))
    assert codes(pr, 0) == [("BS4", -4)] and codes(pr, 1) == [("BS4", -4)]
    # homozygous proband: an affected sibling who is only heterozygous does not segregate
    hom = [row(100, gt="hom", moi=AR)]
    pr = run_case(hom, [res()], c, fam({100: {"P": "hom", "M": "het", "F": "het", "S": "hom", "H": "het"}}, CONF))
    assert ("PP1_Moderate", 2) in codes(pr)
    pr = run_case(hom, [res()], c, fam({100: {"P": "hom", "M": "het", "F": "het", "S": "het", "H": "het"}}, CONF))
    assert ("BS4", -4) in codes(pr)


def test_unaffected_relative_with_the_full_genotype_is_noted():
    c = Case(proband="P", members=TRIO + [Member("H", "sibling", False)])
    pr = run_case([row(100, gt="hom", moi=AR)], [res()], c, fam({100: {"P": "hom", "M": "het", "F": "het", "H": "hom"}}, CONF))
    assert any("unaffected relative(s) have the same two-allele genotype" in n for n in pr.notes[0])
    assert not any(e.code == "BS4" for e in pr.evidence[0])


def test_segregation_and_benign_frequency():
    # a variant already benign by frequency gets no pathogenic family evidence
    ba1 = Result("benign", -8, [Evidence("BA1", -8, "frequency", "common", standalone=True)], "t")
    c = Case(proband="P", members=[Member("M", "mother", True)])
    assert codes(run_case([row(100)], [ba1], c, fam({100: {"P": "het", "M": "het"}}))) == []


# ---------------------------------------------------------------- phenotype

def test_phenotype_specific_gene_gets_pp4_and_fit_feeds_de_novo(bundles):  # noqa: F811
    from varanno.phenotype import PhenotypeModel
    root, _ = bundles
    model = PhenotypeModel.load(root, "commercial")
    rows = [row(100, gene="FBN1"), row(200, gene="EPI1", moi=AR)]
    c = Case(proband="P", hpo=["HP:0001083", "HP:0002616"])
    pr = run_case(rows, [res(), res()], c, model=model)
    assert pr.phenotype[0]["rank"] == 1 and pr.phenotype[0]["disease"] == "Marfan syndrome"
    assert pr.phenotype[0]["matched"] == ["Ectopia lentis", "Aortic root aneurysm"]
    # the gene's estimated share of solved cases, times the share of patients solved at all (0.4), read off Table 2
    share, cfg = pr.phenotype[0]["share"], R["patient"]["phenotype"]
    assert share > 0.6 and cfg["prior_solved"] == 0.4
    want = int(yield_points(0.4 * share, cfg["yield_points"]))
    assert want >= 1 and codes(pr, 0) == [("PP4" if want == 1 else "PP4_Moderate", want)] and codes(pr, 1) == []
    assert "of solved cases with this phenotype (Marfan syndrome" in pr.evidence[0][0].detail
    assert pr.summary["phenotype_terms_used"] == 2 and pr.summary["phenotype_sources"] == ["pheno_orphanet 2026-12-09"]
    # two candidate variants in a dominant gene share the evidence: each gets half the yield
    both = run_case([row(100, gene="FBN1"), row(150, gene="FBN1")], [res(), res()], c, model=model)
    half = int(yield_points(0.2 * share, cfg["yield_points"]))
    assert half < want and sum(p for _, p in codes(both, 0)) == half
    # de novo with a specific phenotype and confirmed parents: strong, and PP4 is not added on top
    trio = Case(proband="P", hpo=c.hpo, members=TRIO)
    pr = run_case([row(100, gene="FBN1")], [res()], trio, fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF), model)
    assert codes(pr) == [("PS2", 4)] and "PP4 not added" in pr.notes[0][-1]
    # a phenotype that does not fit the gene: no de novo evidence at all
    other = Case(proband="P", hpo=["HP:0001250"], members=TRIO)
    pr = run_case([row(100, gene="FBN1")], [res()], other, fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF), model)
    assert codes(pr) == []
    # an unknown term is reported
    assert run_case(rows, [res(), res()], Case(proband="P", hpo=["HP:0001083", "HP:5555555"]), model=model).summary["phenotype_terms_not_recognised"] == ["HP:5555555"]


def test_phenotype_needs_a_genotype_that_fits_the_inheritance(bundles):  # noqa: F811
    from varanno.phenotype import PhenotypeModel
    root, _ = bundles
    model = PhenotypeModel.load(root, "commercial")
    c = Case(proband="P", hpo=["HP:0001250"])
    single = run_case([row(200, gene="EPI1", moi=AR)], [res()], c, model=model)
    assert codes(single) == [] and "does not fit the gene's inheritance" in single.notes[0][0]
    hom = run_case([row(200, gene="EPI1", moi=AR, gt="hom")], [res()], c, model=model)
    assert [k for k, _ in codes(hom)][0] == "PM3_Supporting" and any(k.startswith("PP4") for k, _ in codes(hom))


def test_locus_cap_limits_phenotype_plus_segregation(bundles):  # noqa: F811
    from varanno.phenotype import PhenotypeModel
    root, _ = bundles
    model = PhenotypeModel.load(root, "commercial")
    members = [Member(f"R{k}", "other", True) for k in range(6)]
    c = Case(proband="P", hpo=["HP:0001083", "HP:0002616"], members=members)
    f = fam({100: {"P": "het"} | {m.sample: "het" for m in members}})
    pr = run_case([row(100, gene="FBN1")], [res()], c, f, model)
    assert sum(p for code, p in codes(pr) if code.startswith(("PP1", "PP4"))) == 5
    assert codes(pr) == [("PP1_Strong", 5)]


# ---------------------------------------------------------------- reading the VCF

def _vcf(tmp_path, samples, lines):
    f = tmp_path / "fam.vcf"
    f.write_text(HEAD + "\t".join(samples) + "\n" + "".join("\t".join(x) + "\n" for x in lines))
    return f


def test_read_family_calls_phase_and_parentage(tmp_path):
    lines = [("chr1", "100", ".", "A", "G", ".", ".", ".", "GT:AD:DP:PS", "0|1:10,10:20:5", "0/0:30,0:30:.", "0/1:12,9:21:."),
             ("chr1", "200", ".", "A", "G,T", ".", ".", ".", "GT:AD:DP:PGT:PID", "0/2:10,0,10:20:1|0:5_A_T", "0/0:30,0,0:30:.:.", "0/0:20,0,0:20:.:.")]
    # sites that tell parent from stranger: M is a true parent, F is homozygous opposite at many
    for k in range(300):
        lines.append(("chr2", str(1000 + k), ".", "C", "T", ".", ".", ".", "GT:DP", "1/1:30", "0/1:30" if k % 2 else "1/1:30", "0/0:30" if k % 3 == 0 else "1/1:30"))
    f = _vcf(tmp_path, ["P", "M", "F"], lines)
    case = Case(proband="P", members=[Member("M", "mother", False), Member("F", "father", False), Member("GONE", "sibling", True)])
    keys = {("1", 100, "A", "G"), ("1", 200, "A", "T")}
    fam_ = read_family(f, case, "P", keys, R)
    assert fam_.missing_samples == ["GONE"] and set(fam_.calls) == keys
    a = fam_.calls[("1", 100, "A", "G")]
    assert a["P"]["phase"] == ("5", 1) and a["M"]["gt"] == "ref" and a["F"]["gt"] == "het"
    assert fam_.calls[("1", 200, "A", "T")]["P"]["phase"] == ("5_A_T", 0)     # GATK PGT/PID
    assert fam_.parentage["mother"]["verdict"] == "confirmed" and fam_.parentage["mother"]["opposite_homozygous"] == 0
    assert fam_.parentage["father"]["verdict"] == "excluded" and fam_.parentage["father"]["sites"] == 300
    # too few sites to judge: assumed
    short = _vcf(tmp_path, ["P", "M", "F"], lines[:2])
    assert read_family(short, case, "P", keys, R).parentage["mother"]["verdict"] == "assumed"
    with pytest.raises(ValueError, match="proband sample"):
        read_family(f, case, "NOBODY", keys, R)


# ---------------------------------------------------------------- case files

def test_case_from_yaml_ped_and_phenopacket(tmp_path):
    y = tmp_path / "case.yaml"
    y.write_text("proband: {sample: P1, sex: male}\nphenotypes: [HP:0001250, 'HP:0001263  # delay']\nexcluded_phenotypes: [{id: HP:0001631}]\n"
                 "family:\n  mother: {sample: M1, affected: false}\n  father: F1\n  relatives:\n    - {sample: S1, relation: sibling, affected: true, sex: F}\n"
                 "parentage: confirmed\n")
    c = Case.from_file(y)
    assert (c.proband, c.sex, c.affected, c.parentage) == ("P1", "male", True, "confirmed")
    assert c.hpo == ["HP:0001250", "HP:0001263"] and c.excluded_hpo == ["HP:0001631"]
    assert c.parent("mother").affected is False and c.parent("father").affected is None and c.samples == ["M1", "F1", "S1"]
    assert c.members[2].sex == "female"
    with pytest.raises(ValueError, match="unknown keys"):
        Case.from_dict({"proband": "P", "phenotype": ["HP:1"]})
    with pytest.raises(ValueError, match="parentage"):
        Case(parentage="maybe")
    with pytest.raises(ValueError, match="named twice"):
        Case(proband="P", members=[Member("P", "mother")])
    ped = tmp_path / "f.ped"
    ped.write_text("F1 P1 DAD MUM 1 2\nF1 DAD 0 0 1 1\nF1 MUM 0 0 2 1\nF1 SIS DAD MUM 2 2\nF1 KID P1 X 1 1\nF1 AUNT 0 0 2 1\n")
    with pytest.raises(ValueError, match="cannot tell who the proband is"):
        Case.from_ped(ped)
    c = Case.from_ped(ped, "P1", ["HP:0001250"])
    rel = {m.sample: m.relation for m in c.members}
    assert rel == {"DAD": "father", "MUM": "mother", "SIS": "sibling", "KID": "child", "AUNT": "other"}
    assert c.sex == "male" and c.parent("mother").affected is False and c.hpo == ["HP:0001250"]
    pp = tmp_path / "p.json"
    pp.write_text(json.dumps({"id": "x", "subject": {"sex": "FEMALE"}, "phenotypicFeatures": [
        {"type": {"id": "HP:0001250"}}, {"type": {"id": "HP:0001631"}, "excluded": True}]}))
    c = Case.from_file(pp)
    assert (c.sex, c.hpo, c.excluded_hpo, c.proband) == ("female", ["HP:0001250"], ["HP:0001631"], None)


# ---------------------------------------------------------------- end to end on a table

def test_classify_file_adds_patient_evidence_and_keeps_the_class_without_it(tmp_path, bundles):  # noqa: F811
    root, _ = bundles
    cols = {"chrom": ["1", "1"], "pos": [100, 200], "ref": ["A", "A"], "alt": ["G", "G"], "csq_gene": ["EPI1", "EPI1"],
            "csq_consequence": ["missense", "stop_gained"], "csq_lof_type": [None, "nonsense"], "csq_nmd": [None, "predicted"],
            "csq_hgvs_c": ["c.10A>G", "c.20A>G"], "sample_gt": ["het", "het"], "sample_dp": [40, 40], "sample_alt_reads": [20, 20],
            "sample_vaf": [0.5, 0.5], "gnomad_af_grpmax": [None, None], "gnomad_af": [None, None],
            "gencc_moi": [AR, AR], "gencc_best_classification": ["Definitive", "Definitive"], "clingen_hi_score": [30, 30]}
    t = pa.table(cols)
    ann = tmp_path / "a.parquet"
    pq.write_table(t, ann)
    vcf = _vcf(tmp_path, ["P", "M", "F"], [
        ("chr1", "100", ".", "A", "G", ".", ".", ".", "GT:AD:DP", "0/1:20,20:40", "0/1:15,15:30", "0/0:30,0:30"),
        ("chr1", "200", ".", "A", "G", ".", ".", ".", "GT:AD:DP", "0/1:20,20:40", "0/0:30,0:30", "0/1:15,15:30")])
    case = Case(proband="P", hpo=["HP:0001250"], members=[Member("M", "mother", False), Member("F", "father", False)])
    out = tmp_path / "o.parquet"
    s = classify_file(ann, out, bundle_root=root, case=case, vcf=vcf)
    rows = pq.read_table(out).to_pylist()
    mis, lof = rows
    # the nonsense variant is pathogenic by itself (PVS1 + PM2); the missense was uncertain
    assert lof["germline_class_without_patient"] == "likely_pathogenic" and mis["germline_class_without_patient"] == "uncertain"
    assert "PM3(+2)" in mis["germline_codes"] and "PP4" in mis["germline_codes"]
    pp4 = int(yield_points(0.4 * json.loads(mis["phenotype_match"])["share"], R["patient"]["phenotype"]["yield_points"]))
    assert mis["germline_points"] == 1 + 2 + pp4 and mis["germline_class"] == "uncertain"      # PM2 + PM3 + PP4: short of the 6 needed
    assert json.loads(mis["phenotype_match"])["rank"] == 1
    assert s["patient"]["evidence_items"]["PM3"] == 1 and s["patient"]["parentage"]["mother"]["verdict"] == "assumed"
    # the phenotype lifts the nonsense variant from likely pathogenic (9 points) to pathogenic
    assert lof["germline_class"] == "pathogenic" and s["patient"]["class_changed_by_patient_evidence"] == 1
    # without a case nothing changes and no patient columns appear
    classify_file(ann, out, bundle_root=root)
    assert "phenotype_match" not in pq.read_table(out).column_names


def test_conclude_matches_classification_thresholds():
    ev = [PM2, Evidence("PM3", 2, "family", "x"), Evidence("PP4_Moderate", 2, "phenotype", "x"), Evidence("PP3", 1, "p", "x")]
    assert conclude(ev, R).classification == "likely_pathogenic" and conclude(ev[:3], R).classification == "uncertain"


def test_report_shows_patient_evidence():
    from varanno.report import _case_summary, _patient_limit, _variant, _variant_html
    row = {"chrom": "1", "pos": 100, "ref": "A", "alt": "G", "csq_gene": "EPI1", "csq_consequence": "missense", "sample_gt": "het",
           "reported_class": "likely_pathogenic", "reported_basis": "computed by varanno", "germline_class": "likely_pathogenic",
           "germline_class_without_patient": "uncertain", "germline_evidence": json.dumps([{"code": "PM3", "points": 2, "detail": "in trans"}]),
           "patient_notes": json.dumps(["phase with a second variant not determined"]),
           "phenotype_match": json.dumps({"share": 0.62, "rank": 1, "genes": 4000, "disease": "EPI1 <epilepsy>", "matched": ["Seizure"]})}
    v = _variant(row, "germline")
    page = _variant_html(v)
    assert "from uncertain to likely pathogenic" in page and "ranks 1 of 4000" in page and "62%" in page
    assert "Considered and not counted: phase with a second variant not determined" in page and "&lt;epilepsy&gt;" in page
    run = {"case": Case(proband="P", hpo=["HP:0001250"], members=[Member("M", "mother", False), Member(None, "father", None)]).to_dict(),
           "patient": {"parentage": {"mother": {"verdict": "confirmed"}}, "evidence_items": {"PM3": 1}}}
    c = _case_summary(run)
    assert c["phenotype_terms"] == ["HP:0001250"] and c["relatives"] == ["mother, unaffected", "father (not sequenced), status not given"]
    assert c["parentage_check"] == ["mother: confirmed"]
    assert "confirmed by a second method" in _patient_limit(run) and "is not used" in _patient_limit({})
    assert _case_summary({}) is None


# ---------------------------------------------------------------- shipped defaults and review findings

def test_no_phenotype_no_patient_evidence_by_default():
    c = Case(proband="P", members=TRIO)
    f = fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF)
    pr = run_case([row(100)], [res()], c, f, rules=R)
    assert codes(pr) == [] and "needs a phenotype that fits the gene" in pr.notes[0][0]
    pr = run_case([row(100, gt="hom", moi=AR)], [res()], Case(proband="P"), rules=R)
    assert codes(pr) == [] and "no phenotype terms were given" in pr.notes[0][0]


def test_calls_without_read_counts_prove_nothing():
    c = Case(proband="P", members=TRIO, parentage="confirmed")
    bare = {"gt": "ref", "dp": None, "alt_reads": None, "vaf": None}
    f = Family(parentage=CONF)
    f.calls[("1", 100, "A", "G")] = {"P": {"gt": "het", "dp": 30, "alt_reads": 15, "vaf": 0.5, "phase": None}, "M": dict(bare), "F": dict(bare)}
    pr = run_case([row(100)], [res()], c, f)
    assert codes(pr) == [] and "possibly de novo" in pr.notes[0][0]
    # a parent's bare "ref" does not set phase either: the pair stays phase unknown (0.5 points with a pathogenic partner)
    f.calls[("1", 200, "A", "G")] = {"P": {"gt": "het", "dp": 30, "alt_reads": 15, "vaf": 0.5, "phase": None},
                                     "M": {"gt": "het", "dp": None, "alt_reads": None, "vaf": None}, "F": dict(bare)}
    rows = [row(100, moi=AR), row(200, moi=AR, csq="stop_gained")]
    pr = run_case(rows, [res(), res("pathogenic", (PM2, LOF))], Case(proband="P", members=TRIO), f)
    assert codes(pr) == [("PM3_Supporting", 1)] and "phase not determined" in pr.evidence[0][0].detail
    # a relative "carrying" the variant on one read is not a carrier
    f2 = fam({100: {"P": "het", "M": ("het", 9, 1), "F": "ref"}, 200: {"P": "het", "M": "ref", "F": ("het", 30, 15)}})
    pr = run_case(rows, [res(), res("pathogenic", (PM2, LOF))], Case(proband="P", members=TRIO), f2)
    assert codes(pr) == [("PM3_Supporting", 1)]


def test_de_novo_needs_parents_stated_unaffected_and_parentage_not_in_doubt():
    f = fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF)
    unstated = Case(proband="P", members=[Member("M", "mother", None), Member("F", "father", False)])
    pr = run_case([row(100)], [res()], unstated, f)
    assert codes(pr) == [] and "does not say whether the parents are unaffected" in pr.notes[0][0]
    doubt = {"mother": {"verdict": "confirmed"}, "father": {"verdict": "doubtful"}}
    pr = run_case([row(100)], [res()], Case(proband="P", members=TRIO), fam({100: {"P": "het", "M": "ref", "F": "ref"}}, doubt))
    assert codes(pr) == []


def test_affected_flags_are_read_as_written():
    c = Case.from_dict({"proband": {"sample": "P", "affected": "no"}, "family": {"mother": {"sample": "M", "affected": "no"},
                                                                               "father": {"sample": "F", "affected": "yes"}}})
    assert c.affected is False and c.parent("mother").affected is False and c.parent("father").affected is True
    with pytest.raises(ValueError):
        Case.from_dict({"family": {"mother": {"sample": "M", "affected": "perhaps"}}})


def test_phased_genotype_without_a_phase_set_is_not_phase():
    from varanno.germline.patient import _phase
    assert _phase(["GT"], "0|1", 1) is None
    assert _phase(["GT", "PS"], "0|1:77", 1) == ("77", 1)
    assert _phase(["GT", "PGT", "PID"], "0|1:0|1:100_A_G", 1) == ("100_A_G", 1)


def test_x_linked_recessive_heterozygous_female_gets_no_phenotype_evidence(bundles):  # noqa: F811
    from varanno.germline.patient import _Ctx, _mode
    for moi, sex, gt, want in (("X-linked recessive", "female", "het", None), ("X-linked dominant", "female", "het", "XL"),
                               ("X-linked recessive", "male", "hom", "XL"), ("X-linked", "female", "hom", "XL"), ("X-linked", "female", "het", None)):
        r = row(100, chrom="X", gt=gt, moi=moi)
        x = _Ctx([r], [res()], Case(proband="P", sex=sex), Family(), R, None)
        assert _mode(x, 0) == want, (moi, sex, gt)


def test_recessive_segregation_counts_siblings_only_and_bs4_spares_dual_mode_genes():
    rows = [row(100, gt="hom", moi=AR)]
    f = fam({100: {"P": ("hom", 30, 30), "M": ("hom", 30, 30), "S": ("hom", 30, 30)}})
    c = Case(proband="P", members=[Member("M", "mother", True), Member("S", "sibling", True)])
    pr = run_case(rows, [res()], c, f)
    assert ("PP1_Moderate", 2) in codes(pr) and any("only siblings" in n for n in pr.notes[0])
    dual = [row(100, moi="Autosomal dominant|Autosomal recessive")]
    c2 = Case(proband="P", members=[Member("M", "mother", True), Member("F", "father", False)])
    pr = run_case(dual, [res()], c2, fam({100: {"P": "het", "M": "ref", "F": "ref"}}))
    assert not any(code == "BS4" for code, _ in codes(pr)) and any("both dominant and recessive" in n for n in pr.notes[0])


def test_two_pathogenic_variants_in_cis_do_not_downgrade_each_other():
    rows = [row(100, moi=AR, csq="stop_gained"), row(200, moi=AR, csq="stop_gained")]
    f = fam({100: {"P": "het", "M": "het", "F": "ref"}, 200: {"P": "het", "M": "het", "F": "ref"}})
    pr = run_case(rows, [res("pathogenic", (PM2, LOF)), res("pathogenic", (PM2, LOF))], Case(proband="P", members=TRIO), f)
    assert codes(pr, 0) == [] and codes(pr, 1) == []


def test_de_novo_gates_from_the_trio_measurement():
    c = Case(proband="P", members=TRIO, parentage="confirmed")
    clean = fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF)
    assert codes(run_case([row(100)], [res()], c, clean)) == [("PS2_Supporting", 1)]
    # allele fraction outside what a heterozygous variant gives, or too few reads
    for kw, word in (({"sample_vaf": 0.24, "sample_alt_reads": 12, "sample_dp": 50}, "allele fraction"),
                     ({"sample_vaf": 0.8, "sample_alt_reads": 40, "sample_dp": 50}, "allele fraction"),
                     ({"sample_vaf": 0.5, "sample_alt_reads": 8, "sample_dp": 16}, "too few reads")):
        pr = run_case([row(100, **kw)], [res()], c, clean)
        assert codes(pr) == [] and word in pr.notes[0][0]
    # the caller's own filter
    flagged = fam({100: {"P": "het", "M": "ref", "F": "ref"}}, CONF)
    flagged.filters[("1", 100, "A", "G")] = "VQSRTrancheSNP99.90to100.00"
    pr = run_case([row(100)], [res()], c, flagged)
    assert codes(pr) == [] and "did not pass the caller's filter" in pr.notes[0][0]
    # two "new" variants side by side are a mapping artefact, not two mutations
    two = fam({100: {"P": "het", "M": "ref", "F": "ref"}, 180: {"P": "het", "M": "ref", "F": "ref"}}, CONF)
    pr = run_case([row(100), row(180, gene="GENE2")], [res(), res()], c, two)
    assert codes(pr, 0) == [] and codes(pr, 1) == [] and "mapping artefact" in pr.notes[0][0]
    # a parent at 18 reads is not deep enough to be called free of it
    shallow = fam({100: {"P": "het", "M": ("ref", 18, 0), "F": "ref"}}, CONF)
    assert codes(run_case([row(100)], [res()], c, shallow)) == []
