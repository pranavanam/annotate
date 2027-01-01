"""Reading gene and variant names out of trial, label and abstract text."""
import pytest

from varanno.evidence.mentions import exact_re, from_row, load_aliases, read_sentence, sentences, target

AL = load_aliases()
T = lambda *a, **k: target(*a, aliases=AL, **k)
V600E = T("BRAF", "p.Val600Glu", "c.1799T>A", "V600E", "15/18", "missense")
G12D = T("KRAS", "p.Gly12Asp", "c.35G>A", "G12D", "2/5", "missense")
L858R = T("EGFR", "p.Leu858Arg", "c.2573T>G", "L858R", "21/28", "missense")
EX19 = T("EGFR", "p.Glu746_Ala750del", "c.2235_2249del", None, "19/28", "inframe_deletion")
BRCA2 = T("BRCA2", "p.Ser1982ArgfsTer22", "c.5946del", None, "11/27", "frameshift", ref="CT", alt="C")
R213 = T("TP53", "p.Arg213Ter", "c.637C>T", "R213*", "6/11", "stop_gained")
HER2INS = T("ERBB2", "p.Ala775_Gly776insTyrValMetAla", "c.2313_2324dup", None, "20/27", "inframe_insertion")


def test_names_of_a_variant():
    assert V600E.kind == "sub" and V600E.protein == ("V600E", "Val600Glu") and V600E.coding == ("1799T>A",)
    assert V600E.search_terms == ["V600E", "Val600Glu", "p.Val600Glu", "c.1799T>A"]
    assert R213.kind == "nonsense" and {"R213*", "R213X", "Arg213Ter"} <= set(R213.protein)
    assert EX19.kind == "inframe_del" and "E746_A750del" in EX19.protein and "E746-A750del" in EX19.protein and EX19.exon == 19
    # the deleted base is spelled out both ways round, since the gene may lie on either strand
    assert BRCA2.kind == "frameshift" and {"5946del", "5946delT", "5946delA"} == set(BRCA2.coding)
    assert HER2INS.kind == "inframe_ins" and HER2INS.protein[0] == "A775_G776insYVMA"
    assert "HER2" in HER2INS.names and "RAS" in G12D.names
    t = from_row({"csq_gene": "BRAF", "csq_hgvs_p": "p.Val600Glu", "csq_hgvs_c": "c.1799T>A", "csq_exon": "15/18", "csq_consequence": "missense"}, AL)
    assert t == V600E and t.label == "BRAF V600E"


def test_full_names_match_as_whole_tokens_only():
    ex = exact_re(V600E)
    for yes in ("BRAF V600E", "BRAFV600E-mutant", "p.V600E", "p.(Val600Glu)", "c.1799T>A", "BRAF 1799T>A", "V600E/K"):
        assert ex.search(yes), yes
    for no in ("V600EK", "AV600E", "c.11799T>A", "c.100+1799T>A", "V600K", "Val600Lys"):
        assert not ex.search(no), no
    assert exact_re(BRCA2).search("BRCA2 c.5946delT (6174delT)") and exact_re(BRCA2).search("p.Ser1982Argfs*22")
    assert exact_re(R213).search("TP53 R213X") and exact_re(R213).search("p.Arg213*")


@pytest.mark.parametrize("t,text,level,negated", [
    (V600E, "Histologically confirmed melanoma with BRAF V600E or V600K mutation.", "variant", False),
    (V600E, "BRAFV600E-mutant colorectal cancer", "variant", False),
    (V600E, "BRAF p.V600E/K/R/D mutation confirmed", "variant", False),
    (V600E, "Documented BRAF V600 mutation", "residue", False),
    (V600E, "BRAF V600K mutation only", "other_alteration", False),
    (V600E, "non-V600 BRAF mutations", "other_alteration", False),
    (V600E, "BRAF fusion-positive tumours", "other_alteration", False),
    (V600E, "activating mutations of the BRAF gene", "gene_mutation", False),
    (V600E, "Prior treatment with a BRAF inhibitor", "gene_named", False),
    (V600E, "No prior targeted therapy targeting BRAF and/or MEK.", "gene_named", False),
    (V600E, "Subjects must have received a BRAF inhibitor for BRAF V600E mutant melanoma.", "variant", False),
    (V600E, "Not previously treated, with BRAF V600E mutation", "variant", False),
    (V600E, "No prior chemotherapy and BRAF V600E mutation", "variant", False),
    (V600E, "BRAF mutant or wild type allowed (mutations status not necessary for enrollment)", "gene_mutation", False),
    # asking for the absence of the alteration
    (V600E, "Patients must be BRAF wild-type.", "gene_named", True),
    (V600E, "KRAS, NRAS and BRAF wild-type", "gene_named", True),
    (V600E, "No known BRAF mutation", "gene_mutation", True),
    (V600E, "without a BRAF V600E mutation", "variant", True),
    (V600E, "BRAF V600E mutation status is negative", "variant", True),
    (V600E, "Excluded: patients with BRAF V600E", "variant", True),
    (V600E, "Documentation of absence of actionable driver mutation (ie, ALK rearrangement, BRAF V600E mutation, EGFR-activating mutations)", "variant", True),
    (V600E, "Participant must have no known presence of the gene that encodes the protein B-Raf (BRAF) V600E mutation per local testing.", "variant", True),
    (V600E, "Patients with known EGFR sensitizing mutations, ALK gene fusion, or BRAF V600E mutation are not eligible", "variant", True),
    (G12D, "KRAS G12C mutation", "other_alteration", False),
    (G12D, "KRAS G13D", "other_alteration", False),
    (G12D, "KRAS mutation (e.g., G12C)", "gene_mutation", False),
    (G12D, "KRAS G12C, G12D, or G12V mutation", "variant", False),
    (G12D, "KRAS G12X", "residue", False),
    (G12D, "mutations in KRAS codon 12 or 13", "residue", False),
    (G12D, "RAS wild-type colorectal cancer", "gene_named", True),
    (G12D, "Prior treatment with KRAS G12D targeted therapy.", "gene_named", False),
    (G12D, "A Study of Drug With or Without Bevacizumab as First Line Treatment in RAS G12D-Mutated Metastatic Cancer", "variant", False),
    (G12D, "previously treated with an anti-VEGF therapy, and, if RAS wild-type, an anti-EGFR therapy", "gene_named", False),
    (L858R, "EGFR exon 19 deletion or exon 21 L858R substitution mutations", "variant", False),
    (L858R, "EGFR exon 20 insertion mutations", "other_alteration", False),
    (L858R, "EGFR mutation-positive or ALK-negative NSCLC", "gene_mutation", False),
    (L858R, "non-squamous NSCLC with EGFR sensitizing mutation", "gene_mutation", False),
    (L858R, "amplification of EGFR", "other_alteration", False),
    (L858R, "with no sensitizing epidermal growth factor receptor (EGFR) mutation or ALK genomic tumor aberrations", "gene_mutation", True),
    (L858R, "Participants must have documented negative test results for EGFR (eg, exon 19 deletion or exon 21 L858R)", "variant", True),
    (EX19, "EGFR exon 19 deletions or exon 21 (L858R) substitution", "exon_class", False),
    (EX19, "EGFR ex19del", "exon_class", False),
    (EX19, "EGFR E746_A750del", "variant", False),
    (EX19, "EGFR L858R", "other_alteration", False),
    (BRCA2, "deleterious germline BRCA1/2 mutation", "gene_mutation", False),
    (BRCA2, "gBRCAm HER2-negative breast cancer", "gene_mutation", False),
    (BRCA2, "HER2-negative breast cancer with BRCA2 mutation", "gene_mutation", False),
    (BRCA2, "BRCA1/2 wild type", "gene_named", True),
    (R213, "TP53 R213X nonsense mutation", "variant", False),
    (R213, "p53 wild-type tumours", "gene_named", True),
    (HER2INS, "HER2 exon 20 insertion mutations", "exon_class", False),
    (HER2INS, "HER2-positive (IHC 3+) breast cancer", "other_alteration", False),
    (HER2INS, "adults with ER+, HER2-, ESR1-mutated breast cancer", "other_alteration", False),
    (HER2INS, "HER2 mutation", "gene_mutation", False),
])
def test_reading_a_sentence(t, text, level, negated):
    m = read_sentence(text, t)
    assert m is not None and (m.level, m.negated) == (level, negated), (m.level, m.negated, m.detail)


def test_sentences_without_the_gene_say_nothing():
    assert read_sentence("Melanoma with a V600E mutation", G12D) is None
    assert read_sentence("METTL3 and KITLG expression", T("MET")) is None
    assert read_sentence("patients met the criteria", T("MET")) is None


def test_a_status_word_counts_as_a_statement_about_mutations():
    # "BRAF wild-type" has no mutation word, yet it must outrank a passing mention
    assert read_sentence("Patients must be BRAF wild-type.", V600E).rank == 3
    assert read_sentence("Prior treatment with a BRAF inhibitor", V600E).rank == 1


def test_sentence_splitting_keeps_abbreviations_and_glued_headings():
    s = sentences("Inclusion:\n* Age >= 18. ECOG 0-1 (e.g. fit). BRAF V600E.\n- No CNS disease")
    assert s == ["Inclusion:", "Age >= 18.", "ECOG 0-1 (e.g. fit).", "BRAF V600E.", "No CNS disease"]
    assert sentences("a case-control study.MethodsWe genotyped ten variants.") == ["a case-control study.", "MethodsWe genotyped ten variants."]


def test_a_gene_symbol_is_not_read_as_a_protein_change():
    t = target("PIK3CA", aa_change="H1047R", aliases={})
    m = read_sentence("Indicated for HER2-negative breast cancer with a PIK3CA mutation", t)
    assert m.level == "gene_mutation" and not m.negated                 # "K3C" inside the symbol is not another variant
    assert read_sentence("Tumours with PIK3CA E545K are eligible", t).level == "other_alteration"
    assert read_sentence("patients with TP53 mutation who are not eligible for any other therapy", target("TP53", aa_change="R175H", aliases={})).negated is False
