import json

import pytest

from varanno.germline.engine import load_rules as germline_rules
from varanno.ingest.civic import ingest, parse_profile
from varanno.somatic.engine import Knowledge, load_rules, matches, oncogenicity, same_tumour, tier

R, G = load_rules(), germline_rules()


@pytest.mark.parametrize("name,mt,aa,codons,exon", [
    ("BRAF V600E", "aa_sub", "V600E", [600], None),
    ("VHL R167W (c.499C>T)", "aa_sub", "R167W", [167], None),
    ("VHL R161* (c.481C>T)", "aa_sub", "R161*", [161], None),
    ("DNMT3A R882", "codon", None, [882], None),
    ("KRAS G12/G13", "codons", None, [12, 13], None),
    ("NPM1 W288FS", "frameshift", None, [288], None),
    ("KIT Exon 11 Mutation", "exon", None, None, 11),
    ("EGFR Exon 19 Deletion", "exon_deletion", None, None, 19),
    ("ERBB2 Exon 20 Insertion", "exon_insertion", None, None, 20),
    ("KRAS Mutation", "gene", None, None, None),
    ("PTEN Loss-of-function", "lof", None, None, None),
    ("ERBB2 Amplification", "other", None, None, None),
    ("EML4::ALK Fusion", "other", None, None, None),
    ("EGFR L858R AND EGFR T790M", "other", None, None, None),
])
def test_profile_parsing(name, mt, aa, codons, exon):
    p = parse_profile(name)
    assert (p["match_type"], p["aa_change"], p["codons"], p["exon"]) == (mt, aa, codons, exon)


def ev(profile, level="A", typ="PREDICTIVE", disease="Melanoma", record="EID1", direction="SUPPORTS", **kw):
    p = parse_profile(profile)
    return {"record": record, "kind": "evidence", "gene": p["gene"], "profile": profile, "match_type": p["match_type"],
            "aa_change": p["aa_change"], "codons": p["codons"], "exon": p["exon"], "evidence_type": typ, "level": level,
            "direction": direction, "significance": "SENSITIVITYRESPONSE", "rating": 4, "origin": "SOMATIC",
            "disease": disease, "doid": None, "therapies": "Vemurafenib", "amp_level": None, "citation": None, "link": None} | kw


KNOWN = [{"gene": "BRAF", "protein_pos": 600, "aa_change": "V600E", "consequence": "missense", "chrom": "7", "pos": 140753336,
          "ref": "A", "alt": "T", "source": "clinvar", "record": "VCV13961", "strength": "oncogenic"}]
KB = Knowledge([ev("BRAF V600E"), ev("BRAF V600", level="B", record="EID2"), ev("KRAS Mutation", level="B", record="EID3", disease="Colorectal Cancer"),
                ev("PTEN Loss-of-function", level="D", record="EID4", disease="Glioblastoma"),
                ev("EGFR Exon 19 Deletion", record="EID5", disease="Lung Non-small Cell Carcinoma"),
                ev("BRAF V600E", record="EID6", direction="DOES_NOT_SUPPORT")], KNOWN)
V600E = {"chrom": "7", "pos": 140753336, "ref": "A", "alt": "T", "csq_gene": "BRAF", "csq_consequence": "missense",
         "csq_aa_change": "V600E", "csq_protein_pos": 600, "generoles_oncogene": True}


def test_exact_and_codon_matches():
    got = {(r["record"], how) for r, how in matches(V600E, KB, R)}
    assert got == {("EID1", "exact"), ("EID2", "category"), ("EID6", "exact")}
    v600k = V600E | {"csq_aa_change": "V600K", "ref": "AC", "alt": "TT"}
    assert {r["record"] for r, _ in matches(v600k, KB, R)} == {"EID2"}


def test_gene_wide_profile_needs_a_protein_change():
    assert matches({"csq_gene": "KRAS", "csq_consequence": "synonymous"}, KB, R) == []
    assert len(matches({"csq_gene": "KRAS", "csq_consequence": "missense", "csq_aa_change": "A59T", "csq_protein_pos": 59}, KB, R)) == 1


def test_exon_deletion_profile():
    row = {"csq_gene": "EGFR", "csq_consequence": "inframe_deletion", "csq_exon": "19/28"}
    assert [r["record"] for r, _ in matches(row, KB, R)] == ["EID5"]
    assert matches(row | {"csq_exon": "20/28"}, KB, R) == []
    assert matches(row | {"csq_consequence": "missense"}, KB, R) == []


def test_tier_depends_on_tumour_type():
    o = oncogenicity(V600E, KB, R, G)
    assert tier(V600E, KB, R, o, "melanoma").tier == "I-A"
    assert tier(V600E, KB, R, o, "Skin Melanoma").tier == "I-A"
    assert tier(V600E, KB, R, o, "colorectal cancer").tier == "II-C"
    t = tier(V600E, KB, R, o)
    assert t.tier == "I-A" and "no tumour type given" in t.basis
    # evidence that does not support the association never sets the tier
    assert all(r["record"] != "EID6" for r in t.records)


def test_no_evidence_is_tier_three_and_benign_is_tier_four():
    row = {"csq_gene": "TTN", "csq_consequence": "missense"}
    o = oncogenicity(row, KB, R, G)
    assert tier(row, KB, R, o).tier == "III"
    common = {"csq_gene": "KRAS", "csq_consequence": "missense", "max_af": 0.2}
    o = oncogenicity(common, KB, R, G, have_frequency_data=True)
    assert o.classification == "benign" and [e.code for e in o.evidence] == ["SBVS1"]
    assert tier(common, KB, R, o, "colorectal cancer").tier == "IV"


def test_same_protein_change_counts_only_from_another_variant():
    # the known record itself: no OS1
    assert [e.code for e in oncogenicity(V600E, KB, R, G).evidence] == []
    other = V600E | {"ref": "AC", "alt": "TT"}       # another nucleotide change giving V600E
    assert [(e.code, e.points) for e in oncogenicity(other, KB, R, G).evidence] == [("OS1", 4)]
    v600k = other | {"csq_aa_change": "V600K"}
    assert [(e.code, e.points) for e in oncogenicity(v600k, KB, R, G).evidence] == [("OM4", 2)]


def test_null_variant_in_tumour_suppressor():
    row = {"csq_gene": "PTEN", "csq_consequence": "stop_gained", "csq_lof_type": "nonsense", "csq_nmd": "predicted", "generoles_tsg": True}
    o = oncogenicity(row, KB, R, G, have_frequency_data=True)
    assert [(e.code, e.points) for e in o.evidence] == [("OP4", 1), ("OVS1", 8)] and o.classification == "likely_oncogenic"
    assert tier(row, KB, R, o, "glioblastoma").tier == "II-D"
    # the same change in a gene with no tumour-suppressor role gets no OVS1
    o = oncogenicity(row | {"generoles_tsg": False}, KB, R, G)
    assert o.evidence == []


def test_predictor_alone_stays_uncertain():
    row = {"csq_gene": "X", "csq_consequence": "missense", "alphamissense_am_pathogenicity": 0.01}
    o = oncogenicity(row, KB, R, G)
    assert [e.code for e in o.evidence] == ["SBP1"] and o.classification == "uncertain"


@pytest.mark.parametrize("a,b,want", [("melanoma", "Skin Melanoma", True), ("Lung adenocarcinoma", "Lung Adenocarcinoma", True),
                                      ("colorectal cancer", "Colorectal Cancer", True), ("breast cancer", "Melanoma", False),
                                      (None, "Melanoma", False)])
def test_same_tumour(a, b, want):
    assert same_tumour(a, b) is want


def test_civic_ingest_keeps_accepted_only(tmp_path):
    recs = [
        {"name": "EID1", "status": "ACCEPTED", "evidenceLevel": "A", "evidenceType": "PREDICTIVE", "evidenceDirection": "SUPPORTS",
         "significance": "SENSITIVITYRESPONSE", "evidenceRating": 5, "variantOrigin": "SOMATIC", "link": "https://civicdb.org/evidence/1",
         "disease": {"name": "Melanoma", "doid": "1909"}, "therapies": [{"name": "Vemurafenib"}],
         "molecularProfile": {"name": "BRAF V600E"}, "source": {"citation": "Chapman et al., 2011"}},
        {"name": "EID2", "status": "SUBMITTED", "evidenceType": "PREDICTIVE", "molecularProfile": {"name": "BRAF V600K"}},
        {"name": "AID7", "status": "ACCEPTED", "assertionType": "PREDICTIVE", "assertionDirection": "SUPPORTS", "ampLevel": "TIER_I_LEVEL_A",
         "significance": "SENSITIVITYRESPONSE", "disease": {"name": "Melanoma"}, "therapies": [], "molecularProfile": {"name": "BRAF V600E"}},
    ]
    f = tmp_path / "civic.jsonl"
    f.write_text("\n".join(json.dumps(r) for r in recs))
    m = ingest(f, tmp_path / "b", "test")
    assert (m["rows"], m["not_accepted_skipped"], m["matchable_to_small_variants"], m["key"]) == (2, 1, 2, "profile")
    kb = Knowledge.load(tmp_path / "b" / "civic" / "test" / "data.parquet")
    o = oncogenicity(V600E, kb, R, G)
    assert tier(V600E, kb, R, o, "melanoma").tier == "I-A"


def test_hotspot_evidence_from_recurrence_counts():
    rec = [{"gene": "BRAF", "protein_pos": 600, "aa_change": "V600E", "mutation_type": "Missense_Mutation", "samples": 800},
           {"gene": "BRAF", "protein_pos": 600, "aa_change": "V600K", "mutation_type": "Missense_Mutation", "samples": 49},
           {"gene": "BRAF", "protein_pos": 600, "aa_change": "V600R", "mutation_type": "Missense_Mutation", "samples": 3},
           {"gene": "BRAF", "protein_pos": 469, "aa_change": "G469A", "mutation_type": "Missense_Mutation", "samples": 30},
           {"gene": "BRAF", "protein_pos": 469, "aa_change": "G469V", "mutation_type": "Missense_Mutation", "samples": 4}]
    kb = Knowledge([], [], rec)
    row = lambda aa, pos: {"csq_gene": "BRAF", "csq_consequence": "missense", "csq_aa_change": aa, "csq_protein_pos": pos}
    code = lambda aa, pos: [(e.code, e.points) for e in oncogenicity(row(aa, pos), kb, R, G).evidence]
    assert code("V600E", 600) == [("OS3", 4)]
    assert code("V600R", 600) == [("OP3", 1)]          # rare change at a hot residue
    assert code("G469A", 469) == [("OM3", 2)]          # recurrent change, residue under 50
    assert code("G469V", 469) == [("OP3", 1)]
    assert code("A100T", 100) == []
    # OS1 and OS3 are not counted together
    kb2 = Knowledge([], KNOWN, rec)
    other = V600E | {"ref": "AC", "alt": "TT"}
    assert [e.code for e in oncogenicity(other, kb2, R, G).evidence] == ["OS1"]


def test_recurrence_ingest_and_licence_gate(tmp_path):
    from varanno.ingest import recurrence
    from varanno.somatic.run import load_knowledge
    f = tmp_path / "c.jsonl"
    f.write_text(json.dumps({"gene": "BRAF", "changes": [["V600E", "Missense_Mutation", 600, 804], ["X1_splice", "Splice_Site", 1, 9]]}) + "\n")
    m = recurrence.ingest(f, tmp_path / "b", "msk_met", "2021", 25775)
    assert (m["rows"], m["commercial_use"], m["content"]) == (1, "confirm", "recurrence")
    assert load_knowledge(tmp_path / "b", "commercial").recurrence == {}
    assert load_knowledge(tmp_path / "b", "research").recurrence == {"BRAF": {600: {"V600E": 804}}}


def test_gene_roles_by_the_twenty_twenty_rule(tmp_path):
    import pyarrow.parquet as pq
    from varanno.somatic.run import load_knowledge
    from varanno.ingest import recurrence
    genes = [
        {"gene": "TSG1", "changes": [["R10*", "Nonsense_Mutation", 10, 30], ["A5T", "Missense_Mutation", 5, 40]]},
        {"gene": "ONC1", "changes": [["G12D", "Missense_Mutation", 12, 80], ["A50T", "Missense_Mutation", 50, 3], ["Q9*", "Nonsense_Mutation", 9, 1]]},
        {"gene": "QUIET", "changes": [["A5T", "Missense_Mutation", 5, 2], ["Q9*", "Nonsense_Mutation", 9, 1]]},
    ]
    f = tmp_path / "c.jsonl"
    f.write_text("\n".join(json.dumps(g) for g in genes))
    m = recurrence.derive_roles(f, tmp_path / "b", "v")
    assert (m["tsg"], m["oncogene"], m["commercial_use"], m["key"]) == (1, 1, "confirm", "gene")
    rows = {r["gene"]: (r["tsg"], r["oncogene"]) for r in pq.read_table(tmp_path / "b/cohort_roles/v/data.parquet").to_pylist()}
    assert rows == {"TSG1": (True, False), "ONC1": (False, True)}
    # the engine accepts a cohort-derived role when it was annotated
    row = {"csq_gene": "TSG1", "csq_lof_type": "nonsense", "csq_nmd": "predicted", "cohort_roles_tsg": True}
    assert [e.code for e in oncogenicity(row, KB, R, G).evidence] == ["OVS1"]


def test_open_cohort_counts_from_calls_reach_the_commercial_profile(tmp_path):
    """Per-tumour calls -> counts on our own transcript -> hotspot data the commercial profile may use."""
    from tests.test_consequence import build, gpos
    from varanno.consequence import revcomp
    from varanno.ingest import recurrence
    gm, g, row = build("+")
    import pyarrow as pa
    import pyarrow.parquet as pq
    from varanno.somatic.run import load_knowledge
    models = tmp_path / "gm.parquet"
    from varanno.ingest.genemodels import SCHEMA
    pq.write_table(pa.Table.from_pylist([{k: row.get(k) for k in SCHEMA.names}], schema=SCHEMA), models)
    p = gpos(row, 30)                         # first base of codon 11
    alt = "A" if g[p - 1] != "A" else "C"
    want = gm.annotate("1", p, g[p - 1], alt)
    calls = tmp_path / "calls.tsv"
    # the same change in three tumours, one of them reported twice; a deletion written the GDC way
    lines = [f"chr1\t{p}\t{g[p - 1]}\t{alt}\tcase{i}" for i in (1, 2, 3, 3)] + [f"chr1\t{p}\t{g[p - 1]}\t-\tcase9"]
    calls.write_text("\n".join(lines) + "\n")
    out = tmp_path / "counts.jsonl"
    s = recurrence.from_occurrences(calls, models, out)
    assert s["genes"] == 1 and s["cases_with_a_mutation"] == 4
    import json
    changes = {c[0]: c for c in json.loads(out.read_text())["changes"]}
    assert changes[want.aa_change][1:] == ["Missense_Mutation", 11, 3]
    assert any(c[1] == "Frame_Shift_Del" for c in changes.values())
    m = recurrence.ingest(out, tmp_path / "b", "tcga", "t", 4)
    assert m["commercial_use"] == "yes"
    assert load_knowledge(tmp_path / "b", "commercial").recurrence == {"GENE1": {11: {want.aa_change: 3}}}
    # a second cohort is added to the first where the profile allows it
    f = tmp_path / "m.jsonl"
    f.write_text(json.dumps({"gene": "GENE1", "changes": [[want.aa_change, "Missense_Mutation", 11, 5]]}) + "\n")
    recurrence.ingest(f, tmp_path / "b", "msk_met", "2021", 10)
    assert load_knowledge(tmp_path / "b", "research").recurrence["GENE1"][11][want.aa_change] == 8
    assert load_knowledge(tmp_path / "b", "commercial").recurrence["GENE1"][11][want.aa_change] == 3
    r = recurrence.derive_roles(out, tmp_path / "b", "t", source="tcga_roles", min_truncating=1)
    assert r["commercial_use"] == "yes"


def test_functional_evidence_from_civic_gives_os2():
    item = lambda rec, sig, direction="SUPPORTS": {"record": rec, "gene": "BRAF", "match_type": "aa_sub", "aa_change": "V600E",
                                                    "evidence_type": "FUNCTIONAL", "direction": direction, "significance": sig}
    row = {"csq_gene": "BRAF", "csq_consequence": "missense", "csq_aa_change": "V600E", "csq_protein_pos": 600}
    code = lambda civic, r=row: [(e.code, e.points) for e in oncogenicity(r, Knowledge(civic, []), R, G).evidence]
    assert code([item("EID1", "GAIN_OF_FUNCTION")]) == [("OS2_Moderate", 2)]
    assert code([item("EID1", "GAIN_OF_FUNCTION"), item("EID2", "NEOMORPHIC")]) == [("OS2", 4)]
    assert code([item("EID1", "GAIN_OF_FUNCTION"), item("EID1", "GAIN_OF_FUNCTION")]) == [("OS2_Moderate", 2)]   # one record twice
    assert code([item("EID1", "GAIN_OF_FUNCTION", "DOES_NOT_SUPPORT")]) == []
    assert code([item("EID1", "UNALTERED_FUNCTION")]) == []
    # loss of function counts only in a tumour suppressor
    assert code([item("EID1", "LOSS_OF_FUNCTION")]) == []
    assert code([item("EID1", "LOSS_OF_FUNCTION")], row | {"generoles_tsg": True}) == [("OS2_Moderate", 2)]
    assert code([item("EID1", "GAIN_OF_FUNCTION")], row | {"csq_aa_change": "V600K"}) == []


def test_gene_roles_are_read_from_every_role_source():
    lof = {"csq_gene": "TSG1", "csq_lof_type": "nonsense", "csq_nmd": "predicted"}
    code = lambda r: [e.code for e in oncogenicity(r, Knowledge([], []), R, G).evidence]
    assert code(lof) == [] and code(lof | {"tcga_roles_tsg": True}) == ["OVS1"] and code(lof | {"cohort_roles_tsg": True}) == ["OVS1"]
