"""Copy number and fusion events: readers, thresholds, CIViC matching."""
from pathlib import Path

import pytest

from varanno.somatic import structural as sv
from varanno.somatic.engine import Knowledge, load_rules

RULES = load_rules()
SPANS = {"ERBB2": ("17", 1000, 2000), "CDKN2A": ("9", 500, 900), "EGFR": ("7", 100, 300)}


def test_cnvkit_and_gatk_files_are_read(tmp_path):
    a = tmp_path / "t.call.cns"
    a.write_text("chromosome\tstart\tend\tgene\tlog2\tcn\tdepth\tprobes\tweight\nchr17\t900\t2100\tERBB2\t2.4\t11\t900\t40\t30\n9\t400\t600\tCDKN2A\t-3.1\t0\t12\t20\t15\n")
    caller, segs = sv.read_segments(a)
    assert caller == "CNVkit" and {k: v for k, v in segs[0].items() if k != "genes"} == {"chrom": "17", "start": 900, "end": 2100, "log2": 2.4, "cn": 11}
    b = tmp_path / "t.called.seg"
    b.write_text("@HD\tVN:1.6\n@SQ\tSN:chr17\tLN:83257441\nCONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO\tCALL\nchr17\t900\t2100\t40\t1.8\t+\n")
    caller, segs = sv.read_segments(b)
    assert caller == "GATK ModelSegments" and segs == [{"chrom": "17", "start": 900, "end": 2100, "log2": 1.8, "cn": None, "genes": []}]
    c = tmp_path / "other.tsv"
    c.write_text("a\tb\n1\t2\n")
    with pytest.raises(ValueError):
        sv.read_segments(c)


def test_amplification_and_deep_deletion_thresholds():
    seg = lambda c, s, e, l2, cn=None: {"chrom": c, "start": s, "end": e, "log2": l2, "cn": cn}
    ev = sv.copy_number_events([seg("17", 900, 2100, 2.4, 11), seg("9", 850, 2000, -3.0, 0), seg("7", 1, 500, 0.4, 3)], SPANS, RULES)
    assert {(e["gene"], e["type"]) for e in ev} == {("ERBB2", "amplification"), ("CDKN2A", "deletion")}      # a deletion touching the gene counts
    # without absolute copies the log2 thresholds decide
    assert [e["gene"] for e in sv.copy_number_events([seg("17", 900, 2100, 1.2), seg("7", 1, 500, 0.9), seg("9", 1, 999, -1.0)], SPANS, RULES)] == ["ERBB2"]
    # copies win over log2 when the caller gives them: 5 copies is a gain, not an amplification
    assert sv.copy_number_events([seg("17", 900, 2100, 1.3, 5)], SPANS, RULES) == []
    # an amplified segment covering under half of the gene does not amplify it
    assert sv.copy_number_events([seg("17", 1800, 2100, 2.4, 11)], SPANS, RULES) == []


def test_arriba_and_star_fusion_files_are_read(tmp_path):
    a = tmp_path / "fusions.tsv"
    a.write_text("#gene1\tgene2\tstrand1(gene/fusion)\tstrand2(gene/fusion)\tbreakpoint1\tbreakpoint2\tsite1\tsite2\ttype\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tcoverage1\tcoverage2\tconfidence\treading_frame\n"
                 "EML4\tALK\t+/+\t-/-\t2:42295516\t2:29223528\tCDS\tCDS\tinversion\t14\t9\t6\t80\t90\thigh\tin-frame\n"
                 "AAA\tBBB\t+/+\t+/+\t1:1\t1:9\tCDS\tCDS\tdeletion\t1\t0\t0\t9\t9\tlow\tout-of-frame\n"
                 "CCC(100),DDD(200)\tEEE\t+/+\t+/+\t1:1\t1:9\tintergenic\tCDS\tdeletion\t9\t9\t9\t9\t9\thigh\t.\n")
    caller, f = sv.read_fusions(a)
    assert caller == "Arriba" and f[0]["gene5"] == "EML4" and f[0]["gene3"] == "ALK" and f[0]["reads"] == 29 and f[0]["in_frame"] is True
    assert f[1]["in_frame"] is False and f[2]["in_frame"] is None
    keep, dropped = sv.fusion_events(f, RULES)
    assert [(e["gene5"], e["gene3"]) for e in keep] == [("EML4", "ALK")] and dropped == 2     # low support, and an end between genes
    b = tmp_path / "star-fusion.tsv"
    b.write_text("#FusionName\tJunctionReadCount\tSpanningFragCount\test_J\test_S\tSpliceType\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\tPROT_FUSION_TYPE\n"
                 "BCR--ABL1\t20\t7\t20\t7\tONLY_REF_SPLICE\tBCR^ENSG00000186716.21\tchr22:23290413:+\tABL1^ENSG00000097007.19\tchr9:130854064:+\tINFRAME\n")
    caller, f = sv.read_fusions(b)
    assert caller == "STAR-Fusion" and (f[0]["gene5"], f[0]["gene3"], f[0]["reads"], f[0]["in_frame"]) == ("BCR", "ABL1", 27, True)


def test_civic_profile_names_are_understood():
    p = sv.parse_structural_profile
    assert p("EML4::ALK Fusion") == {"type": "fusion", "gene5": "EML4", "gene3": "ALK"}
    assert p("v::ALK Fusion") == {"type": "fusion", "gene5": None, "gene3": "ALK"}
    assert p("KMT2A::v Fusion") == {"type": "fusion", "gene5": "KMT2A", "gene3": None}
    assert p("ALK Fusion") == {"type": "fusion", "either": "ALK"} and p("RET Rearrangement")["either"] == "RET"
    assert p("ERBB2 Amplification") == {"type": "amplification", "gene": "ERBB2"}
    assert p("CDKN2A Deletion")["loose"] is False and p("PTEN Loss")["loose"] is True
    assert p("BCR::ABL1 Fusion AND ABL1 T315I") is None          # needs the point mutation as well
    assert p("BRAF V600E") is None and p("ERBB2 Overexpression") is None


def _ev(profile, level="A", disease="Lung Non-small Cell Carcinoma", record="EID1"):
    return {"record": record, "kind": "evidence", "profile": profile, "evidence_type": "PREDICTIVE", "direction": "SUPPORTS", "level": level,
            "significance": "SENSITIVITYRESPONSE", "rating": 4, "disease": disease, "doid": None, "therapies": "Drug", "amp_level": None,
            "link": "https://civicdb.org/evidence/1", "sv": sv.parse_structural_profile(profile)}


def test_events_are_tiered_from_matching_evidence():
    kb = Knowledge([], [])
    ev = [_ev("v::ALK Fusion"), _ev("ERBB2 Amplification", "B", "Breast Cancer", "EID2"), _ev("PTEN Loss", "C", "Melanoma", "EID3"), _ev("ROS1 Fusion", record="EID4")]
    fus = {"type": "fusion", "gene5": "EML4", "gene3": "ALK", "in_frame": True}
    assert sv.tier_event(fus, ev, kb, RULES, "lung non-small cell carcinoma").tier == "I-A"
    assert sv.tier_event(fus, ev, kb, RULES, "melanoma").tier == "II-C"                       # same evidence, another tumour type
    assert sv.tier_event({"type": "fusion", "gene5": "ALK", "gene3": "EML4", "in_frame": True}, ev, kb, RULES, None).tier == "III"   # ALK must be the 3' gene
    assert sv.tier_event({"type": "fusion", "gene5": "CD74", "gene3": "ROS1", "in_frame": None}, ev, kb, RULES, None).tier == "I-A"
    out = sv.tier_event(fus | {"in_frame": False}, ev, kb, RULES, None)
    assert out.tier == "III" and "out of frame" in out.basis
    assert sv.tier_event({"type": "amplification", "gene": "ERBB2"}, ev, kb, RULES, "breast cancer").tier == "I-B"
    assert sv.tier_event({"type": "deletion", "gene": "ERBB2"}, ev, kb, RULES, None).tier == "III"      # a deletion is not an amplification
    loss = sv.tier_event({"type": "deletion", "gene": "PTEN"}, ev, kb, RULES, "melanoma")
    assert loss.tier == "II-D" and "confirm" in loss.basis


def test_purity_turns_a_diluted_ratio_back_into_tumour_copies():
    import math
    # 10 copies in a 30% pure diploid tumour: the sample averages 0.3*10 + 0.7*2 = 4.4 copies
    log2 = math.log2(4.4 / 2)
    assert round(sv.tumour_copies(log2, 0.3), 6) == 10
    assert sv.tumour_copies(math.log2(0.7), 0.3) == 0                     # both copies lost in 30% of the cells
    assert round(sv.tumour_copies(1.0, 1.0), 6) == 4
    seg = {"chrom": "17", "start": 900, "end": 2100, "log2": log2, "cn": None}
    faint = seg | {"log2": math.log2((0.3 * 7 + 0.7 * 2) / 2)}             # 7 copies at 30% purity: log2 0.81
    assert sv.copy_number_events([faint], SPANS, RULES) == []              # missed without purity
    ev = sv.copy_number_events(sv.apply_purity([faint], 0.3), SPANS, RULES)
    assert [(e["gene"], e["type"], e["copies"]) for e in ev] == [("ERBB2", "amplification", 7)]
    deep = {"chrom": "9", "start": 400, "end": 600, "log2": math.log2(0.7), "cn": None}     # log2 -0.51
    assert sv.copy_number_events([deep], SPANS, RULES) == []
    assert [e["type"] for e in sv.copy_number_events(sv.apply_purity([deep], 0.3), SPANS, RULES)] == ["deletion"]
    called = seg | {"cn": 3}
    assert sv.apply_purity([called], 0.3)[0]["cn"] == 3                    # the caller's own copies are kept
    with pytest.raises(ValueError):
        sv.apply_purity([seg], 0.01)


def test_a_male_x_chromosome_is_not_a_deleted_chromosome():
    """CNVkit shows a male's single X at about log2 -1. With a purity of 0.5
    the purity arithmetic turned that into zero copies, and every tumour
    suppressor on X was listed as deleted (audit, January 2027)."""
    rules = load_rules()
    spans = {"KDM6A": ("X", 1000, 2000), "PTEN": ("10", 1000, 2000)}
    segs = [{"chrom": "X", "start": 1, "end": 5000, "log2": -1.0, "cn": None},
            {"chrom": "10", "start": 1, "end": 5000, "log2": -1.0, "cn": None}]
    ev = sv.copy_number_events(sv.apply_purity(segs, 0.5), spans, rules)
    assert [(e["gene"], e["type"]) for e in ev] == [("PTEN", "deletion")]
    # a very low ratio on X without purity: still not called, the sex is unknown
    assert sv.copy_number_events([{"chrom": "X", "start": 1, "end": 5000, "log2": -3.0, "cn": None}], spans, rules) == []
    # the caller's own zero copies are trusted
    ev = sv.copy_number_events([{"chrom": "X", "start": 1, "end": 5000, "log2": -3.0, "cn": 0}], spans, rules)
    assert [(e["gene"], e["type"]) for e in ev] == [("KDM6A", "deletion")]


PUBLIC = Path(__file__).parent / "data" / "public"


def test_readers_take_the_callers_own_example_files():
    caller, segs = sv.read_segments(PUBLIC / "cnvkit_tr95t.cns")
    assert caller == "CNVkit" and len(segs) == 124 and segs[0]["genes"] == ["SSU72", "PLCH2"]
    caller, segs = sv.read_segments(PUBLIC / "gatk_segments.seg")
    assert caller == "GATK ModelSegments" and len(segs) == 4 and segs[0]["log2"] == 1.0
    caller, fus = sv.read_fusions(PUBLIC / "arriba_fusions.tsv")
    assert caller == "Arriba" and [(f["gene5"], f["gene3"], f["reads"], f["in_frame"]) for f in fus] == [("BCR", "ABL1", 11, True)]


def test_a_file_on_another_genome_build_is_refused():
    spans = {f"G{i}": ("1", i * 1000, i * 1000 + 500) for i in range(60)}
    right = [{"chrom": "1", "start": i * 10000, "end": i * 10000 + 9999, "genes": [f"G{i * 10}", f"G{i * 10 + 5}", f"G{i * 10 + 9}"]} for i in range(6)]
    assert sv.build_check(right, spans) == (12, 12)
    rules = {"copy_number": {"build_check": {"min_genes": 10, "min_agreement": 0.97}}}
    assert "12 of 12" in sv._same_build(right, spans, "x.cns", rules)
    moved = [s | {"start": s["start"] + 3000, "end": s["end"] + 3000} for s in right]
    with pytest.raises(ValueError, match="another genome build"):
        sv._same_build(moved, spans, "x.cns", rules)
    assert sv._same_build(right[:1], spans, "x.cns", rules) is None          # too few genes to judge


def test_breakpoints_outside_their_gene_are_counted():
    spans = {"BCR": ("22", 23180000, 23320000), "ABL1": ("9", 130710000, 130890000)}
    _, fus = sv.read_fusions(PUBLIC / "arriba_fusions.tsv")          # GRCh37 positions
    assert sv.breakpoints_off_gene(fus, spans) == (2, 2)
    here = [{"gene5": "BCR", "gene3": "ABL1", "breakpoint5": "chr22:23290000", "breakpoint3": "chr9:130720000"}]
    assert sv.breakpoints_off_gene(here, spans) == (2, 0)
