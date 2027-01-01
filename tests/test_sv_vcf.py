"""Structural variant VCFs: each caller's way of writing a junction, and what the junction does to genes.

The records are written here in each caller's format (the callers' own example
files are GPL or unlicensed and are not copied into the repository; they are
run by benchmarks/sv_public_files.py)."""
import pytest

from varanno.germline.cnv import Dosage, Gene
from varanno.somatic import structural as st
from varanno.somatic import sv_vcf as sv
from varanno.somatic.engine import Knowledge, load_rules

RULES = load_rules()
H38 = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##contig=<ID=chr2,length=242193529>\n"
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"


def _vcf(tmp_path, body, header=H38, samples=("NORMAL", "TUMOR"), name="sv.vcf"):
    p = tmp_path / name
    p.write_text(header + COLS + ("\tFORMAT\t" + "\t".join(samples) if samples else "") + "\n" + body)
    return p


def _gene(name, chrom, strand, exons, utr5=0):
    """Exons in genome order; the whole of each exon is coding except `utr5` first exons."""
    order = exons if strand == "+" else exons[::-1]
    return Gene(name, chrom, strand, exons[0][0], exons[-1][1], order, order[utr5:])


def _genes(*gs):
    d = Dosage()
    for g in gs:
        d.genes.setdefault(g.chrom, []).append(g)
    return d


# FIVE (+) on chr1: three 30-base exons. THREE (+) on chr2: three exons of 30, 31 and 30 bases. REV (-) on chr2.
FIVE = _gene("FIVE", "1", "+", [(1000, 1029), (2000, 2029), (3000, 3029)])
THREE = _gene("THREE", "2", "+", [(5000, 5029), (6000, 6030), (7000, 7029)])
REV = _gene("REV", "2", "-", [(20000, 20029), (21000, 21029), (22000, 22029)])
GENES = _genes(FIVE, THREE, REV)


def test_breakend_notation_gives_the_side_that_stays():
    j = lambda alt: sv._junctions("1", 100, alt, {"SVTYPE": "BND"})[0][0]
    assert j("T[chr2:500[") == (("1", 100, "L"), ("2", 500, "R"))
    assert j("T]chr2:500]") == (("1", 100, "L"), ("2", 500, "L"))
    assert j("]chr2:500]T") == (("1", 100, "R"), ("2", 500, "L"))
    assert j("[chr2:500[T") == (("1", 100, "R"), ("2", 500, "R"))
    assert j("[HLA-A*01:01:500[T")[1] == ("HLA-A*01:01", 500, "R")            # a contig name with colons
    assert sv._junctions("1", 100, "T.", {"SVTYPE": "BND"}) == ([], "single breakend (partner not found by the caller)")
    assert sv._junctions("1", 100, "<DEL>", {"SVTYPE": "DEL", "END": "900"})[0] == [(("1", 100, "L"), ("1", 901, "R"))]
    assert sv._junctions("1", 100, "<DUP:TANDEM>", {"SVTYPE": "DUP", "END": "900"})[0] == [(("1", 101, "R"), ("1", 900, "L"))]
    assert len(sv._junctions("1", 100, "<INV>", {"SVTYPE": "INV", "END": "900"})[0]) == 2            # no orientation: both junctions
    assert sv._junctions("1", 100, "<INV>", {"SVTYPE": "INV", "END": "900", "INV3": ""})[0] == [(("1", 100, "L"), ("1", 900, "L"))]      # Manta
    assert sv._junctions("1", 100, "<INV>", {"SVTYPE": "INV", "END": "900", "CT": "5to5"})[0] == [(("1", 101, "R"), ("1", 901, "R"))]    # Delly
    assert sv._junctions("1", 100, "<INV>", {"SVTYPE": "INV", "END": "900", "STRANDS": "++:7"})[0] == [(("1", 100, "L"), ("1", 900, "L"))]  # Lumpy
    assert sv._junctions("1", 100, "<TRA>", {"SVTYPE": "TRA", "CHR2": "chr2", "END": "500", "CT": "3to5"})[0] == [(("1", 100, "L"), ("2", 500, "R"))]
    assert sv._junctions("1", 100, "<BND>", {"SVTYPE": "BND", "CHR2": "2", "POS2": "500", "END": "101", "CT": "5to3"})[0] == [(("1", 100, "R"), ("2", 500, "L"))]
    assert sv._junctions("1", 100, "T", {}, ref="TACGTACG")[0] == [(("1", 100, "L"), ("1", 108, "R"))]   # a deletion written out in bases
    assert sv._junctions("1", 100, "<INS>", {"SVTYPE": "INS"})[1] == "insertion"


def test_each_callers_read_counts_are_found(tmp_path):
    manta = _vcf(tmp_path, "chr1\t2500\tMantaBND:1:0\tT\tT[chr2:5500[\t.\tPASS\tSVTYPE=BND;MATEID=MantaBND:1:1\tPR:SR\t30,0:40,0\t25,9:31,6\n"
                           "chr2\t5500\tMantaBND:1:1\tA\t]chr1:2500]A\t.\tPASS\tSVTYPE=BND;MATEID=MantaBND:1:0\tPR:SR\t30,0:40,0\t25,9:31,6\n"
                           "chr1\t900\tMantaDEL:2\tT\t<DEL>\t.\tMinSomaticScore\tSVTYPE=DEL;END=1500\tPR\t30,0\t25,2\n",
                 header=H38 + "##source=GenerateSVCandidates 1.6.0\n")
    r = sv.read_sv_vcf(manta, "TUMOR", "NORMAL")
    assert r["caller"] == "Manta" and r["build"] == "GRCh38" and (r["tumour_sample"], r["normal_sample"]) == ("TUMOR", "NORMAL")
    assert len(r["junctions"]) == 2                                             # the pair of breakend lines is one junction
    assert (r["junctions"][0]["reads"], r["junctions"][0]["normal_reads"]) == (15, 0) and r["junctions"][1]["reads"] == 2
    gridss = _vcf(tmp_path, "chr1\t2500\tgridss1o\tT\tT[chr2:5500[\t900\tPASS\tSVTYPE=BND;BEID=asm1;VF=53\tGT:VF\t.:1\t.:52\n",
                  samples=("n.bam", "t.bam"), name="g.vcf")
    r = sv.read_sv_vcf(gridss, "t.bam", "n.bam")
    assert r["caller"] == "GRIDSS" and (r["junctions"][0]["reads"], r["junctions"][0]["normal_reads"]) == (52, 1)
    delly = _vcf(tmp_path, "chr1\t2500\tBND0001\tT\tT[chr2:5500[\t.\tPASS\tSVTYPE=BND;SVMETHOD=EMBL.DELLYv1.2.6;CHR2=chr2;POS2=5500;CT=3to5\tGT:DR:DV:RR:RV\t0/1:20:4:30:7\n",
                 samples=("tumour1",), name="d.vcf")
    r = sv.read_sv_vcf(delly)
    assert r["caller"] == "Delly" and r["junctions"][0]["reads"] == 11 and r["tumour_sample"] == "tumour1"
    lumpy = _vcf(tmp_path, "chr1\t2500\t7\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=2600;SU=9;PE=5;SR=4\tGT:SU:PE:SR\t0/1:9:5:4\n",
                 header=H38 + "##source=LUMPY\n", samples=("s1",), name="l.vcf")
    assert sv.read_sv_vcf(lumpy)["junctions"][0]["reads"] == 9
    svaba = _vcf(tmp_path, "chr1\t2500\t1:1\tT\tT[chr2:5500[\t99\tPASS\tSVTYPE=BND\tGT:AD:DP\t0/0:0:40\t0/1:12:50\n",
                 header=H38 + "##source=svaba(v1.1.0)\n", samples=("n", "t"), name="s.vcf")
    r = sv.read_sv_vcf(svaba, "t", "n")
    assert r["caller"] == "SvABA" and (r["junctions"][0]["reads"], r["junctions"][0]["normal_reads"]) == (12, 0)
    bare = _vcf(tmp_path, "chr1\t2500\tx\tT\tT[chr2:5500[\t.\tPASS\tSVTYPE=BND;PE=4;SR=3\n", samples=(), name="b.vcf")
    r = sv.read_sv_vcf(bare)
    assert r["junctions"][0]["reads"] == 7 and r["junctions"][0]["reads_all_samples"]
    with pytest.raises(ValueError, match="not among the samples"):
        sv.read_sv_vcf(gridss, "someone_else")


def test_a_file_on_grch37_is_refused(tmp_path):
    old = _vcf(tmp_path, "", header="##fileformat=VCFv4.2\n##contig=<ID=1,length=249250621>\n##contig=<ID=2,length=243199373>\n")
    with pytest.raises(sv.WrongBuild, match="GRCh37"):
        sv.read_sv_vcf(old)
    assert sv.read_sv_vcf(old, expect_build=None)["build"] == "GRCh37"
    assert sv.read_sv_vcf(_vcf(tmp_path, "", header="##fileformat=VCFv4.2\n"))["build"] is None      # no lengths: read, and the report says so


def _events(a, b, svtype="BND", reads=20, normal=0, flt="PASS", genes=GENES):
    read = {"junctions": [{"id": "j1", "svtype": svtype, "a": a, "b": b, "filter": flt, "reads": reads, "reads_all_samples": False, "normal_reads": normal}]}
    return sv.events_from_junctions(read, genes, RULES)


def test_a_fusion_needs_the_start_of_one_gene_and_the_end_of_the_other():
    ev, _ = _events(("1", 2500, "L"), ("2", 6500, "R"))            # FIVE exons 1-2 (60 coding bases) joined to THREE exon 3, which follows 61 bases
    assert [(e["type"], e["gene5"], e["gene3"]) for e in ev] == [("fusion", "FIVE", "THREE")]
    assert ev[0]["predicted_in_frame"] is False and ev[0]["in_frame"] is None and ev[0]["exons"] == "FIVE exon 2 joined to THREE exon 3"
    ev, _ = _events(("1", 2500, "L"), ("2", 5500, "R"))            # ... joined to THREE exon 2, which follows 30 bases: in frame
    assert ev[0]["predicted_in_frame"] is True and ev[0]["breakpoint5"] == "1:2500" and ev[0]["breakpoint3"] == "2:5500"
    ev, _ = _events(("2", 5500, "R"), ("1", 2500, "L"))            # the same junction read from the other end
    assert (ev[0]["gene5"], ev[0]["gene3"]) == ("FIVE", "THREE")
    ev, _ = _events(("1", 2500, "R"), ("2", 5500, "L"))            # the reciprocal junction: THREE gives its start
    assert (ev[0]["gene5"], ev[0]["gene3"]) == ("THREE", "FIVE")
    # both genes keep their start: no transcript can run through, so two broken genes, not a fusion
    ev, _ = _events(("1", 2500, "L"), ("2", 5500, "L"))
    assert [(e["type"], e["gene"], e["kind"]) for e in ev] == [("rearrangement", "FIVE", "breakpoint"), ("rearrangement", "THREE", "breakpoint")]
    assert "cannot give a fusion transcript" in ev[0]["what"]
    # a gene on the other strand keeps its end on the left: the same pair of sides is now a fusion
    ev, _ = _events(("1", 2500, "L"), ("2", 21500, "L"))
    assert (ev[0]["gene5"], ev[0]["gene3"], ev[0]["exons"]) == ("FIVE", "REV", "FIVE exon 2 joined to REV exon 2")
    ev, _ = _events(("1", 2010, "L"), ("2", 5500, "R"))            # a break inside an exon: no prediction
    assert ev[0]["predicted_in_frame"] is None and "inside an exon" in ev[0]["frame_note"]
    promoter = _genes(_gene("FIVE", "1", "+", [(1000, 1029), (2000, 2029), (3000, 3029)], utr5=1), THREE)
    ev, _ = _events(("1", 1500, "L"), ("2", 5500, "R"), genes=promoter)
    assert ev[0]["predicted_in_frame"] is None and "promoter only" in ev[0]["frame_note"]


def test_support_filter_normal_and_intergenic_junctions_are_left_out():
    assert _events(("1", 2500, "L"), ("2", 5500, "R"), reads=2) == ([], {"low support": 1})
    assert _events(("1", 2500, "L"), ("2", 5500, "R"), normal=4) == ([], {"also in the normal sample": 1})
    assert _events(("1", 2500, "L"), ("2", 5500, "R"), flt="MinSomaticScore") == ([], {"filtered by the caller": 1})
    assert _events(("1", 500, "L"), ("2", 900, "R")) == ([], {"no gene at either end": 1})
    assert len(_events(("1", 2500, "L"), ("2", 5500, "R"), reads=None)[0]) == 1          # a caller that gives no counts is not filtered on them
    ev, _ = _events(("1", 2500, "L"), ("2", 900, "R"))                                   # one end in a gene, the other between genes
    assert [(e["gene"], e["kind"]) for e in ev] == [("FIVE", "breakpoint")] and "no gene" in ev[0]["what"]


def test_rearrangements_inside_one_gene_name_their_exons():
    ev, _ = _events(("1", 1500, "L"), ("1", 2501, "R"), "DEL")
    assert (ev[0]["type"], ev[0]["gene"], ev[0]["what"], ev[0]["predicted_in_frame"]) == ("rearrangement", "FIVE", "deletion of exon 2 of 3", True)
    ev, _ = _events(("2", 5500, "L"), ("2", 6501, "R"), "DEL")
    assert ev[0]["what"] == "deletion of exon 2 of 3" and ev[0]["predicted_in_frame"] is False      # 31 bases
    ev, _ = _events(("1", 1501, "R"), ("1", 3029, "L"), "DUP")
    assert ev[0]["what"] == "duplication of exons 2 to 3 of 3"
    assert _events(("1", 1200, "L"), ("1", 1800, "R"), "DEL") == ([], {"inside one intron": 1})
    ev, _ = _events(("1", 1500, "L"), ("1", 2010, "R"), "DEL")                                       # ends inside exon 2
    assert ev[0]["what"] == "deletion of exon 2 of 3" and ev[0]["predicted_in_frame"] is None


def _ev(profile, record="EID1", disease="Glioblastoma"):
    return {"record": record, "kind": "evidence", "profile": profile, "evidence_type": "PREDICTIVE", "direction": "SUPPORTS", "level": "B",
            "significance": "SENSITIVITYRESPONSE", "rating": 4, "disease": disease, "doid": None, "therapies": "Drug", "amp_level": None,
            "link": "https://civicdb.org/evidence/1", "sv": st.parse_structural_profile(profile, st.named_rearrangements(RULES))}


def test_named_rearrangements_and_dna_fusions_are_tiered():
    kb = Knowledge([], [])
    assert st.parse_structural_profile("EGFR VIII", st.named_rearrangements(RULES)) == {"type": "rearrangement", "name": "EGFR vIII"}
    assert st.parse_structural_profile("EGFR VIII") is None
    viii = {"type": "rearrangement", "gene": "EGFR", "kind": "deletion", "exons_hit": [2, 3, 4, 5, 6, 7], "from": "DNA"}
    assert st.name_rearrangement(viii, RULES) == "EGFR vIII"
    assert st.name_rearrangement(viii | {"exons_hit": [2, 3, 4]}, RULES) is None
    assert st.name_rearrangement({"gene": "MET", "kind": "deletion", "exons_hit": [14]}, RULES) == "MET exon 14 skipping"
    ev = [_ev("EGFR VIII"), _ev("v::ALK Fusion", "EID2", "Lung Non-small Cell Carcinoma")]
    assert st.tier_event(viii | {"named": "EGFR vIII"}, ev, kb, RULES, "glioblastoma").tier == "I-B"
    other = st.tier_event(viii | {"named": None, "exons_hit": [2, 3]}, ev, kb, RULES, "glioblastoma")
    assert other.tier == "III" and "not a known fusion" in other.basis
    fus = {"type": "fusion", "gene5": "EML4", "gene3": "ALK", "in_frame": None, "from": "DNA", "predicted_in_frame": True}
    t = st.tier_event(fus, ev, kb, RULES, "lung non-small cell carcinoma")
    assert t.tier == "I-B" and "found in DNA; predicted in frame" in t.basis
    t = st.tier_event(fus | {"predicted_in_frame": False}, ev, kb, RULES, "lung non-small cell carcinoma")
    assert t.tier == "I-B" and "PREDICTED OUT OF FRAME" in t.basis                # kept, with the warning: only RNA shows what is made


def test_a_dna_fusion_also_seen_in_rna_is_listed_once(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    gm = tmp_path / "gm.parquet"
    rows = [{"gene": g.gene, "chrom": g.chrom, "strand": g.strand, "tx_start": g.start, "tx_end": g.end,
             "exon_starts": [s for s, _ in sorted(g.exons)], "exon_ends": [e for _, e in sorted(g.exons)],
             "cds_starts": [s for s, _ in sorted(g.cds)], "cds_ends": [e for _, e in sorted(g.cds)]} for g in (FIVE, THREE, REV)]
    pq.write_table(pa.Table.from_pylist(rows), gm)
    vcf = _vcf(tmp_path, "chr1\t2500\ta\tT\tT[chr2:5500[\t.\tPASS\tSVTYPE=BND\tPR:SR\t30,0:40,0\t25,9:31,6\n"
                         "chr1\t1500\tb\tT\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2500\tPR:SR\t30,0:40,0\t25,9:31,6\n"
                         "chr2\t20500\tc\tT\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=21500\tPR:SR\t30,0:40,0\t25,9:31,6\n")
    rna = tmp_path / "fusions.tsv"
    rna.write_text("#gene1\tgene2\tbreakpoint1\tbreakpoint2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\treading_frame\n"
                   "FIVE\tTHREE\t1:2029\t2:6000\t9\t9\t9\thigh\tin-frame\n")
    roles = {"FIVE": {"tsg": True, "oncogene": False}}
    out = st.annotate_events(Knowledge([], []), None, RULES, None, gm, fusion_path=rna, roles=roles, sv_path=vcf, tumour="TUMOR", normal="NORMAL")
    assert [(e["type"], e.get("gene") or e["gene5"]) for e in out["events"]] == [("fusion", "FIVE"), ("rearrangement", "FIVE")]   # REV has no role: not listed
    assert out["events"][0]["also_in_dna"].startswith("1:2500 and 2:5500") and out["events"][1]["role_note"] == "tumour suppressor interrupted"
    s = out["structural_variants"]
    assert (s["caller"], s["junctions"], s["gene_fusions"], s["listed"], s["genome_build"]) == ("structural variant caller (not recognised)", 3, 1, 1, "GRCh38")
    from varanno.report import _event
    assert "also found in DNA" in _event(out["events"][0])["genomic"]
    page = _event(out["events"][1])
    assert page["name"] == "FIVE rearrangement" and "deletion of exon 2 of 3" in page["consequence"] and "tumour suppressor interrupted" in page["consequence"]
    dna_only = st.annotate_events(Knowledge([], []), None, RULES, None, gm, roles=roles, sv_path=vcf, tumour="TUMOR")
    page = _event(dna_only["events"][0])
    assert page["name"] == "FIVE::THREE fusion" and "predicted in frame" in page["consequence"] and "confirm by RNA" in page["consequence"]


def test_named_rearrangement_evidence_is_loaded_wherever_civic_files_it(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    p = tmp_path / "civic.parquet"
    pq.write_table(pa.Table.from_pylist([{"profile": "MET Exon 14 Skipping Mutation", "match_type": "exon_skipping"},
                                         {"profile": "EGFR VIII", "match_type": "other"}, {"profile": "KRAS Exon 2 Mutation", "match_type": "exon"}]), p)
    assert [r["sv"]["name"] for r in st.load_structural_evidence(p, RULES)] == ["MET exon 14 skipping", "EGFR vIII"]
    assert st.load_structural_evidence(p) == []
