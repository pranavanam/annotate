"""Genomic scar scores (HRD) and microsatellite instability."""
import pytest

from varanno.somatic import hrd, msi
from varanno.somatic.engine import load_rules

RULES = load_rules()


def seg(chrom, start_mb, end_mb, major, minor):
    return {"chrom": chrom, "start": int(start_mb * 1e6), "end": int(end_mb * 1e6), "major": major, "minor": minor}


def test_loh_regions_must_be_long_and_not_a_whole_chromosome():
    by = hrd._by_chrom([seg("1", 0, 100, 1, 1), seg("1", 100, 120, 1, 0), seg("1", 120, 248, 1, 1),        # 20 Mb of LOH: counts
                        seg("2", 0, 100, 1, 1), seg("2", 100, 110, 2, 0), seg("2", 110, 242, 1, 1),        # 10 Mb: too short
                        seg("3", 0, 198, 2, 0),                                                            # the whole chromosome: not counted
                        seg("4", 0, 60, 1, 0), seg("4", 60, 80, 3, 0), seg("4", 80, 190, 1, 1),            # LOH with two copy states is one region
                        seg("5", 0, 100, 1, 1), seg("5", 100, 130, 0, 0), seg("5", 130, 181, 1, 1),        # both copies gone is a deletion, not LOH
                        seg("X", 0, 100, 1, 0)])
    assert hrd.loh_count(by) == 2 and "X" not in by


def test_telomeric_imbalance_reaches_the_end_without_crossing_the_centromere():
    by = hrd._by_chrom([seg("1", 0, 50, 2, 1), seg("1", 50, 248, 1, 1),            # imbalance from the p telomere, ends before the centromere (121.7 Mb)
                        seg("2", 0, 100, 2, 1), seg("2", 100, 242, 1, 1),          # crosses the centromere (91.8 Mb): not telomeric
                        seg("3", 0, 150, 1, 1), seg("3", 150, 198, 2, 0),          # q telomere
                        seg("4", 0, 190, 2, 1),                                    # whole chromosome
                        seg("5", 0, 80, 1, 1), seg("5", 80, 100, 2, 1), seg("5", 100, 181, 1, 1)])   # interstitial
    assert hrd.tai_count(by) == 2
    # three copies as the main state: 2+1 is the baseline there, and a balanced-looking 1+1 end is the imbalance
    odd = hrd._by_chrom([seg("1", 0, 50, 1, 1), seg("1", 50, 248, 2, 1)])
    assert hrd.tai_count(odd) == 1


def test_large_scale_transitions_are_breaks_between_long_regions():
    by = hrd._by_chrom([seg("1", 130, 150, 1, 1), seg("1", 150, 170, 2, 1), seg("1", 170, 172, 3, 1), seg("1", 172, 200, 2, 1), seg("1", 200, 248, 1, 1)])
    # q arm: 20 | 20 | (2 Mb smoothed away, its neighbours are the same state and join to 50) | 48  ->  two breaks
    assert hrd.lst_count(by) == 2
    short = hrd._by_chrom([seg("1", 130, 138, 1, 1), seg("1", 138, 146, 2, 1), seg("1", 146, 154, 1, 1)])
    assert hrd.lst_count(short) == 0                                               # regions under 10 Mb


def test_scores_need_most_of_the_genome_and_files_of_several_callers_are_read(tmp_path):
    few = hrd.scar_scores([seg("1", 0, 100, 1, 1), seg("1", 100, 120, 1, 0), seg("1", 120, 248, 1, 1)], RULES)
    assert few["loh"] == 1 and few["enough_genome"] is False and few["high"] is False
    a = tmp_path / "s.segments.txt"
    a.write_text("sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\nS\t1\t1\t1000\t2\t1\nS\tX\t1\t500\t1\t0\n")
    assert hrd.read_allelic_segments(a)[:2] == ("ASCAT", [{"chrom": "1", "start": 1, "end": 1000, "major": 2, "minor": 1, "major_as_given": 2},
                                                           {"chrom": "X", "start": 1, "end": 500, "major": 1, "minor": 0, "major_as_given": 1}])
    g = tmp_path / "gdc.seg.txt"
    g.write_text("GDC_Aliquot\tChromosome\tStart\tEnd\tCopy_Number\tMajor_Copy_Number\tMinor_Copy_Number\nx\tchr1\t10\t90\t4\t3\t1\n")
    assert hrd.read_allelic_segments(g)[0] == "ASCAT (GDC)" and hrd.read_allelic_segments(g)[1][0]["major"] == 3
    f = tmp_path / "facets.cncf.txt"
    f.write_text("ID\tchrom\tloc.start\tloc.end\tseg\tnum.mark\ttcn.em\tlcn.em\nS\t1\t10\t90\t1\t50\t3\t1\nS\t1\t91\t200\t2\t50\t2\tNA\n")
    assert hrd.read_allelic_segments(f)[1] == [{"chrom": "1", "start": 10, "end": 90, "major": 2, "minor": 1, "major_as_given": 2}]      # the NA row is left out
    p = tmp_path / "t.purple.cnv.somatic.tsv"
    p.write_text("chromosome\tstart\tend\tcopyNumber\tminorAlleleCopyNumber\tmajorAlleleCopyNumber\nchr2\t1\t900\t2.97\t0.04\t2.93\n")
    assert hrd.read_allelic_segments(p)[1][0] | {"major_as_given": 0} == {"chrom": "2", "start": 1, "end": 900, "major": 3, "minor": 0, "major_as_given": 0}
    s = tmp_path / "x_segments.txt"
    s.write_text('"chromosome"\t"start.pos"\t"end.pos"\t"CNt"\t"A"\t"B"\n"chr3"\t5\t70\t3\t2\t1\n')
    assert hrd.read_allelic_segments(s)[0] == "Sequenza" and hrd.read_allelic_segments(s)[1][0]["minor"] == 1
    t = tmp_path / "total.cns"
    t.write_text("chromosome\tstart\tend\tgene\tlog2\tcn\n1\t1\t100\tA\t0.1\t2\n")
    with pytest.raises(ValueError, match="Total copy number alone"):
        hrd.read_allelic_segments(t)
    held = hrd.annotate(a, RULES, [], profile="commercial")                    # patented counts: off in the commercial profile by default
    assert "sum" not in held and "patents" in held["withheld"] and held["repair_gene_findings"] == []
    from varanno.report import _hrd_line
    assert "withheld in the commercial profile" in _hrd_line(held)
    assert "sum" in hrd.annotate(a, RULES | {"hrd": RULES["hrd"] | {"scores_in_commercial_profile": True}}, [], profile="commercial")
    res = hrd.annotate(a, RULES, [])
    assert res["enough_genome"] is False and "too little of the genome" in res["notes"][0] and res["repair_gene_findings"] == []


def test_repair_gene_findings_are_taken_from_the_run():
    rows = [{"csq_gene": "BRCA2", "reported_class": "pathogenic", "hgvs_p": "p.Ser1982fs", "report_as": "germline", "tumour_vaf": 0.81},
            {"csq_gene": "BRCA1", "reported_class": "uncertain"}, {"csq_gene": "TP53", "reported_class": "oncogenic"}]
    assert hrd.repair_gene_findings(rows, RULES, tumour=True) == [{"gene": "BRCA2", "variant": "p.Ser1982fs", "class": "pathogenic", "origin": "germline", "tumour_vaf": 0.81}]


def _ref(seq, start=101):
    """A reference fetcher over one stretch of chromosome 1 that begins at `start`."""
    return lambda chrom, pos: seq[pos - start] if chrom == "1" and 0 <= pos - start < len(seq) else ""


def test_an_indel_is_placed_in_its_repeat_however_it_was_aligned():
    #        101  105        115
    seq = "GCTAGAAAAAAAACTGCACACACAGTTCGA"          # A x8 at 106-113, CA x4 at 117-124
    base = _ref(seq)
    assert msi.repeat_tract(base, "1", 105, "GA", "G") == ("A", 8)           # deletion written at the left end of the run
    assert msi.repeat_tract(base, "1", 109, "AA", "A") == ("A", 8)           # the same deletion written inside it
    assert msi.repeat_tract(base, "1", 105, "G", "GA") == ("A", 8)           # an insertion of one more A
    assert msi.repeat_tract(base, "1", 116, "GCA", "G") == ("CA", 4)
    assert msi.repeat_tract(base, "1", 118, "AC", "A") == ("C", 1)           # one C lost from the middle of the CA repeat: no run of C there
    assert msi.repeat_tract(base, "1", 116, "GCACA", "G") == ("CA", 4)       # two units lost
    assert msi.repeat_tract(base, "1", 101, "GCTAGAA", "G") is None          # a unit of six bases: not counted as a microsatellite
    assert msi.repeat_tract(base, "1", 106, "A", "T") is None                # not an indel
    assert msi.repeat_tract(base, "1", 500, "GA", "G") is None               # no reference there
    cfg = RULES["msi"]
    assert msi.is_microsatellite(("A", 8), cfg) and not msi.is_microsatellite(("A", 4), cfg)
    assert msi.is_microsatellite(("CA", 3), cfg) and not msi.is_microsatellite(("CA", 2), cfg) and not msi.is_microsatellite(None, cfg)


def test_the_estimate_counts_somatic_indels_in_coding_microsatellites():
    seq = "GCTAGAAAAAAAACTGCACACACAGTTCGA"
    base = _ref(seq)
    cfg = RULES["msi"]
    territory = {"1": [(101, 101 + int(cfg["min_megabases"] * 1e6))]}
    row = lambda pos, ref, alt, **kw: {"chrom": "1", "pos": pos, "ref": ref, "alt": alt, "origin": "somatic", "tumour_vaf": 0.3, "tumour_dp": 80} | kw
    rows = [row(105, "GA", "G"), row(116, "GCA", "G"), row(125, "GT", "G"),            # two in microsatellites, one not
            row(105, "G", "GA", origin="germline"), row(106, "A", "T"), row(105, "GA", "G", tumour_vaf=0.01)]
    e = msi.estimate(rows, RULES, territory, base, has_normal=True)
    assert (e["microsatellite_indels"], e["coding_indels"], e["left_out_low_reads"], e["status"]) == (2, 3, 1, "stable")
    many = [row(105, "GA", "G")] * int(cfg["high_at"] * cfg["min_megabases"] + 2)
    assert msi.estimate(many, RULES, territory, base, has_normal=True)["status"] == "MSI-high"
    # thousands of substitutions and few indels: the proofreading (POLE) pattern, not called unstable
    pole = many + [row(130 + i, "C", "T") for i in range(100 * len(many))]
    e = msi.estimate(pole, RULES, territory, base, has_normal=True)
    assert e["status"] == "indeterminate" and "polymerase proofreading" in e["notes"][0] and e["share_of_coding_mutations"] < 0.01
    assert msi.estimate([], RULES, territory, base, has_normal=True)["status"] == "not assessed"      # no mutations at all: says nothing
    panel = msi.estimate(many, RULES, {"1": [(101, 1_000_000)]}, base, has_normal=True)
    assert panel["status"] == "not assessed" and "Use a dedicated MSI caller" in panel["notes"][0]
    assert msi.estimate(many, RULES, territory, None, has_normal=True)["status"] == "not assessed"
    nowhere = msi.estimate([row(5_000_000, "GA", "G")] * 5, RULES, territory, base, has_normal=True)
    assert nowhere["status"] == "not assessed" and "reference sequence was missing" in nowhere["notes"][0]


def test_msi_caller_results_are_read(tmp_path):
    a = tmp_path / "msisensor.out"
    a.write_text("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n640\t180\t28.12\n")
    r = msi.read_caller_result(a, RULES)
    assert (r["caller"], r["status"], r["score"], r["sites"]) == ("MSIsensor (tumour with normal)", "MSI-high", 28.12, 640)
    a.write_text("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n640\t9\t1.41\n")
    assert msi.read_caller_result(a, RULES)["status"] == "stable"
    a.write_text("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n12\t6\t50.0\n")
    assert msi.read_caller_result(a, RULES)["status"] == "not assessed"                       # too few sites to call
    b = tmp_path / "msisensor2.out"
    b.write_text("Total_Number_of_Sites\tNumber_of_Unstable_Sites\t%\n500\t60\t12.00\n")
    r = msi.read_caller_result(b, RULES)
    assert r["status"] == "stable" and r["high_at"] == 20 and "tumour only" in r["caller"]
    c = tmp_path / "s.kmer_counts.txt.status"
    c.write_text("Metric\tValue\tThreshold\tStatus\nStep-Wise Difference (DIF)\t0.9871\t0.4000\tUnstable\nEuclidean Distance (EUC)\t1.2\t0.187\tUnstable\nCosine Dissimilarity (COS)\t0.6\t0.07\tUnstable\n")
    r = msi.read_caller_result(c, RULES)
    assert (r["caller"], r["status"], r["score"]) == ("MANTIS", "MSI-high", 0.9871)
    d = tmp_path / "x.txt"
    d.write_text("a\tb\n1\t2\n")
    with pytest.raises(ValueError, match="not a result of"):
        msi.read_caller_result(d, RULES)


def test_report_lines_say_what_was_and_was_not_assessed():
    from varanno.report import _hrd_line, _msi_line, _scope_limit
    assert "not assessed (no allele-specific copy number segments given)" in _hrd_line({"repair_gene_findings": []})
    line = _hrd_line({"sum": 55, "loh": 15, "tai": 20, "lst": 20, "high": True, "sum_high_at": 42, "loh_percent": 21.0, "loh_percent_high": True,
                      "loh_percent_high_at": 16, "caller": "ASCAT", "enough_genome": True, "notes": [],
                      "repair_gene_findings": [{"gene": "BRCA1", "variant": "p.Gln1756fs", "class": "pathogenic", "origin": "somatic"}]})
    assert "scar score 55 (LOH 15 + TAI 20 + LST 20; at or above the published cut-off of 42)" in line and "BRCA1 p.Gln1756fs" in line
    est = {"status": "stable", "microsatellite_indels": 3, "coding_megabases": 34.0, "per_megabase": 0.088, "high_at": 0.6, "stable_below": 0.3, "notes": []}
    cal = {"status": "MSI-high", "caller": "MANTIS", "score": 0.9, "score_is": "step-wise difference (DIF)", "high_at": 0.4}
    assert _msi_line({"estimate": est}).startswith("estimate from the variant calls: stable")
    both = _msi_line({"estimate": est, "caller": cal})
    assert both.startswith("MSI-high by MANTIS") and "THE TWO DISAGREE" in both
    assert "not assessed" in _msi_line({"estimate": {"status": "not assessed", "notes": ["No reference sequence was at hand."]}})
    lim = _scope_limit("tumour", {"settings": {"cnv": "a.cns", "sv": None}})
    assert "given: copy number" in lim and "Not assessed: fusions from RNA, structural variants from DNA, genomic scar scores, a measured microsatellite status." in lim
