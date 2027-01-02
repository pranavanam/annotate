"""Defects found by running public reference samples end to end
(Genome in a Bottle exomes from four callers, SEQC2 HCC1395 tumour with
matched normal). The records below are copied from those public files."""
import gzip

import pyarrow.parquet as pq

from varanno.annotate import _input_table, annotate
from varanno.vcf import _call, open_text, passed, read_vcf_calls

HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"

# SEQC2 WES_IL_1.bwa.muTect2.vcf.gz: one record the caller rejected, one it passed
MUTECT2 = HEAD + "TUMOR\tNORMAL\n" \
    "chr1\t946515\t.\tC\tT\t.\tt_lod_fstar\tECNT=1\tGT:AD:AF\t0/1:147,4:0.016\t0/0:353,0:0.00\n" \
    "chr1\t1049980\t.\tG\tC\t.\tPASS\tECNT=1\tGT:AD:AF\t0/1:0,73:1.00\t0/0:186,0:0.00\n"

# SEQC2 WES_IL_1.bwa.strelka.vcf.gz (Strelka somatic): no GT and no AD, reads counted per base or per indel
STRELKA = HEAD + "NORMAL\tTUMOR\n" \
    "chr1\t17538\t.\tC\tA\t.\tLowEVS\tSOMATIC\tDP:FDP:SDP:SUBDP:AU:CU:GU:TU\t77:0:0:0:4,6:73,140:0,0:0,0\t24:0:0:0:7,13:17,42:0,0:0,0\n" \
    "chr1\t1049980\t.\tG\tC\t.\tPASS\tSOMATIC\tDP:FDP:SDP:SUBDP:AU:CU:GU:TU\t195:0:0:0:0,0:0,0:195,196:0,0\t78:0:0:0:0,0:78,81:0,0:0,0\n" \
    "chr1\t59893839\t.\tAAAATC\tA\t.\tPASS\tSOMATIC\tDP:DP2:TAR:TIR:TOR\t182:182:171,175:0,0:14,11\t79:79:28,33:41,44:9,8\n"


def test_filter_pass_is_recognised():
    assert passed("PASS") and passed(".") and passed("")
    assert passed("PASS;HighConf")                      # the SEQC2 truth set writes a confidence label beside PASS
    assert not passed("t_lod_fstar") and not passed("LowGQX;NoPassedVariantGTs") and not passed("RefCall")


def test_records_the_caller_rejected_are_left_out_and_counted(tmp_path):
    f = tmp_path / "m2.vcf"
    f.write_text(MUTECT2)
    failed: dict = {}
    t, _ = _input_table(f, {"tumour": "TUMOR", "normal": "NORMAL"}, failed=failed)
    assert t.column("pos").to_pylist() == [1049980] and t.column("input_filter").to_pylist() == ["PASS"]
    assert failed == {"t_lod_fstar": 1}
    t, _ = _input_table(f, {"tumour": "TUMOR", "normal": "NORMAL"}, include_filtered=True)
    assert t.column("input_filter").to_pylist() == ["t_lod_fstar", "PASS"]
    run = annotate(f, tmp_path / "no_bundles", tmp_path / "o.parquet", roles={"tumour": "TUMOR", "normal": "NORMAL"})
    assert run["records_failing_the_callers_own_filters"] == 1 and run["variants"] == 1
    assert pq.read_table(tmp_path / "o.parquet").column("input_filter").to_pylist() == ["PASS"]


def test_strelka_somatic_read_counts(tmp_path):
    f = tmp_path / "s.vcf"
    f.write_text(STRELKA)
    got = {rec.pos: calls for rec, calls in read_vcf_calls(f, ["NORMAL", "TUMOR"])}
    # single base: tier 1 counts of the reference and the alternate base
    assert got[1049980]["TUMOR"] == {"gt": None, "dp": 78, "alt_reads": 78, "vaf": 1.0, "phase": None}
    assert got[1049980]["NORMAL"] == {"gt": None, "dp": 195, "alt_reads": 0, "vaf": 0.0, "phase": None}
    assert got[17538]["TUMOR"]["alt_reads"] == 7 and got[17538]["NORMAL"]["alt_reads"] == 4
    # deletion: TAR and TIR
    assert got[59893839]["TUMOR"]["alt_reads"] == 41 and round(got[59893839]["TUMOR"]["vaf"], 3) == round(41 / 69, 3)
    assert got[59893839]["NORMAL"]["alt_reads"] == 0 and got[59893839]["NORMAL"]["dp"] == 171
    # before the fix every Strelka record was dropped as carried by nobody
    t, dropped = _input_table(f, {"tumour": "TUMOR", "normal": "NORMAL"})
    assert t.num_rows == 2 and dropped == 0


def test_somaticsniper_and_deepvariant_fields():
    # SEQC2 WES_IL_1.bwa.somaticSniper.vcf.gz, chr1:17538 C>A: BCOUNT is A,C,G,T
    fmt = "GT:IGT:DP:DP4:BCOUNT:GQ".split(":")
    assert _call(fmt, "0/1:0/1:55:27,15,5,8:13,42,0,0:56", 1, "C", "A") == {"gt": "het", "dp": 55, "alt_reads": 13, "vaf": 13 / 55}
    assert _call(fmt, "0/0:0/0:146:91,49,2,4:6,140,0,0:255", 1, "C", "A")["alt_reads"] == 6
    # DeepVariant names the fraction VAF; with AD present the counts win, without it VAF is read
    assert _call(["GT", "DP", "VAF"], "0/1:30:0.4", 1)["vaf"] == 0.4


def test_compression_is_read_from_the_file_not_its_name(tmp_path):
    # the public Octopus exomes are plain text under a .gz name
    plain = tmp_path / "plain.vcf.gz"
    plain.write_text(MUTECT2)
    packed = tmp_path / "packed.vcf"
    with gzip.open(packed, "wt") as fh:
        fh.write(MUTECT2)
    for f in (plain, packed):
        with open_text(f) as fh:
            assert fh.readline().startswith("##fileformat")


# --- genome build -----------------------------------------------------------

def _genome(tmp_path, seq="ACGT" * 50):
    fa = tmp_path / "g.fa"
    fa.write_text(">1\n" + seq + "\n")
    (tmp_path / "g.fa.fai").write_text(f"1\t{len(seq)}\t3\t{len(seq)}\t{len(seq) + 1}\n")
    return fa


def test_a_grch37_header_is_refused(tmp_path):
    import pytest
    from varanno.buildcheck import WrongBuild, header_verdict
    # contig line of the Genome in a Bottle GRCh37 benchmark, and of the GRCh38 exomes
    f = tmp_path / "b37.vcf"
    f.write_text("##fileformat=VCFv4.2\n##contig=<ID=1,length=249250621,assembly=human_hs37d5.fasta>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    with pytest.raises(WrongBuild, match="GRCh37"):
        header_verdict(f)
    with pytest.raises(WrongBuild):
        annotate(f, tmp_path / "no_bundles", tmp_path / "o.parquet")
    assert annotate(f, tmp_path / "no_bundles", tmp_path / "o.parquet", check_build=False)["genome_build_check"] == {"checked": False}
    g = tmp_path / "b38.vcf"
    g.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##contig=<ID=chrUn_KI270742v1,length=186739>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    assert header_verdict(g) == {"header_contigs_checked": 1, "header": "contig lengths are GRCh38"}


def test_reference_alleles_that_do_not_match_the_genome_are_refused(tmp_path):
    import pytest
    from varanno.buildcheck import WrongBuild
    fa = _genome(tmp_path)                       # position p holds "ACGT"[(p - 1) % 4]
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    right = tmp_path / "right.vcf"
    right.write_text(head + "".join(f"1\t{p}\t.\t{'ACGT'[(p - 1) % 4]}\tN\t.\tPASS\t.\n".replace("\tN\t", "\tT\t" if (p - 1) % 4 != 3 else "\tA\t") for p in range(1, 61)))
    run = annotate(right, tmp_path / "no_bundles", tmp_path / "o.parquet", genome=fa)
    assert run["genome_build_check"]["reference_alleles_checked"] == 60 and run["genome_build_check"]["reference_alleles_agreeing"] == 60
    wrong = tmp_path / "wrong.vcf"               # the same file shifted by one base, as a different build would be
    wrong.write_text(head + "".join(f"1\t{p + 1}\t.\t{'ACGT'[(p - 1) % 4]}\t{'T' if (p - 1) % 4 != 3 else 'A'}\t.\tPASS\t.\n" for p in range(1, 61)))
    with pytest.raises(WrongBuild, match="0 of 60"):
        annotate(wrong, tmp_path / "no_bundles", tmp_path / "o.parquet", genome=fa)
    few = tmp_path / "few.vcf"                   # too few alleles to judge: not refused, and said so
    few.write_text(head + "1\t2\t.\tA\tT\t.\tPASS\t.\n")
    assert "too few" in annotate(few, tmp_path / "no_bundles", tmp_path / "o.parquet", genome=fa)["genome_build_check"]["reference_alleles"]


def test_reanalysis_repeats_every_saved_setting(tmp_path, monkeypatch):
    """A re-analysis must pass each setting the first run stored; one that is
    dropped silently changes what the two runs are compared on."""
    import json
    import inspect
    from varanno import compare, pipeline
    old = tmp_path / "old.parquet"
    settings = {"profile": "research", "genome": "g.fa", "cnv": "t.cns", "fusions": "f.tsv", "sv": "sv.vcf", "hrd_segments": "h.seg", "msi_result": "m.txt", "purity": 0.6, "ploidy": 3.0,
                "germline_cnv": "g.vcf", "include_filtered": True}
    (tmp_path / "old.parquet.run.json").write_text(json.dumps({"profile": "research", "run": {
        "samples": {"tumour": "T", "normal": "N"}, "ancestry": "sas", "tumour_type": "x", "regions": "r.bed", "settings": settings}}))
    accepted = set(inspect.signature(pipeline.run).parameters)
    got = {}
    monkeypatch.setattr(compare, "_run_takes", lambda: accepted)
    monkeypatch.setattr(pipeline, "run", lambda *a, **k: got.update(k))
    monkeypatch.setattr(compare, "diff", lambda a, b: {})
    compare.reanalyse(old, "s.vcf", tmp_path, tmp_path / "new.parquet")
    for k, v in settings.items():
        assert got[k] == v, k
    assert got["regions"] == "r.bed" and got["tumour"] == "T" and got["normal"] == "N"
    # and the stored settings name only things run() accepts
    assert set(settings) <= accepted
    # a run from before --include-filtered existed kept caller-failed records: repeat it that way
    (tmp_path / "old.parquet.run.json").write_text(json.dumps({"run": {"samples": {"sample": "S"}, "settings": {"profile": "commercial"}}}))
    compare.reanalyse(old, "s.vcf", tmp_path, tmp_path / "new.parquet")
    assert got["include_filtered"] is True


# --- report -------------------------------------------------------------------

def test_weak_calls_are_flagged_not_removed():
    from varanno.report import call_caution
    # HG002 exome, CARMIL2 c.2999del: called homozygous from 2 reads and listed as likely pathogenic with no remark
    c = call_caution({"chrom": "16", "sample_gt": "hom", "sample_dp": 2, "sample_alt_reads": 2, "sample_vaf": 1.0, "input_filter": "PASS"}, "sample", False)
    assert c and "2 reads at the position" in c and "2 supporting reads" in c
    assert call_caution({"chrom": "4", "sample_gt": "het", "sample_dp": 146, "sample_alt_reads": 70, "sample_vaf": 0.48}, "sample", False) is None
    assert "possible mosaic" in call_caution({"chrom": "X", "sample_gt": "het", "sample_dp": 60, "sample_alt_reads": 9, "sample_vaf": 0.15}, "sample", False)
    # SEQC2 Mutect2, RUNX1 p.Gly367Asp: Tier II from 4 reads at 2.35%
    c = call_caution({"chrom": "21", "tumour_gt": "het", "tumour_dp": 170, "tumour_alt_reads": 4, "tumour_vaf": 0.0235}, "tumour", True)
    assert "4 supporting reads in the tumour" in c and "below 5%" in c
    assert call_caution({"chrom": "17", "tumour_gt": "het", "tumour_dp": 165, "tumour_alt_reads": 165, "tumour_vaf": 1.0}, "tumour", True) is None
    # Octopus writes a genotype and a depth but no allele counts
    assert "no read counts" in call_caution({"chrom": "1", "sample_gt": "het", "sample_dp": None}, "sample", False)
    # a record kept with --include-filtered says what the caller thought of it
    assert "t_lod_fstar" in call_caution({"chrom": "1", "tumour_dp": 150, "tumour_alt_reads": 40, "tumour_vaf": 0.27, "input_filter": "t_lod_fstar"}, "tumour", True)


def test_report_says_what_was_left_out_and_where_frequencies_are_missing():
    from varanno.report import _input_limits, _input_summary, _variant
    meta = {"records_failing_the_callers_own_filters": 16724, "records_failing_the_callers_own_filters_by_filter": {"t_lod_fstar": 6918},
            "records_failing_filters_were": "left out", "genome_build_check": {"header": "contig lengths are GRCh38", "reference_alleles": "100.00% agree with GRCh38"}}
    covered = {str(i) for i in range(1, 23)} | {"X", "MT"}               # chromosome Y was never loaded
    s = _input_summary(meta, covered)
    assert s["records_failing_caller_filters"] == 16724 and s["frequency_chromosomes_missing"] == ["Y"] and "100.00%" in s["genome_build"]
    lim = _input_limits(meta, covered)
    assert any("16,724 records" in x and "left out" in x for x in lim) and any("chromosome(s) Y" in x for x in lim)
    row = {"chrom": "Y", "pos": 1, "ref": "A", "alt": "T", "report_as": "somatic", "reported_class": "uncertain",
           "oncogenicity_evidence": '[{"code": "OP4", "points": 1, "source": "frequency", "detail": "absent from population data"}]'}
    v = _variant(row, "tumour", covered)
    assert v["frequency_data_covers"] is False
    assert v["evidence"] == ["OP4 (+1): absent from population data"]      # the reason, not the bare code
    assert _variant(row | {"chrom": "1"}, "tumour", covered)["frequency_data_covers"] is True


# --- sex from the X chromosome ---------------------------------------------------

def _x_rows(het, hom):
    base = 3_000_000
    rows = [{"chrom": "X", "pos": base + i, "ref": "A", "alt": "G", "sample_gt": "het"} for i in range(het)]
    rows += [{"chrom": "X", "pos": base + het + i, "ref": "A", "alt": "G", "sample_gt": "hom"} for i in range(hom)]
    # not counted: the regions shared with the Y, and insertions or deletions
    rows += [{"chrom": "X", "pos": 1_000_000, "ref": "A", "alt": "G", "sample_gt": "het"}] * 500
    rows += [{"chrom": "X", "pos": base, "ref": "AT", "alt": "A", "sample_gt": "het"}] * 500
    return rows


def test_sex_from_the_x_chromosome():
    from varanno import sexcheck
    from varanno.germline.engine import load_rules
    R = load_rules()
    # HG002 (man) and HG001 (woman), DeepVariant exomes: 160 of 1,324 and 1,033 of 1,776 heterozygous
    m = sexcheck.check(_x_rows(160, 1164), "sample", R)
    assert m["inferred"] == "male" and m["x_variants"] == 1324 and m["agrees"] is None
    f = sexcheck.check(_x_rows(1033, 743), "sample", R, stated="female")
    assert f["inferred"] == "female" and f["agrees"] is True
    assert sexcheck.check(_x_rows(160, 1164), "sample", R, stated="female")["agrees"] is False
    assert sexcheck.check(_x_rows(3, 20), "sample", R)["inferred"] is None                  # a small panel: too few to tell
    assert sexcheck.check(_x_rows(300, 700), "sample", R)["inferred"] is None               # in between: nothing concluded


def test_report_uses_the_sex_check():
    from varanno.report import _sex_limits, _sex_line, _variant
    sx = {"x_variants": 1324, "heterozygous_fraction": 0.121, "stated": "female", "inferred": "male", "agrees": False}
    assert "THE REQUEST SAYS FEMALE" in _sex_line(sx) and "sample mix-up" in _sex_limits(sx)[0]
    assert _sex_limits(sx | {"agrees": True}) == []
    row = {"chrom": "X", "pos": 54470714, "ref": "T", "alt": "TG", "sample_gt": "hom", "sample_dp": 40, "sample_alt_reads": 40, "sample_vaf": 1.0, "reported_class": "uncertain"}
    assert _variant(row, "germline", None, male=True)["zygosity"] == "hemizygous"
    assert _variant(row, "germline", None, male=False)["zygosity"] == "homozygous"
    assert _variant(row | {"pos": 1_000_000}, "germline", None, male=True)["zygosity"] == "homozygous"      # shared with the Y: two copies
    # HG002, FGD1 c.527dup: heterozygous on a man's X, a ClinVar pathogenic variant, allele fraction 0.31
    v = _variant(row | {"sample_gt": "het", "sample_dp": 26, "sample_alt_reads": 8, "sample_vaf": 0.31}, "germline", None, male=True)
    assert "single X chromosome of a male" in v["call_caution"]
    assert _variant(row | {"sample_gt": "het", "sample_dp": 26, "sample_alt_reads": 8, "sample_vaf": 0.31}, "germline", None, male=False)["call_caution"] is None


def test_report_says_when_no_splice_predictions_were_loaded():
    from varanno.report import _splice_limits
    assert _splice_limits(0, 0) == []
    assert "No splice predictions" in _splice_limits(2, 0)[0]
    assert _splice_limits(2, 1) == []


def test_varscan_and_freebayes_read_counts():
    """Records copied from public example files: VarScan from the Galaxy tool
    tests (tools-iuc, varscan_mpileup_result1.vcf), FreeBayes from the same
    collection (freebayes-phix174-test1.vcf). VarScan's AD is one number, the
    variant reads, which the two-number reading of AD would miss."""
    from varanno.vcf import _call
    fmt = "GT:GQ:SDP:DP:RD:AD:FREQ:PVAL:RBQ:ABQ:RDF:RDR:ADF:ADR".split(":")
    c = _call(fmt, "0/1:0:41:33:31:2:6.06%:9.8E-1:30:32:22:9:2:0", 1, "A", "AC")
    assert (c["gt"], c["dp"], c["alt_reads"]) == ("het", 33, 2) and abs(c["vaf"] - 2 / 33) < 1e-9
    fb = "GT:DP:AD:RO:QR:AO:QA:GL".split(":")
    val = "0/1:9:7,2:7:478:2:70:-1.91487,0,-18.7749"
    with_ad = _call(fb, val, 1, "A", "G")
    drop = [i for i, k in enumerate(fb) if k != "AD"]       # older FreeBayes wrote no AD: RO and AO must give the same
    without = _call([fb[i] for i in drop], ":".join(val.split(":")[i] for i in drop), 1, "A", "G")
    assert with_ad == without and without["alt_reads"] == 2 and without["dp"] == 9


def test_report_says_when_the_file_was_never_filtered():
    from varanno.report import _input_limits
    said = lambda meta: [x for x in _input_limits(meta, None) if "no filter verdict" in x]
    assert said({"samples": {"sample": "S"}, "variants": 1000, "records_without_a_filter_verdict": 1000})
    assert not said({"samples": {"sample": "S"}, "variants": 1000, "records_without_a_filter_verdict": 12})
    assert not said({"samples": {"sample": "S"}, "variants": 1000})          # a run from before the count was kept
    assert [x for x in _input_limits({"variants": 5}, None) if "named no sample" in x]


def test_segmental_duplications_are_marked_and_cautioned(tmp_path):
    """PRSS1 c.47C>T (chr7:142750561) is called in the Genome in a Bottle exome of HG002 at 44% of 284 reads and is
    absent from its benchmark: reads of a near-identical copy. The first region below is the line of the NIST list
    holding it; the second is made up, to check that overlapping regions merge."""
    from varanno.ingest.regions import Regions, ingest_segdups
    from varanno.report import call_caution, _region_limits
    bed = tmp_path / "segdups.bed"
    bed.write_text("#chrom\tstart\tend\nchr7\t142731559\t142770298\nchr7\t142770200\t142772000\nchrUn_x\t1\t99\n")
    m = ingest_segdups(bed, tmp_path / "bundles", "test")
    assert m["rows"] == 2 and m["key"] == "region" and m["commercial_use"] == "yes"
    reg = Regions.load(tmp_path / "bundles" / "giab_segdups" / "test" / "data.parquet")
    assert reg.touches("7", 142750561) and reg.touches("7", 142771000) and not reg.touches("7", 142772001) and not reg.touches("8", 142750561)
    assert reg.touches("7", 142731559, "ACGT") and not reg.touches("7", 142731559)          # a deletion reaching into the region counts
    good = {"sample_gt": "het", "sample_dp": 284, "sample_alt_reads": 124, "sample_vaf": 0.437, "chrom": "7", "pos": 142750561}
    assert call_caution(good, "sample", False) is None
    said = call_caution(good | {"in_segmental_duplication": True}, "sample", False)
    assert "segmental duplication" in said and "Confirm" in said
    both = call_caution(good | {"in_segmental_duplication": True, "sample_dp": 3, "sample_alt_reads": 1}, "sample", False)
    assert both.startswith("Weak call") and "segmental duplication" in both
    assert _region_limits(False) and not _region_limits(True)


def test_memory_cap_defaults_to_half_of_what_is_free(tmp_path):
    from varanno.annotate import _default_memory
    f = tmp_path / "meminfo"
    f.write_text("MemTotal:       16000000 kB\nMemAvailable:   12288000 kB\n")
    assert _default_memory(str(f)) == "6000MB"
    f.write_text("MemTotal:       16000000 kB\nMemAvailable:   1000000 kB\n")
    assert _default_memory(str(f)) == "2048MB"                 # never below what an exome needs
    assert _default_memory(str(tmp_path / "absent")) is None  # not Linux: nothing is assumed


def test_common_call_at_a_failed_population_site_is_not_pathogenic():
    """KMT2C c.2447dup: likely pathogenic in the exomes of HG001 and HG002 from three callers, absent from both
    benchmarks, and in gnomAD at 50% of alleles with no homozygote at a site failing its filters."""
    from varanno.germline.engine import load_rules, frequency_evidence, conclude, Evidence
    rules = load_rules()
    row = {"gnomad_filter": "AS_VQSR", "gnomad_af": 0.4998, "csq_consequence": "frameshift"}
    ev = frequency_evidence(0.4998, "KMT2C", rules, True, row)
    assert [e.code for e in ev] == ["frequency_not_used", "common_at_failed_site"] and sum(e.points for e in ev) == 0
    lof = Evidence("PVS1", 8, "consequence", "frameshift")
    assert conclude([lof], rules).classification == "likely_pathogenic"
    assert conclude([lof] + ev, rules).classification == "uncertain"
    # PSPH c.275del: 2.8% overall but 29% in one population group, at a failed site; called in three callers' exomes of HG005
    one_group = frequency_evidence(0.028, "PSPH", rules, True, {"gnomad_filter": "AS_VQSR", "gnomad_af": 0.028, "gnomad_af_grpmax": 0.288})
    assert "common_at_failed_site" in [e.code for e in one_group]
    rare = frequency_evidence(0.003, "SMPD1", rules, True, {"gnomad_filter": "AS_VQSR", "gnomad_af": 0.003})
    assert [e.code for e in rare] == ["frequency_not_used"]              # a rare call at a failed site: nothing is concluded from it
    assert conclude([lof] + rare, rules).classification == "likely_pathogenic"


def test_report_cautions_a_call_at_a_site_the_population_data_failed():
    """SMPD1 c.564dup: listed as likely pathogenic (ClinVar, two stars) in five of five Genome in a Bottle people from
    one caller, in no benchmark; gnomAD fails the site."""
    from varanno.report import call_caution
    good = {"sample_gt": "het", "sample_dp": 374, "sample_alt_reads": 127, "sample_vaf": 0.34, "chrom": "11", "pos": 6391623}
    assert call_caution(good | {"gnomad_filter": "PASS"}, "sample", False) is None
    said = call_caution(good | {"gnomad_filter": "AS_VQSR"}, "sample", False)
    assert "failing its own quality filters (AS_VQSR)" in said and "Confirm" in said


def test_report_reads_whole_rows_only_for_variants_it_can_list(tmp_path, monkeypatch):
    """The report of a whole genome (4.9 million variants) was killed for lack of memory: every row was read whole."""
    import pyarrow as pa, pyarrow.parquet as pq
    from varanno import report
    n = 5000
    cls = ["benign"] * n
    cls[10], cls[20], cls[30] = "pathogenic", "uncertain", "uncertain"
    t = pa.table({"chrom": ["1"] * n, "pos": pa.array(range(1, n + 1), pa.int32()), "ref": ["A"] * n, "alt": ["G"] * n,
                  "csq_gene": ["BRCA1" if i == 10 else "G%d" % (i % 50) for i in range(n)], "sample_gt": ["het"] * n,
                  "reported_class": cls, "germline_class": cls, "germline_points": pa.array([8 if i == 10 else 4 if i == 20 else 0 for i in range(n)], pa.int32()),
                  "germline_evidence": ['[{"code": "PVS1", "points": 8, "source": "consequence", "detail": "x"}]' if i in (10, 20) else "[]" for i in range(n)],
                  "reported_basis": ["computed by varanno"] * n})
    f = tmp_path / "run.parquet"
    pq.write_table(t, f)
    rep = report.build(f, secondary_findings=True)
    assert rep["variants_analysed"] == n
    assert rep["counts"] | {"secondary_findings_genes": 1} == {"pathogenic_or_likely": 1, "pathogenic_or_likely_to_confirm_first": 0, "uncertain_listed": 1, "uncertain_not_listed": 1,
                                                               "benign_or_likely_not_listed": n - 3, "secondary_findings_genes": 1}
    assert [len(s["variants"]) for s in rep["sections"]][:2] == [1, 1]
    assert rep["secondary_findings"]["reportable_genes"] == ["BRCA1"]
    panel = report.build(f, panel_genes=["G20"], panel_name="p", secondary_findings=True)
    assert panel["variants_analysed"] == 100 and panel["panel"]["variants_outside_panel"] == n - 100
    assert panel["counts"]["pathogenic_or_likely"] == 0 and panel["counts"]["uncertain_listed"] == 1     # variant 20 is in gene G20
    assert panel["secondary_findings"]["reportable_genes"] == ["BRCA1"]                                  # looked for outside the panel too
