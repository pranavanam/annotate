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
    assert got[1049980]["TUMOR"] == {"gt": None, "dp": 78, "alt_reads": 78, "vaf": 1.0}
    assert got[1049980]["NORMAL"] == {"gt": None, "dp": 195, "alt_reads": 0, "vaf": 0.0}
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
