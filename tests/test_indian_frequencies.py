"""Indian population frequencies: the GenomeIndia source, its licence gate, and --ancestry ind."""
import copy
import io
import tarfile
from pathlib import Path

import duckdb
import pyarrow.parquet as pq
import pytest

from varanno.annotate import annotate
from varanno.germline.engine import classify, load_rules, patient_population_af, population_max
from varanno.ingest import clinvar, genomeindia, gnomad
from varanno.pipeline import run
from varanno.registry import load_registry
from varanno.somatic.engine import _af

DATA = Path(__file__).parent / "data"
R = load_rules()
# the file has no header; columns: chromosome, position, unused id, ref, alt, frequency
LINES = ("chr1\t1000\t.\tG\tA\t0.0731\n"
         "chr1\t1500\t.\tCAA\tCA\t0.002\n"          # written with a shared last base: stored as CA>C
         "chr1\t1500\t.\tCA\tC\t0.001\n"            # the same deletion again: carriers add up
         "chr1\t1600\t.\tT\t*\t0.3\n"               # symbolic allele
         "chr1\t1700\t.\tT\tC\t0\n"                 # nobody carries it
         "chrUn_KI270742v1\t5\t.\tA\tT\t0.1\n")


def codes(row, rules=R):
    return [e.code for e in classify({"csq_consequence": "missense"} | row, rules, have_frequency_data=True).evidence]


def test_ingest_reads_a_chromosome_file_and_the_archive(tmp_path):
    f = tmp_path / "GI_9768_AF_chr1.tsv"
    f.write_text(LINES)
    m = genomeindia.ingest(f, tmp_path / "b1")
    assert m["rows"] == 2 and m["genomes"] == 9768 and m["parts"]["chr1"]["lines_skipped"] == 3
    assert m["parts"]["chr1"]["written_twice_and_added"] == 1
    rows = duckdb.sql(f"SELECT * FROM '{tmp_path}/b1/genomeindia/*/parts/*.parquet' ORDER BY pos").fetchall()
    assert rows[0][:4] == ("1", 1000, "G", "A") and rows[0][4] == pytest.approx(0.0731)
    assert rows[1][:4] == ("1", 1500, "CA", "C") and rows[1][4] == pytest.approx(0.003)
    # the archive as the data centre publishes it: one member per chromosome
    tgz = tmp_path / "9768GI_SummaryStats.tar.gz"
    with tarfile.open(tgz, "w:gz") as tar:
        for name, text in (("GI_AF_chr1.tsv", LINES), ("GI_AF_chr2.tsv", "chr2\t42\t.\tC\tG\t0.5\n")):
            info = tarfile.TarInfo(f"9768GI_SummaryStats/{name}")
            info.size = len(text)
            tar.addfile(info, io.BytesIO(text.encode()))
    m = genomeindia.ingest(tgz, tmp_path / "b2", version="vtest")
    assert sorted(m["parts"]) == ["chr1", "chr2"] and m["rows"] == 3 and len(m["input_sha256"]) == 64 and m["input_bytes"] == tgz.stat().st_size


def test_the_source_is_research_only_and_the_commercial_profile_leaves_it_out(tmp_path):
    src = load_registry()["genomeindia"]
    assert src.commercial_use == "no" and not src.allowed("commercial") and src.allowed("research")
    assert load_registry()["gnomad"].licence.startswith("CC0")
    b = tmp_path / "bundles"
    clinvar.ingest(DATA / "clinvar_mini.vcf", b)
    (tmp_path / "gi.tsv").write_text(LINES)
    genomeindia.ingest(tmp_path / "gi.tsv", b)
    vcf = tmp_path / "in.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1000\t.\tG\tA\t.\t.\t.\n")
    com = annotate(vcf, b, tmp_path / "c.parquet", profile="commercial")
    assert "genomeindia" in com["sources_excluded_by_licence"] and "genomeindia_af" not in pq.read_table(tmp_path / "c.parquet").column_names
    annotate(vcf, b, tmp_path / "r.parquet", profile="research")
    assert pq.read_table(tmp_path / "r.parquet").to_pylist()[0]["genomeindia_af"] == pytest.approx(0.0731)


def test_indian_frequency_joins_the_maximum_for_every_patient():
    rare = {"gnomad_af_grpmax": 0.00001}
    assert codes(rare) == ["PM2_Supporting"]
    assert codes(rare | {"genomeindia_af": 0.0731}) == ["BA1"]              # common in India, whatever gnomAD holds
    assert codes(rare | {"genomeindia_af": 0.002}) == []                    # too frequent in India for PM2
    assert codes({"genomeindia_af": 0.002}) == []                           # not in gnomAD at all, yet seen in India
    assert codes(rare | {"genomeindia_af": 0.00005}) == ["PM2_Supporting"]  # one carrier in 9,768 is still rare
    assert codes({"gnomad_af_grpmax": 0.08, "genomeindia_af": 0.0001}) == ["BA1"]   # it can only raise the frequency used
    e = classify({"csq_consequence": "missense", "genomeindia_af": 0.0731} | rare, R, have_frequency_data=True).evidence[0]
    assert "GenomeIndia" in e.detail
    assert population_max(rare, R) == (pytest.approx(0.00001), None) and population_max({}, R) == (None, None)
    # the ClinGen exception list still holds for a variant common only in India
    hfe = {"csq_gene": "HFE", "csq_hgvs_c": "c.845G>A", "gnomad_af_grpmax": 0.001, "genomeindia_af": 0.06}
    assert codes(hfe) == ["BA1_not_applied"]
    # a site gnomAD failed says nothing by itself, but the Indian data still speaks; gnomAD's number is not read
    bad = {"gnomad_af_grpmax": 0.2, "gnomad_filter": "AS_VQSR"}
    # (at 5% or more it is also marked as a common variant or recurrent artefact, which blocks a pathogenic class and scores nothing)
    assert codes(bad) == ["frequency_not_used", "common_at_failed_site"] and codes(bad | {"genomeindia_af": 0.0731}) == ["BA1"]
    assert codes(bad | {"genomeindia_af": 0.002}) == [] and population_max(bad | {"genomeindia_af": 0.002}, R)[0] == pytest.approx(0.002)
    assert patient_population_af(bad | {"gnomad_af_sas": 0.3, "genomeindia_af": 0.002}, "ind", R) == pytest.approx(0.002)
    # with the source taken out of the rules, its column is ignored
    r2 = copy.deepcopy(R)
    r2["frequency"]["other_populations"] = []
    assert codes(rare | {"genomeindia_af": 0.0731}, r2) == ["PM2_Supporting"]
    # tumour side: the same maximum filters inherited variants
    assert _af({"gnomad_af_grpmax": 0.001, "genomeindia_af": 0.02}) == pytest.approx(0.02) and _af({"genomeindia_af": 0.02}) == pytest.approx(0.02)
    assert _af({"gnomad_af": 0.3}) == pytest.approx(0.3) and _af({}) is None


def test_ancestry_ind_reads_south_asian_and_any_indian_source():
    row = {"gnomad_af_sas": 0.01, "gnomad_af_nfe": 0.2, "genomeindia_af": 0.03}
    assert patient_population_af(row, "ind", R) == pytest.approx(0.03)
    assert patient_population_af({"gnomad_af_sas": 0.01}, "ind", R) == pytest.approx(0.01)      # commercial profile: gnomAD only
    assert patient_population_af(row, "sas", R) == pytest.approx(0.01)
    assert patient_population_af(row, "nfe", R) == pytest.approx(0.2) and patient_population_af({}, "ind", R) is None


def test_run_with_ancestry_ind(tmp_path):
    b = tmp_path / "bundles"
    clinvar.ingest(DATA / "clinvar_mini.vcf", b)
    gnomad.ingest(DATA / "gnomad_mini.vcf.gz", b, "vtest", part="chr1")
    (tmp_path / "gi.tsv").write_text(LINES)
    genomeindia.ingest(tmp_path / "gi.tsv", b)
    vcf = tmp_path / "p.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\nchr1\t1000\t.\tG\tA\t.\t.\t.\tGT:AD:DP\t0/1:10,10:20\n")
    s = run(vcf, tmp_path / "c.parquet", b, ancestry="ind")
    row = pq.read_table(tmp_path / "c.parquet").to_pylist()[0]
    assert s["germline"]["patient_population"] == "Indian" and row["patient_population_af"] == pytest.approx(2.5e-05)
    assert row["germline_class"] != "benign" and row["gnomad_an_sas"] is None
    run(vcf, tmp_path / "r.parquet", b, ancestry="ind", profile="research")
    row = pq.read_table(tmp_path / "r.parquet").to_pylist()[0]
    assert row["patient_population_af"] == pytest.approx(0.0731) and row["germline_class"] == "benign" and "GenomeIndia" in row["germline_evidence"]


def test_gnomad_keeps_how_well_each_population_was_examined(tmp_path):
    import gzip
    f = tmp_path / "g.vcf.gz"
    with gzip.open(f, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr1\t1000\t.\tG\tA\t.\tPASS\tAC=3;AN=1000000;AF=3e-06;AF_sas=2.5e-05;AN_sas=90000;nhomalt_sas=1;fafmax_faf95_max=4e-06\n")
    gnomad.ingest(f, tmp_path, "vtest", part="chr1")
    row = duckdb.sql(f"SELECT an_sas, nhomalt_sas, an_nfe, faf95_max FROM '{tmp_path}/gnomad/vtest/parts/*.parquet'").fetchall()[0]
    assert row[:3] == (90000, 1, None) and row[3] == pytest.approx(4e-06)


# ---- gnomAD exomes and genomes together (the joint files)

def _joint_line(pos, flt, **info):
    return f"chr1\t{pos}\t.\tG\tA\t.\t{flt}\t" + ";".join(f"{k}={v}" for k, v in info.items())


JOINT = [
    # passed in both: the counts of both together
    _joint_line(1000, "PASS", AC_joint=30, AN_joint=1000, AF_joint=0.03, grpmax_joint="sas", AF_grpmax_joint=0.06, AF_joint_sas=0.06, AN_joint_sas=200,
                nhomalt_joint_sas=1, fafmax_faf95_max_joint=0.05, AC_exomes=0, AN_exomes=10, AF_exomes=0, AC_genomes=30, AN_genomes=990, AF_genomes=0.0303),
    # the exomes failed: the genomes alone speak
    _joint_line(1010, "EXOMES_FILTERED", AC_joint=90, AN_joint=2000, AF_joint=0.045, AF_grpmax_joint=0.5, AC_exomes=80, AN_exomes=1000, AF_exomes=0.08,
                AC_genomes=10, AN_genomes=1000, AF_genomes=0.01, grpmax_genomes="nfe", AF_grpmax_genomes=0.02, AF_genomes_sas=0.004),
    # failed in both: kept without numbers
    _joint_line(1020, "BOTH_FILTERED", AC_joint=5, AN_joint=100, AF_joint=0.05),
    # nobody carries it in the data that passed (the genomes failed, the exomes have none)
    _joint_line(1030, "GENOMES_FILTERED", AC_joint=3, AN_joint=100, AF_joint=0.03, AC_exomes=0, AN_exomes=50, AF_exomes=0, AC_genomes=3, AN_genomes=50, AF_genomes=0.06),
    _joint_line(5000, "PASS", AC_joint=1, AN_joint=100, AF_joint=0.01),        # outside the stretches asked for
]


def test_joint_counts_come_from_the_data_that_passed(tmp_path):
    from varanno.ingest import gnomad_joint
    a = gnomad_joint.parse_line(JOINT[0])
    assert (a["data"], a["ac"], a["an"], a["grpmax"], a["an_sas"], a["nhomalt_sas"]) == ("joint", 30, 1000, "sas", 200, 1)
    assert a["af_max"] == pytest.approx(0.06) and a["af_sas"] == pytest.approx(0.06) and a["faf95_max"] == pytest.approx(0.05)
    b = gnomad_joint.parse_line(JOINT[1])
    assert (b["data"], b["ac"], b["grpmax"]) == ("genomes", 10, "nfe") and b["af_max"] == pytest.approx(0.02) and b["af_sas"] == pytest.approx(0.004)
    c = gnomad_joint.parse_line(JOINT[2])
    assert c["data"] is None and "af" not in c and gnomad_joint.parse_line(JOINT[3]) is None
    # the fast path (fields looked for in the file's own order) reads the same
    header = [f"##INFO=<ID={k},Number=A,Type=Float,Description=\"x\">" for k in
              ("AC_joint", "AN_joint", "AF_joint", "grpmax_joint", "AF_grpmax_joint", "AF_joint_sas", "AN_joint_sas", "nhomalt_joint_sas", "fafmax_faf95_max_joint",
               "AC_exomes", "AN_exomes", "AF_exomes", "AC_genomes", "AN_genomes", "AF_genomes", "grpmax_genomes", "AF_grpmax_genomes", "AF_genomes_sas")]
    order = gnomad_joint.field_order(header)
    assert [gnomad_joint.parse_line(x, order) for x in JOINT] == [gnomad_joint.parse_line(x) for x in JOINT]
    # one chromosome, read by stretches; the fetcher stands in for the indexed file
    asked = []

    def fetch(chrom, start0, end):
        asked.append((chrom, start0, end))
        return [JOINT[0]] + [x for x in JOINT if start0 < int(x.split("\t")[1]) <= end]       # the first line twice
    m = gnomad_joint.ingest("joint.chr{chrom}.vcf.bgz", tmp_path, "vtest", "chr1", blocks=[(990, 1040)], fetch=fetch)
    assert asked == [("chr1", 989, 1040)] and m["rows"] == 3 and m["commercial_use"] == "yes"
    assert m["parts"]["chr1"]["counts_taken_from"] == {"joint": 1, "genomes": 1, "failed in both": 1}
    rows = duckdb.sql(f"SELECT pos, data, af_max FROM '{tmp_path}/gnomad_joint/vtest/parts/*.parquet' ORDER BY pos").fetchall()
    assert [r[:2] for r in rows] == [(1000, "joint"), (1010, "genomes"), (1020, None)] and rows[2][2] is None


def test_coding_stretches_are_padded_and_merged(tmp_path):
    import pyarrow as pa
    from varanno.ingest.gnomad_joint import coding_blocks
    t = pa.table({"chrom": ["1", "1", "2"], "cds_starts": [[1000, 1500], [9000], [50]], "cds_ends": [[1100, 1600], [9100], [60]]})
    pq.write_table(t, tmp_path / "gm.parquet")
    assert coding_blocks(tmp_path / "gm.parquet", "chr1", pad=20, merge_gap=400) == [(980, 1620), (8980, 9120)]
    assert coding_blocks(tmp_path / "gm.parquet", "1", pad=20, merge_gap=100) == [(980, 1120), (1480, 1620), (8980, 9120)]


def test_genomes_show_what_the_exome_capture_missed():
    # absent from the exomes, 6% in exomes and genomes together: common, not rare
    assert codes({}) == ["PM2_Supporting"]
    assert codes({"gnomad_joint_af_max": 0.06}) == ["BA1"] and codes({"gnomad_joint_af_max": 0.002}) == []
    e = classify({"csq_consequence": "missense", "gnomad_joint_af_max": 0.06}, R, have_frequency_data=True).evidence[0]
    assert "exomes and genomes together" in e.detail
    # a site the exomes failed, which the genomes passed
    assert codes({"gnomad_af_grpmax": 0.3, "gnomad_filter": "AC0", "gnomad_joint_af_max": 0.00002}) == ["PM2_Supporting"]
    # the patient's own population is read from the joint counts too
    row = {"gnomad_af_sas": 0.001, "gnomad_joint_af_sas": 0.004, "gnomad_joint_af_nfe": 0.2}
    assert patient_population_af(row, "sas", R) == pytest.approx(0.004) and patient_population_af(row, "ind", R) == pytest.approx(0.004)
    assert _af({"gnomad_af_grpmax": 0.001, "gnomad_joint_af_max": 0.03}) == pytest.approx(0.03)
    from varanno.report import _highest
    assert _highest({"gnomad_af_grpmax": 0.001, "gnomad_grpmax": "nfe", "gnomad_joint_af_max": 0.03, "gnomad_joint_grpmax": "sas"})["frequency_highest_population"] == "South Asian"
    assert _highest({"gnomad_af_grpmax": 0.3, "gnomad_filter": "AC0"})["frequency_highest"] is None
