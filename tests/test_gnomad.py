from pathlib import Path

import duckdb
import pytest

from varanno.annotate import annotate
from varanno.germline.engine import classify, load_rules
from varanno.ingest import clinvar, gnomad

DATA = Path(__file__).parent / "data"


def test_ingest_keeps_only_needed_fields(tmp_path):
    m = gnomad.ingest(DATA / "gnomad_mini.vcf.gz", tmp_path, "vtest", part="chr1")
    assert m["rows"] == 2 and m["parts"]["chr1"]["pass_rows"] == 1 and m["commercial_use"] == "yes"
    rows = duckdb.sql(f"SELECT * FROM '{tmp_path}/gnomad/vtest/parts/*.parquet' ORDER BY pos").to_arrow_table().to_pylist()
    a, b = rows
    assert (a["chrom"], a["pos"], a["ac"], a["an"], a["grpmax"]) == ("1", 1000, 3, 1000000, "sas")
    assert a["af_grpmax"] == pytest.approx(2.5e-05) and a["af_sas"] == pytest.approx(2.5e-05) and a["af_eas"] is None
    assert b["filter"] == "AS_VQSR" and b["af_afr"] == pytest.approx(0.21) and b["nhomalt"] == 5000
    assert "vep" not in a and "af_xx" not in a


def test_parts_accumulate_under_one_version(tmp_path):
    gnomad.ingest(DATA / "gnomad_mini.vcf.gz", tmp_path, "vtest", part="a")
    m = gnomad.ingest(DATA / "gnomad_mini.vcf.gz", tmp_path, "vtest", part="b")
    assert set(m["parts"]) == {"a", "b"} and m["rows"] == 4


def test_frequency_flows_into_classification(tmp_path):
    b = tmp_path / "bundles"
    clinvar.ingest(DATA / "clinvar_mini.vcf", b)
    gnomad.ingest(DATA / "gnomad_mini.vcf.gz", b, "vtest", part="chr1")
    out = tmp_path / "o.parquet"
    annotate(DATA / "sample.vcf", b, out)
    rows = {r["input_id"]: r for r in duckdb.sql(f"SELECT * FROM '{out}'").to_arrow_table().to_pylist()}
    rules = load_rules()
    common = classify(rows["chr7:3000:A>T"], rules, have_frequency_data=True)
    # 21% in gnomAD, but gnomAD failed the site (AS_VQSR): no frequency evidence either way
    assert common.classification == "uncertain" and common.evidence[0].code == "frequency_not_used" and common.points == 0
    passed = classify(rows["chr7:3000:A>T"] | {"gnomad_filter": "PASS", "gnomad_faf95_max": 0.2}, rules, have_frequency_data=True)
    assert passed.classification == "benign" and passed.evidence[0].code == "BA1"
    # the test file gives neither the cautious estimate nor the number of alleles behind the 21%: not enough for BA1
    bare = classify(rows["chr7:3000:A>T"] | {"gnomad_filter": "PASS"}, rules, have_frequency_data=True)
    assert bare.classification == "uncertain" and bare.evidence[0].code == "BA1_not_reached"
    rare = classify(rows["chr1:1000:G>A"], rules, have_frequency_data=True)
    assert rare.to_dict()["codes"] == "PM2_Supporting(+1)"
    absent = classify(rows["chr2:42:C>G"], rules, have_frequency_data=True)
    assert absent.evidence[0].detail == "absent from population data"
