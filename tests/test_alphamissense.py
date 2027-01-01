import json
from pathlib import Path

import duckdb
import pytest

from varanno.annotate import annotate
from varanno.ingest import alphamissense, clinvar

DATA = Path(__file__).parent / "data"


def test_ingest_keeps_highest_score_per_variant(tmp_path):
    m = alphamissense.ingest(DATA / "alphamissense_mini.tsv", tmp_path)
    assert m["rows"] == 3 and m["commercial_use"] == "yes" and m["licence"] == "CC BY 4.0"
    path = tmp_path / "alphamissense" / m["version"] / "data.parquet"
    r = duckdb.sql(f"SELECT * FROM '{path}' WHERE pos=1000 AND alt='A'").to_arrow_table().to_pylist()[0]
    assert r["chrom"] == "1" and r["am_pathogenicity"] == pytest.approx(0.9123)
    assert r["am_class"] == "likely_pathogenic" and r["transcript_id"] == "ENST0001.1"


def test_two_sources_join_side_by_side(tmp_path):
    b = tmp_path / "bundles"
    clinvar.ingest(DATA / "clinvar_mini.vcf", b)
    alphamissense.ingest(DATA / "alphamissense_mini.tsv", b)
    out = tmp_path / "o.parquet"
    run = annotate(DATA / "sample.vcf", b, out)
    assert [s["source"] for s in run["sources_used"]] == ["alphamissense", "clinvar"]
    rows = {r["input_id"]: r for r in duckdb.sql(f"SELECT * FROM '{out}'").to_arrow_table().to_pylist()}
    assert len(rows) == 6
    a = rows["chr1:1000:G>A"]
    assert a["clinvar_clnsig"] == "Pathogenic" and a["alphamissense_am_class"] == "likely_pathogenic"
    assert rows["chr1:1000:G>T"]["alphamissense_am_pathogenicity"] == pytest.approx(0.1)
    assert rows["chr2:42:C>G"]["alphamissense_am_class"] is None


def test_duplicate_keys_in_a_bundle_are_refused(tmp_path):
    b = tmp_path / "bundles"
    clinvar.ingest(DATA / "clinvar_mini.vcf", b)
    src = next((b / "clinvar").iterdir())
    dst = b / "dup" / "v1"
    dst.mkdir(parents=True)
    p = src / "data.parquet"
    duckdb.sql(f"COPY (SELECT * FROM '{p}' UNION ALL SELECT * FROM '{p}') TO '{dst / 'data.parquet'}' (FORMAT PARQUET)")
    m = json.loads((src / "manifest.json").read_text()); m["source"] = "dup"
    (dst / "manifest.json").write_text(json.dumps(m))
    with pytest.raises(RuntimeError, match="duplicate variant keys"):
        annotate(DATA / "sample.vcf", b, tmp_path / "o.parquet")


def test_copy_with_noncommercial_header_is_kept_out_of_commercial_builds(tmp_path):
    src = (DATA / "alphamissense_mini.tsv").read_text().replace("CC BY 4.0", "CC BY-NC-SA 4.0")
    f = tmp_path / "am_nc.tsv"; f.write_text(src)
    b = tmp_path / "bundles"
    m = alphamissense.ingest(f, b)
    assert m["commercial_use"] == "no" and "NC" in m["licence_in_file"]
    run = annotate(DATA / "sample.vcf", b, tmp_path / "o.parquet", "commercial")
    assert run["sources_excluded_by_licence"] == ["alphamissense"]


def test_zenodo_record_licence_needs_the_published_file(tmp_path, monkeypatch):
    src = (DATA / "alphamissense_mini.tsv").read_text().replace("CC BY 4.0", "CC BY-NC-SA 4.0")
    f = tmp_path / "AlphaMissense_hg38.tsv"; f.write_text(src)
    with pytest.raises(ValueError, match="checksum differs"):
        alphamissense.ingest(f, tmp_path / "b", licence_record="zenodo")
    monkeypatch.setitem(alphamissense.ZENODO_MD5, "AlphaMissense_hg38.tsv.gz", alphamissense._md5(f))
    m = alphamissense.ingest(f, tmp_path / "b", licence_record="zenodo")
    assert m["commercial_use"] == "yes" and m["licence"].startswith("CC BY 4.0") and "NC" in m["licence"]
    assert m["licence_basis"] == alphamissense.ZENODO_RECORD and "NC" in m["licence_in_file"]
    # without the explicit choice the line inside the file still decides
    assert alphamissense.ingest(f, tmp_path / "c")["commercial_use"] == "no"
