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
