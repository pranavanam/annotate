import json
from pathlib import Path

import duckdb
import pytest

from varanno.annotate import annotate
from varanno.bundle import find_bundles
from varanno.ingest import clinvar

DATA = Path(__file__).parent / "data"


@pytest.fixture()
def bundles(tmp_path):
    clinvar.ingest(DATA / "clinvar_mini.vcf", tmp_path / "bundles")
    return tmp_path / "bundles"


def test_ingest_manifest_and_rows(bundles):
    (m,) = find_bundles(bundles)
    assert m["source"] == "clinvar" and m["version"] == "2026-12-28"
    assert m["rows"] == 4 and m["skipped_noncanonical"] == 1
    assert m["commercial_use"] == "yes" and len(m["input_sha256"]) == 64
    rows = duckdb.sql(f"SELECT * FROM read_parquet('{m['path']}') ORDER BY chrom, pos").fetchall()
    assert len(rows) == 4


def test_ingest_fields(bundles):
    (m,) = find_bundles(bundles)
    q = lambda where: duckdb.sql(f"SELECT * FROM read_parquet('{m['path']}') WHERE {where}").to_arrow_table().to_pylist()[0]
    a = q("pos = 1000")
    assert (a["clnsig"], a["stars"], a["gene"], a["consequence"]) == ("Pathogenic", 3, "GENE1", "missense_variant")
    b = q("pos = 2000")
    assert b["gene"] == "GENE2|GENE3" and b["stars"] == 1
    assert b["consequence"] == "frameshift_variant|intron_variant"
    c = q("pos = 3000")
    assert c["stars"] == 0 and c["oncogenicity"] == "Oncogenic" and c["somatic_impact"] == "Tier_I_-_Strong"
    assert q("chrom = 'MT'")["stars"] == 2


def test_annotate_joins_after_normalisation(bundles, tmp_path):
    out = tmp_path / "out.parquet"
    run = annotate(DATA / "sample.vcf", bundles, out)
    assert run["variants"] == 6  # multi-allelic site split in two
    rows = {r["input_id"]: r for r in duckdb.sql(f"SELECT * FROM read_parquet('{out}')").to_arrow_table().to_pylist()}
    assert rows["chr1:1000:G>A"]["clinvar_clnsig"] == "Pathogenic"
    assert rows["chr1:1000:G>T"]["clinvar_clnsig"] is None
    # CAGT>CT in the sample is the same deletion as CAG>C in ClinVar
    assert rows["chr1:2000:CAGT>CT"]["clinvar_clnsig"] == "Likely_benign"
    assert rows["chr7:3000:A>T"]["clinvar_oncogenicity"] == "Oncogenic"
    assert rows["chrM:500:A>G"]["clinvar_stars"] == 2
    assert rows["chr2:42:C>G"]["clinvar_clnsig"] is None


def test_run_manifest_pins_source_versions(bundles, tmp_path):
    out = tmp_path / "out.tsv"
    annotate(DATA / "sample.vcf", bundles, out)
    run = json.loads(Path(str(out) + ".run.json").read_text())
    assert run["profile"] == "commercial"
    assert run["sources_used"][0]["source"] == "clinvar" and run["sources_used"][0]["version"] == "2026-12-28"
    assert out.read_text().splitlines()[0].startswith("chrom\tpos\tref\talt")


def test_commercial_profile_drops_restricted_bundle(bundles, tmp_path):
    # Fake a restricted source bundle by copying ClinVar's and flipping its licence flag.
    src = next((bundles / "clinvar").iterdir())
    dst = bundles / "restricted" / "v1"
    dst.mkdir(parents=True)
    (dst / "data.parquet").write_bytes((src / "data.parquet").read_bytes())
    m = json.loads((src / "manifest.json").read_text())
    m.update(source="restricted", commercial_use="no")
    (dst / "manifest.json").write_text(json.dumps(m))
    com = annotate(DATA / "sample.vcf", bundles, tmp_path / "c.parquet", "commercial")
    res = annotate(DATA / "sample.vcf", bundles, tmp_path / "r.parquet", "research")
    assert com["sources_excluded_by_licence"] == ["restricted"]
    assert [s["source"] for s in res["sources_used"]] == ["clinvar", "restricted"]
    cols = duckdb.sql(f"SELECT * FROM read_parquet('{tmp_path / 'c.parquet'}')").columns
    assert not any(c.startswith("restricted_") for c in cols)
