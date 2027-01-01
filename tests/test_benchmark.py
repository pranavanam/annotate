import duckdb
import pytest

from varanno.benchmark import temporal


def _write(path, rows):
    duckdb.sql("CREATE OR REPLACE TABLE t (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gene VARCHAR, clnsig VARCHAR, stars TINYINT)")
    for r in rows:
        duckdb.execute("INSERT INTO t VALUES (?,?,?,?,?,?,?)", r)
    duckdb.sql(f"COPY t TO '{path}' (FORMAT PARQUET)")


@pytest.fixture()
def truth(tmp_path):
    old = [("1", 1, "A", "G", "G1", "Uncertain_significance", 1),
           ("1", 2, "A", "G", "G1", "Conflicting_classifications_of_pathogenicity", 1),
           ("1", 3, "A", "G", "G1", "Pathogenic", 2),
           ("1", 4, "A", "G", "G1", "Uncertain_significance", 1),
           ("1", 6, "A", "G", "G1", "Benign", 2)]
    new = [("1", 1, "A", "G", "G1", "Pathogenic/Likely_pathogenic", 2),   # VUS -> P
           ("1", 2, "A", "G", "G1", "Likely_benign", 3),                  # CONFLICT -> B
           ("1", 3, "A", "G", "G1", "Pathogenic", 2),                     # unchanged, not truth
           ("1", 4, "A", "G", "G1", "Likely_pathogenic", 1),              # too few stars
           ("1", 5, "A", "G", "G1", "Benign", 2),                         # ABSENT -> B
           ("1", 6, "A", "G", "G1", "Pathogenic", 3),                     # serious flip, not truth
           ("1", 7, "A", "G", "G1", "Pathogenic|drug_response", 2)]       # ABSENT -> P
    _write(tmp_path / "old.parquet", old)
    _write(tmp_path / "new.parquet", new)
    out = tmp_path / "truth.parquet"
    summary = temporal.build(tmp_path / "old.parquet", tmp_path / "new.parquet", out)
    return out, summary


def test_truth_set_selection(truth):
    out, s = truth
    assert s["truth_rows"] == 4 and s["serious_flips_p_b"] == 1
    assert s["by_move"] == {"ABSENT->B": 1, "ABSENT->P": 1, "CONFLICT->B": 1, "VUS->P": 1}
    assert sorted(r[0] for r in duckdb.sql(f"SELECT pos FROM '{out}'").fetchall()) == [1, 2, 5, 7]


def test_score(truth, tmp_path):
    out, _ = truth
    duckdb.sql("CREATE OR REPLACE TABLE c (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, call VARCHAR)")
    duckdb.sql("INSERT INTO c VALUES ('1',1,'A','G','P'), ('1',2,'A','G','P'), ('1',5,'A','G','B')")  # pos 7 has no call
    duckdb.sql(f"COPY c TO '{tmp_path / 'calls.parquet'}' (FORMAT PARQUET)")
    r = temporal.score(out, tmp_path / "calls.parquet")
    assert r == {"n": 4, "pathogenic_sensitivity": 0.5, "benign_specificity": 0.5,
                 "left_uncertain": 0.25, "serious_discordance": 0.25}


def test_uncertain_variants_can_be_scored_as_over_calls(tmp_path):
    """The default truth set holds only variants ClinVar resolved, so a call
    on a variant laboratories still hold uncertain never counts against us."""
    old = [("1", 1, "A", "G", "G1", "Uncertain_significance", 1)]
    new = [("1", 1, "A", "G", "G1", "Pathogenic", 2),                    # VUS -> P
           ("1", 2, "A", "G", "G1", "Uncertain_significance", 1),        # newly submitted, uncertain
           ("1", 3, "A", "G", "G1", "Uncertain_significance", 0),        # too few stars
           ("1", 4, "A", "G", "G1", "Benign", 1)]                        # ABSENT -> B
    _write(tmp_path / "old.parquet", old)
    _write(tmp_path / "new.parquet", new)
    out = tmp_path / "truth.parquet"
    assert temporal.build(tmp_path / "old.parquet", tmp_path / "new.parquet", out, min_stars=1)["truth_rows"] == 2
    s = temporal.build(tmp_path / "old.parquet", tmp_path / "new.parquet", out, min_stars=1, new_classes=("P", "B", "VUS"))
    assert s["by_move"] == {"ABSENT->B": 1, "ABSENT->VUS": 1, "VUS->P": 1}
