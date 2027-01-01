"""Temporal hold-out truth set from two ClinVar releases.

Idea: classify with data frozen at the OLD release, then score against what
ClinVar says in the NEW release. Variants that moved from uncertain to a
confident class are the cases where foresight can be measured, and because
the answer was not in the old data, it cannot leak through ClinVar itself.

What this does not control, and a reader of the numbers should know:
  - Only variants that ClinVar resolved to pathogenic or benign are scored by
    default. A call on a variant that laboratories still hold uncertain is
    not counted as wrong, so "precision" here is an upper bound. Pass
    new_classes=("P", "B", "VUS") to include the variants first submitted as
    uncertain and count how many of those the engine calls anyway.
  - The other inputs (ClinGen, GenCC, gnomAD, predictors) are whatever is
    loaded, usually current, not frozen at the old release.
  - ClinVar's classes come from laboratories applying the same guideline to
    much the same public data, so agreement is agreement with peers, not
    with an independent clinical truth.
"""
from __future__ import annotations

from pathlib import Path

import duckdb

# Collapse ClinVar's germline terms to P (pathogenic or likely), B (benign or
# likely), VUS, CONFLICT or OTHER.
CLASS_SQL = """
CASE
  WHEN {c} IS NULL THEN 'ABSENT'
  WHEN {c} LIKE 'Conflicting%' THEN 'CONFLICT'
  WHEN regexp_matches({c}, '^(Pathogenic|Likely_pathogenic|Pathogenic/Likely_pathogenic)([|,/_].*)?$')
       AND NOT regexp_matches({c}, 'enign') THEN 'P'
  WHEN regexp_matches({c}, '^(Benign|Likely_benign|Benign/Likely_benign)([|,/_].*)?$')
       AND NOT regexp_matches({c}, 'athogenic') THEN 'B'
  WHEN {c} LIKE 'Uncertain_significance%' THEN 'VUS'
  ELSE 'OTHER'
END
"""


def build(old_parquet: str | Path, new_parquet: str | Path, out_parquet: str | Path, min_stars: int = 2,
          new_classes: tuple = ("P", "B")) -> dict:
    """Write the truth set and return summary counts.

    A truth row is a variant that is P or B in the new release at min_stars or
    more, and was VUS, CONFLICT or ABSENT in the old release. With "VUS" in
    new_classes, variants absent from the old release and uncertain in the new
    one are added: nobody has resolved them, so a confident call on one is an
    over-call, not a success.
    """
    assert set(new_classes) <= {"P", "B", "VUS"}
    classes = ", ".join(f"'{c}'" for c in new_classes if c != "VUS")
    vus = f"OR (new_class = 'VUS' AND old_class = 'ABSENT' AND new_stars >= {int(min_stars)})" if "VUS" in new_classes else ""
    o, n, out = (str(p).replace("'", "''") for p in (old_parquet, new_parquet, out_parquet))
    con = duckdb.connect()
    con.execute(
        f"""
        CREATE TABLE moves AS
        SELECT n.chrom, n.pos, n.ref, n.alt, n.gene,
               {CLASS_SQL.format(c='o.clnsig')} AS old_class, coalesce(o.stars, 0) AS old_stars,
               {CLASS_SQL.format(c='n.clnsig')} AS new_class, n.stars AS new_stars
        FROM read_parquet('{n}') n
        LEFT JOIN read_parquet('{o}') o USING (chrom, pos, ref, alt)
        """
    )
    con.execute(
        f"""
        COPY (
          SELECT * FROM moves
          WHERE (new_class IN ({classes}) AND new_stars >= {int(min_stars)}
                 AND old_class IN ('VUS', 'CONFLICT', 'ABSENT')) {vus}
          ORDER BY chrom, pos
        ) TO '{out}' (FORMAT PARQUET, COMPRESSION ZSTD)
        """
    )
    truth = dict(con.execute(
        f"SELECT old_class || '->' || new_class, count(*) FROM read_parquet('{out}') GROUP BY 1 ORDER BY 1").fetchall())
    flips = con.execute(
        "SELECT count(*) FROM moves WHERE (old_class='P' AND new_class='B') OR (old_class='B' AND new_class='P')"
    ).fetchone()[0]
    return {"truth_rows": sum(truth.values()), "by_move": truth, "serious_flips_p_b": flips, "min_stars": min_stars}


def score(truth_parquet: str | Path, calls_parquet: str | Path, call_column: str = "call") -> dict:
    """Score predicted classes (P, B or VUS) against the truth set.

    calls_parquet must hold chrom, pos, ref, alt and the call column.
    """
    t, c = (str(p).replace("'", "''") for p in (truth_parquet, calls_parquet))
    rows = duckdb.sql(
        f"""
        SELECT t.new_class AS truth, coalesce(c."{call_column}", 'VUS') AS call, count(*) AS n
        FROM read_parquet('{t}') t LEFT JOIN read_parquet('{c}') c USING (chrom, pos, ref, alt)
        GROUP BY 1, 2
        """
    ).fetchall()
    m = {(tr, ca): n for tr, ca, n in rows}
    g = lambda tr, ca: m.get((tr, ca), 0)
    p_total = sum(n for (tr, _), n in m.items() if tr == "P")
    b_total = sum(n for (tr, _), n in m.items() if tr == "B")
    total = p_total + b_total
    ratio = lambda a, b: round(a / b, 4) if b else None
    return {
        "n": total,
        "pathogenic_sensitivity": ratio(g("P", "P"), p_total),
        "benign_specificity": ratio(g("B", "B"), b_total),
        "left_uncertain": ratio(g("P", "VUS") + g("B", "VUS"), total),
        "serious_discordance": ratio(g("P", "B") + g("B", "P"), total),
    }
