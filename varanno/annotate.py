"""Annotate a VCF by joining it against source bundles with DuckDB."""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import duckdb
import pyarrow as pa

from . import __version__
from .bundle import find_bundles
from .normalize import normalize
from .vcf import read_vcf

KEY = ("chrom", "pos", "ref", "alt")


def _input_table(vcf_path: str | Path) -> pa.Table:
    cols: dict[str, list] = {"chrom": [], "pos": [], "ref": [], "alt": [], "input_id": []}
    for rec in read_vcf(vcf_path):
        c, p, r, a = normalize(rec.chrom, rec.pos, rec.ref, rec.alt)
        cols["chrom"].append(c); cols["pos"].append(p); cols["ref"].append(r); cols["alt"].append(a)
        cols["input_id"].append(f"{rec.chrom}:{rec.pos}:{rec.ref}>{rec.alt}")
    return pa.table(cols, schema=pa.schema([("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()),
                                            ("alt", pa.string()), ("input_id", pa.string())]))


def annotate(vcf_path: str | Path, bundle_root: str | Path, out_path: str | Path, profile: str = "commercial") -> dict:
    """Write annotated variants to out_path (.parquet or .tsv) and a run manifest beside it."""
    if profile not in ("commercial", "research"):
        raise ValueError(f"unknown profile {profile!r}")
    bundles = find_bundles(bundle_root)
    used, excluded = [], []
    for b in bundles:
        ok = profile == "research" or b.get("commercial_use") == "yes"
        (used if ok else excluded).append(b)

    con = duckdb.connect()
    variants = _input_table(vcf_path)  # noqa: F841  (referenced by DuckDB below)
    con.register("variants", variants)
    select = ["v.chrom", "v.pos", "v.ref", "v.alt", "v.input_id"]
    joins = []
    for n, b in enumerate(used):
        alias = f"s{n}"
        src = b["source"]
        path = b["path"].replace("'", "''")
        names = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{path}')").fetchall()]
        for col in names:
            if col not in KEY:
                select.append(f'{alias}."{col}" AS "{src}_{col}"')
        on = " AND ".join(f"v.{k} = {alias}.{k}" for k in KEY)
        joins.append(f"LEFT JOIN read_parquet('{path}') {alias} ON {on}")
    sql = f"SELECT {', '.join(select)} FROM variants v {' '.join(joins)}"
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    target = str(out_path).replace("'", "''")
    fmt = "(FORMAT PARQUET, COMPRESSION ZSTD)" if out_path.suffix == ".parquet" else "(FORMAT CSV, DELIMITER '\t', HEADER)"
    # A source with two rows for one variant would silently multiply the output.
    n_out = con.execute(f"SELECT count(*) FROM ({sql})").fetchone()[0]
    if n_out != variants.num_rows:
        raise RuntimeError(
            f"annotation produced {n_out} rows for {variants.num_rows} input variants; "
            "a source bundle has duplicate variant keys"
        )
    con.execute(f"COPY ({sql}) TO '{target}' {fmt}")

    keep = ("source", "version", "licence", "commercial_use", "input_sha256", "rows")
    run = {
        "varanno_version": __version__,
        "profile": profile,
        "input": Path(vcf_path).name,
        "variants": variants.num_rows,
        "run_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "sources_used": [{k: b.get(k) for k in keep} for b in used],
        "sources_excluded_by_licence": [b["source"] for b in excluded],
    }
    Path(str(out_path) + ".run.json").write_text(json.dumps(run, indent=2) + "\n")
    return run
