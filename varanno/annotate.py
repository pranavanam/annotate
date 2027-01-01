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


CALL_FIELDS = (("gt", pa.string()), ("dp", pa.int32()), ("alt_reads", pa.int32()), ("vaf", pa.float32()))


def _input_table(vcf_path: str | Path, roles: dict[str, str] | None = None, ref_fetch=None, moved: list | None = None) -> tuple[pa.Table, int]:
    """Variants of the VCF. roles maps a role (sample, tumour, normal) to a
    sample name; each role then gets <role>_gt, _dp, _alt_reads and _vaf
    columns, and a variant none of them carries is left out and counted."""
    from .vcf import read_vcf_calls
    roles = roles or {}
    cols: dict[str, list] = {"chrom": [], "pos": [], "ref": [], "alt": [], "input_id": []}
    cols |= {f"{r}_{f}": [] for r in roles for f, _ in CALL_FIELDS}
    dropped = 0
    it = ((rec, {}) for rec in read_vcf(vcf_path)) if not roles else read_vcf_calls(vcf_path, list(roles.values()))
    for rec, calls in it:
        if roles and not any(c["gt"] in ("het", "hom", "hemi") or (c["alt_reads"] or 0) > 0 or (c["gt"] is None and (c["vaf"] or 0) > 0)
                             for c in calls.values()):
            dropped += 1
            continue
        c, p, r, a = normalize(rec.chrom, rec.pos, rec.ref, rec.alt, ref_fetch)
        if moved is not None and ref_fetch is not None and len(rec.ref) != len(rec.alt) and (p, r, a) != normalize(rec.chrom, rec.pos, rec.ref, rec.alt)[1:]:
            moved.append(f"{rec.chrom}:{rec.pos}:{rec.ref}>{rec.alt}")
        cols["chrom"].append(c); cols["pos"].append(p); cols["ref"].append(r); cols["alt"].append(a)
        cols["input_id"].append(f"{rec.chrom}:{rec.pos}:{rec.ref}>{rec.alt}")
        for role, name in roles.items():
            for f, _ in CALL_FIELDS:
                cols[f"{role}_{f}"].append(calls[name][f])
    schema = [("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()), ("input_id", pa.string())]
    schema += [(f"{r}_{f}", t) for r in roles for f, t in CALL_FIELDS]
    return pa.table(cols, schema=pa.schema(schema)), dropped


def add_consequences(variants: pa.Table, models) -> pa.Table:
    """Append csq_* columns from the MANE Select gene models (a path, or the loaded models)."""
    from .consequence import Consequence, GeneModels
    gm = models if isinstance(models, GeneModels) else GeneModels.load(models)
    fields = list(Consequence().to_dict())
    cols: dict[str, list] = {f: [] for f in fields}
    cache: dict[tuple, dict] = {}
    for c, p, r, a in zip(*(variants.column(k).to_pylist() for k in KEY)):
        k = (c, p, r, a)
        d = cache.get(k)
        if d is None:
            d = cache[k] = gm.annotate(c, p, r, a).to_dict()
        for f in fields:
            cols[f].append(d[f])
    types = {"cds_pos": pa.int32(), "protein_pos": pa.int32(), "protein_len": pa.int32(), "intron_offset": pa.int32(), "exon_edge": pa.int32(), "other_coding": pa.bool_(), "frac_lost": pa.float32()}
    for f in fields:
        name = "csq_consequence" if f == "consequence" else f"csq_{f}"
        variants = variants.append_column(name, pa.array(cols[f], type=types.get(f, pa.string())))
    return variants


def annotate(vcf_path: str | Path, bundle_root: str | Path, out_path: str | Path, profile: str = "commercial",
             roles: dict[str, str] | None = None, genome: str | Path | None = None) -> dict:
    """Write annotated variants to out_path (.parquet or .tsv) and a run manifest beside it.

    roles, e.g. {"tumour": "T1", "normal": "N1"} or {"sample": "NA12878"}, adds
    each sample's genotype, depth and allele fraction; see _input_table."""
    if profile not in ("commercial", "research"):
        raise ValueError(f"unknown profile {profile!r}")
    bundles = find_bundles(bundle_root)
    used, excluded = [], []
    for b in bundles:
        ok = profile == "research" or b.get("commercial_use") == "yes"
        (used if ok else excluded).append(b)

    con = duckdb.connect()
    # Insertions and deletions are moved to their left-most position before any
    # look-up, as the sources store them. With a genome file that works
    # everywhere; without one, wherever the gene models hold the reference.
    models = next((b for b in used if b.get("key") == "transcript"), None)
    gm, ref_fetch, aligned_with = None, None, "nothing: no genome file and no gene models"
    if models is not None:
        from .consequence import GeneModels
        from .reference import near_exons
        gm = GeneModels.load(models["path"])
        ref_fetch, aligned_with = near_exons(gm), "the reference kept around exons (60 bases either side); indels elsewhere are left as written"
    if genome:
        from .reference import Genome
        ref_fetch, aligned_with = Genome(genome).base, f"genome file {Path(genome).name}"
    moved: list[str] = []
    variants, not_carried = _input_table(vcf_path, roles, ref_fetch, moved)
    select = ["v.chrom", "v.pos", "v.ref", "v.alt", "v.input_id"]
    select += [f'v."{c}"' for c in variants.column_names if c.split("_")[0] in (roles or {})]
    # Transcript consequences come first: gene-level sources join on the gene they assign.
    if models is not None:
        variants = add_consequences(variants, gm)
        select += [f'v."{c}"' for c in variants.column_names if c.startswith("csq_")]
    con.register("variants", variants)
    joins = []
    for n, b in enumerate(used):
        kind = b.get("key", "variant")
        # knowledge bundles (CIViC, known protein changes, recurrence) are not
        # joined here: the engines read them directly
        if kind not in ("variant", "gene") or (kind == "gene" and models is None):
            continue
        alias = f"s{n}"
        src = b["source"]
        path = b["path"].replace("'", "''")
        names = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{path}')").fetchall()]
        keys = ("gene",) if kind == "gene" else KEY
        for col in names:
            if col not in keys:
                select.append(f'{alias}."{col}" AS "{src}_{col}"')
        if kind == "gene":
            on = f"v.csq_gene = {alias}.gene"
        else:
            on = " AND ".join(f"v.{k} = {alias}.{k}" for k in KEY)
        joins.append(f"LEFT JOIN read_parquet('{path}') {alias} ON {on}")
    sql = f"SELECT {', '.join(select)} FROM variants v {' '.join(joins)}"
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    target = str(out_path).replace("'", "''")
    # spill files go beside the output, not into the working directory, which a service may not be able to write to
    con.execute("SET temp_directory = '" + str(out_path.parent / ".duckdb_tmp").replace("'", "''") + "'")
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
        "samples": roles or None,
        "variants_not_carried_by_the_samples": not_carried,
        "indels_left_aligned_with": aligned_with,
        "indels_moved_to_their_left_most_position": len(moved),
        "run_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "sources_used": [{k: b.get(k) for k in keep} for b in used],
        "sources_excluded_by_licence": [b["source"] for b in excluded],
    }
    Path(str(out_path) + ".run.json").write_text(json.dumps(run, indent=2) + "\n")
    return run
