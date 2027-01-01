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


CALL_FIELDS = (("gt", pa.string()), ("dp", pa.int32()), ("alt_reads", pa.int32()), ("vaf", pa.float32()), ("phase", pa.string()))


def _input_table(vcf_path: str | Path, roles: dict[str, str] | None = None, ref_fetch=None, moved: list | None = None,
                 include_filtered: bool = False, failed: dict | None = None, refcheck=None) -> tuple[pa.Table, int]:
    """Variants of the VCF. roles maps a role (sample, tumour, normal) to a
    sample name; each role then gets <role>_gt, _dp, _alt_reads and _vaf
    columns, and a variant none of them carries is left out and counted.

    A record the caller itself marked as failing (FILTER other than PASS or
    ".") is left out and counted in `failed` by filter value, unless
    include_filtered is set; input_filter keeps what the caller wrote."""
    from .vcf import passed, read_vcf_calls
    roles = roles or {}
    cols: dict[str, list] = {"chrom": [], "pos": [], "ref": [], "alt": [], "input_id": [], "input_filter": []}
    cols |= {f"{r}_{f}": [] for r in roles for f, _ in CALL_FIELDS}
    dropped = 0
    it = ((rec, {}) for rec in read_vcf(vcf_path)) if not roles else read_vcf_calls(vcf_path, list(roles.values()))
    for rec, calls in it:
        if not passed(rec.filter):
            if failed is not None:
                failed[rec.filter] = failed.get(rec.filter, 0) + 1
            if not include_filtered:
                continue
        if refcheck is not None:
            refcheck.see(rec.chrom, rec.pos, rec.ref)
        if roles and not any(c["gt"] in ("het", "hom", "hemi") or (c["alt_reads"] or 0) > 0 or (c["gt"] is None and (c["vaf"] or 0) > 0)
                             for c in calls.values()):
            dropped += 1
            continue
        c, p, r, a = normalize(rec.chrom, rec.pos, rec.ref, rec.alt, ref_fetch)
        if moved is not None and ref_fetch is not None and len(rec.ref) != len(rec.alt) and (p, r, a) != normalize(rec.chrom, rec.pos, rec.ref, rec.alt)[1:]:
            moved.append(f"{rec.chrom}:{rec.pos}:{rec.ref}>{rec.alt}")
        cols["chrom"].append(c); cols["pos"].append(p); cols["ref"].append(r); cols["alt"].append(a)
        cols["input_id"].append(f"{rec.chrom}:{rec.pos}:{rec.ref}>{rec.alt}")
        cols["input_filter"].append(rec.filter)
        for role, name in roles.items():
            for f, _ in CALL_FIELDS:
                cols[f"{role}_{f}"].append(calls[name][f])
    schema = [("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()), ("input_id", pa.string()), ("input_filter", pa.string())]
    schema += [(f"{r}_{f}", t) for r in roles for f, t in CALL_FIELDS]
    return pa.table(cols, schema=pa.schema(schema)), dropped


_GM = None


def _workers(rows: int) -> int:
    """How many processes annotate consequences: one for small inputs, otherwise the cores available (at most 8)."""
    import os
    asked = os.environ.get("VARANNO_WORKERS")
    if asked:
        return max(1, int(asked))
    if rows < 200000:
        return 1
    return max(1, min(8, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)))


def _load_models(path: str) -> None:
    global _GM
    from .consequence import GeneModels
    _GM = GeneModels.load(path)


def _consequence_batch(keys) -> dict:
    cols: dict[str, list] = {}
    for c, p, r, a in zip(*keys):
        for f, v in _GM.annotate(c, p, r, a).__dict__.items():
            cols.setdefault(f, []).append(v)
    return cols


def _default_memory(meminfo: str = "/proc/meminfo") -> str | None:
    """Half of the memory free right now, at least 2 GB, when the system says
    how much that is; otherwise no cap is set here."""
    try:
        for line in open(meminfo):
            if line.startswith("MemAvailable:"):
                return f"{max(2048, int(line.split()[1]) // 2048)}MB"
    except (OSError, ValueError, IndexError):
        pass
    return None


def add_consequences(variants: pa.Table, models) -> pa.Table:
    """Append csq_* columns from the MANE Select gene models (a path, or the loaded models)."""
    from .consequence import Consequence, GeneModels
    gm = models if isinstance(models, GeneModels) else GeneModels.load(models)
    global _GM
    fields = list(Consequence().to_dict())
    types = {"cds_pos": pa.int32(), "protein_pos": pa.int32(), "protein_len": pa.int32(), "intron_offset": pa.int32(), "exon_edge": pa.int32(), "repeat_copies": pa.int32(), "other_coding": pa.bool_(), "frac_lost": pa.float32()}
    # a batch at a time: only the finished, compact columns are kept. Large inputs
    # are shared between the processor cores (VARANNO_WORKERS sets how many).
    batches = variants.select(KEY).to_batches(max_chunksize=50000)
    workers = _workers(variants.num_rows) if getattr(gm, "path", None) else 1
    chunks: dict[str, list] = {f: [] for f in fields}
    if workers > 1:
        import multiprocessing as mp
        # fresh processes that each load the gene models: forking a process that
        # already runs threads (the service, the database engine) can deadlock
        with mp.get_context("spawn").Pool(workers, initializer=_load_models, initargs=(gm.path,)) as pool:
            done = pool.imap(_consequence_batch, ([b.column(k).to_pylist() for k in KEY] for b in batches))
            for cols in done:
                for f in fields:
                    chunks[f].append(pa.array(cols.get(f, []), type=types.get(f, pa.string())))
    else:
        _GM = gm
        try:
            for b in batches:
                cols = _consequence_batch([b.column(k).to_pylist() for k in KEY])
                for f in fields:
                    chunks[f].append(pa.array(cols.get(f, []), type=types.get(f, pa.string())))
        finally:
            _GM = None
    for f in fields:
        name = "csq_consequence" if f == "consequence" else f"csq_{f}"
        col = pa.chunked_array(chunks[f], type=types.get(f, pa.string())) if chunks[f] else pa.array([], type=types.get(f, pa.string()))
        variants = variants.append_column(name, col)
    return variants


def annotate(vcf_path: str | Path, bundle_root: str | Path, out_path: str | Path, profile: str = "commercial",
             roles: dict[str, str] | None = None, genome: str | Path | None = None, include_filtered: bool = False,
             check_build: bool = True) -> dict:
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
    codons: dict = {}
    frames: dict = {}
    failed: dict[str, int] = {}
    # a file on another genome build is refused before anything is looked up (see buildcheck.py)
    from .buildcheck import RefCheck, header_verdict
    build = {"checked": False} if not check_build else header_verdict(vcf_path)
    refcheck = RefCheck(ref_fetch) if check_build else None
    variants, not_carried = _input_table(vcf_path, roles, ref_fetch, moved, include_filtered, failed, refcheck)
    # a caller's raw output (Mutect2 before FilterMutectCalls, GATK before its
    # filtering step) carries no verdicts at all: every record then counts as kept
    unjudged = sum(1 for f in variants.column("input_filter").to_pylist() if f in (None, "", "."))
    if refcheck is not None:
        build |= refcheck.verdict()
    select = ["v._n", "v.chrom", "v.pos", "v.ref", "v.alt", "v.input_id", "v.input_filter"]
    # places where a near-identical copy elsewhere in the genome misleads short reads (see ingest/regions.py)
    dups = next((b for b in used if b.get("source") == "giab_segdups"), None)
    if dups is not None:
        from .ingest.regions import Regions
        reg = Regions.load(dups["path"])
        variants = variants.append_column("in_segmental_duplication", pa.array(
            [reg.touches(c, p, r) for c, p, r in zip(variants["chrom"].to_pylist(), variants["pos"].to_pylist(), variants["ref"].to_pylist())], pa.bool_()))
        select.append("v.in_segmental_duplication")
    select += [f'v."{c}"' for c in variants.column_names if c.split("_")[0] in (roles or {})]
    # Transcript consequences come first: gene-level sources join on the gene they assign.
    if models is not None:
        variants = add_consequences(variants, gm)
        # several variants in one codon are one protein change (see codon.py)
        from .codon import read_together
        who = "tumour" if "tumour" in (roles or {}) else "sample" if "sample" in (roles or {}) else None
        variants, codons = read_together(variants, gm, who, ref_fetch, germline=who == "sample")
        from .codon import frames_restored
        variants, frames = frames_restored(variants, gm, who, ref_fetch, germline=who == "sample")
        select += [f'v."{c}"' for c in variants.column_names if c.startswith("csq_")]
    # the joins run on several threads and do not keep the input order by themselves
    variants = variants.append_column("_n", pa.array(range(variants.num_rows), pa.int64()))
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
    import os
    # VARANNO_MEMORY (e.g. 4GB) caps the joins; beyond it they spill to disk beside the output.
    # Left alone the engine takes four fifths of the machine for itself (11.7 GB of 15 for one
    # exome against the full frequency data), and a second run at the same time is killed.
    asked = os.environ.get("VARANNO_MEMORY")
    limit = asked or _default_memory()
    if limit:
        con.execute(f"SET memory_limit = '{limit}'")
    # Two steps: the joins stream to a scratch file in whatever order the engine
    # produces, then that file is put back in the input order. Sorting inside the
    # join query held every joined row in memory at once.
    scratch = str(out_path.parent / (out_path.name + ".unordered.parquet")).replace("'", "''")
    def joined():
        con.execute(f"COPY ({sql}) TO '{scratch}' (FORMAT PARQUET, COMPRESSION ZSTD)")
        con.execute(f"COPY (SELECT * EXCLUDE (_n) FROM read_parquet('{scratch}') ORDER BY _n) TO '{target}' {fmt}")
    try:
        try:
            joined()
        except duckdb.OutOfMemoryException:
            if asked or not limit:
                raise
            # the cautious default was too little for this input (a whole genome): the engine's own limit is used instead
            con.execute("RESET memory_limit")
            joined()
    finally:
        Path(scratch).unlink(missing_ok=True)
    # A source with two rows for one variant would silently multiply the output.
    reader = f"read_parquet('{target}')" if out_path.suffix == ".parquet" else f"read_csv('{target}', delim='\t', header=true)"
    n_out = con.execute(f"SELECT count(*) FROM {reader}").fetchone()[0]
    if n_out != variants.num_rows:
        out_path.unlink(missing_ok=True)
        raise RuntimeError(
            f"annotation produced {n_out} rows for {variants.num_rows} input variants; "
            "a source bundle has duplicate variant keys"
        )

    keep = ("source", "version", "licence", "commercial_use", "input_sha256", "rows")
    run = {
        "varanno_version": __version__,
        "profile": profile,
        "input": Path(vcf_path).name,
        "variants": variants.num_rows,
        "samples": roles or None,
        "variants_not_carried_by_the_samples": not_carried,
        "records_without_a_filter_verdict": unjudged,
        "records_failing_the_callers_own_filters": sum(failed.values()),
        "records_failing_the_callers_own_filters_by_filter": dict(sorted(failed.items(), key=lambda kv: -kv[1])[:20]),
        "records_failing_filters_were": "kept (include_filtered)" if include_filtered else "left out",
        "genome_build_check": build,
        "variants_sharing_a_codon": codons,
        "frameshifts_side_by_side": frames,
        "indels_left_aligned_with": aligned_with,
        "indels_moved_to_their_left_most_position": len(moved),
        "run_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "sources_used": [{k: b.get(k) for k in keep} for b in used],
        "sources_excluded_by_licence": [b["source"] for b in excluded],
    }
    Path(str(out_path) + ".run.json").write_text(json.dumps(run, indent=2) + "\n")
    return run
