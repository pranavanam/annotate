"""gnomAD's combined exome and genome frequencies, for coding sequence.

gnomAD v4.1 publishes a third set of files beside the exomes and the
genomes: the "joint" sites files, in which every variant carries its counts
in the 730,947 exomes, in the 76,215 genomes, and in both together. The
exome files alone have a blind spot that matters in practice: where the
exome capture did not reach, a variant is simply missing, and "absent from
the exomes" then reads as "rare" although the genomes show it to be common.

The joint files hold the whole genome and are about 700 GB, so they are not
streamed. They are read by position instead (they are indexed), and only
the coding exons of the loaded gene models are fetched, with `pad` bases
either side. Needs the optional package pysam.

    varanno ingest gnomad-joint \\
      'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/gnomad.joint.v4.1.sites.chr{chrom}.vcf.bgz' \\
      --version v4.1-joint-coding --part chr17

FILE is a path or address with {chrom} where the chromosome name goes. One
call reads one chromosome (--part), so chromosomes can run side by side.

Which numbers are kept. gnomAD adds exomes and genomes together even when
one of the two failed its quality filters, and says which in FILTER. Here
the counts come from the data that passed: both together when both passed,
the genomes alone when only the exomes failed, the exomes alone when only
the genomes failed (column `data` says which), and nothing when both failed.
"""
from __future__ import annotations

import fcntl
import json
from datetime import datetime, timezone
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import find_bundles
from ..normalize import norm_chrom
from ..registry import load_registry

POPS = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")
KINDS = ("joint", "exomes", "genomes")
# FILTER value -> the data whose counts are used
USE = {"PASS": "joint", ".": "joint", "EXOMES_FILTERED": "genomes", "GENOMES_FILTERED": "exomes"}
_FLOAT = ("AF", "AF_grpmax", "fafmax_faf95_max") + tuple(f"AF_{p}" for p in POPS)       # AF_joint_sas, AF_grpmax_joint, ...
_INT = ("AC", "AN", "nhomalt") + tuple(f"AN_{p}" for p in POPS) + tuple(f"nhomalt_{p}" for p in POPS)


def _key(field: str, kind: str) -> str:
    """gnomAD's INFO name of a field for one kind of data: AF_joint, AF_joint_sas, AF_grpmax_joint, fafmax_faf95_max_joint."""
    for p in POPS:
        if field.endswith("_" + p):
            return f"{field[:-len(p) - 1]}_{kind}_{p}"
    return f"{field}_{kind}"


def _col(field: str) -> str:
    return {"fafmax_faf95_max": "faf95_max"}.get(field, field.lower())


WANTED = {_key(f, k): (k, _col(f), float if f in _FLOAT else int) for k in KINDS for f in _FLOAT + _INT}
WANTED |= {f"grpmax_{k}": (k, "grpmax", str) for k in KINDS}

SCHEMA = pa.schema(
    [("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()), ("filter", pa.string()), ("data", pa.string())]
    + [(_col(f), pa.int32()) for f in _INT] + [(_col(f), pa.float32()) for f in _FLOAT]
    # the frequency the engine compares with its thresholds: the group maximum, or the overall one where gnomAD gives no group maximum
    + [("af_max", pa.float32()), ("grpmax", pa.string())])


def _convert(typ, v: str):
    return v if typ is str else int(float(v)) if typ is int else float(v)


def parse_line(line: str, order: dict | None = None) -> dict | None:
    """One line of the file. order, from field_order(), makes this several
    times faster: a line carries some 660 fields, and the ones wanted are then
    looked for in the order the file writes them, instead of reading them all."""
    f = line.split("\t", 8)
    if len(f) < 8:
        return None
    kind = USE.get(f[6])
    row = {"chrom": norm_chrom(f[0]), "pos": int(f[1]), "ref": f[3].upper(), "alt": f[4].upper(), "filter": f[6], "data": kind}
    if kind is None:
        return row                      # failed in both: kept, so that the site is known to be unreliable, without numbers
    info = f[7]
    if order is not None:
        at = 0
        text = ";" + info
        for needle, col, typ in order[kind]:
            i = text.find(needle, at)
            if i < 0:
                i = text.find(needle)   # not after the last one found: look once from the start, in case the order differs
                if i < 0:
                    continue
            j = text.find(";", i + 1)
            v = text[i + len(needle):j if j >= 0 else len(text)]
            at = i + 1
            if v not in (".", ""):
                row[col] = _convert(typ, v)
    else:
        for item in info.split(";"):
            name, sep, v = item.partition("=")
            got = WANTED.get(name) if sep else None
            if got is None or got[0] != kind or v in (".", ""):
                continue
            row[got[1]] = _convert(got[2], v)
    if not row.get("ac"):
        return None                     # nobody in the data that passed carries it
    row["af_max"] = row.get("af_grpmax") if row.get("af_grpmax") is not None else row.get("af")
    return row


def field_order(header_lines) -> dict:
    """The wanted fields of each kind of data, in the order the file's header declares them."""
    out: dict[str, list] = {k: [] for k in KINDS}
    for h in header_lines:
        if h.startswith("##INFO=<ID="):
            name = h[11:h.index(",")]
            if name in WANTED:
                kind, col, typ = WANTED[name]
                out[kind].append((f";{name}=", col, typ))
    return out


def coding_blocks(genemodels_parquet: str | Path, chrom: str, pad: int = 20, merge_gap: int = 2000) -> list[tuple[int, int]]:
    """Coding exons of the gene models on one chromosome, `pad` bases either
    side, as 1-based inclusive stretches; stretches closer than merge_gap are
    read as one (fewer requests)."""
    import duckdb
    path = str(genemodels_parquet).replace("'", "''")
    ex = duckdb.sql(f"SELECT unnest(cds_starts) AS s, unnest(cds_ends) AS e FROM read_parquet('{path}') WHERE chrom = '{norm_chrom(chrom)}' ORDER BY 1").fetchall()
    out: list[list[int]] = []
    for s, e in ex:
        s, e = max(1, s - pad), e + pad
        if out and s - out[-1][1] <= merge_gap:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def ingest(template: str, bundle_root: str | Path, version: str, part: str, pad: int = 20, merge_gap: int = 2000,
           blocks: list[tuple[int, int]] | None = None, fetch=None, batch: int = 50_000) -> dict:
    """fetch(chrom_name, start0, end) -> lines, for tests; by default the indexed file is opened with pysam."""
    chrom = norm_chrom(part)
    folder = Path(bundle_root) / "gnomad_joint" / version
    (folder / "parts").mkdir(parents=True, exist_ok=True)
    if blocks is None:
        models = next((b for b in find_bundles(bundle_root) if b.get("key") == "transcript"), None)
        if models is None:
            raise ValueError("gnomad-joint reads the coding exons of the gene models: ingest genemodels first")
        blocks = coding_blocks(models["path"], chrom, pad, merge_gap)
    source = template.replace("{chrom}", chrom)
    if fetch is None:
        try:
            import pysam
        except ImportError as e:
            raise RuntimeError("gnomad-joint reads an indexed file by position and needs pysam: pip install pysam") from e
        tbx = pysam.TabixFile(source, encoding="utf-8")
        name = next((c for c in (f"chr{chrom}", chrom) if c in tbx.contigs), None)
        if name is None:
            raise ValueError(f"chromosome {chrom} is not in {source}")
        fetch = lambda c, s, e: tbx.fetch(c, s, e)
        order = field_order(tbx.header)
    else:
        name, order = f"chr{chrom}", None
    out, tmp = folder / "parts" / f"chr{chrom}.parquet", folder / "parts" / f"chr{chrom}.partial"
    rows = kept = lines = 0
    by_data: dict[str, int] = {}
    buf: list[dict] = []
    at, seen = 0, set()                             # variants already taken at the current position
    with pq.ParquetWriter(tmp, SCHEMA, compression="zstd") as w:
        for s, e in blocks:
            for line in fetch(name, s - 1, e):
                lines += 1
                r = parse_line(line, order)
                if r is None or not (s <= r["pos"] <= e):
                    continue                        # a deletion that starts before the stretch belongs to no exon here
                if r["pos"] != at:
                    at, seen = r["pos"], set()
                if (r["ref"], r["alt"]) in seen:
                    continue                        # a repeated line would multiply every row joined to it
                seen.add((r["ref"], r["alt"]))
                buf.append(r)
                rows += 1
                by_data[r["data"] or "failed in both"] = by_data.get(r["data"] or "failed in both", 0) + 1
                if len(buf) >= batch:
                    w.write_table(pa.Table.from_pylist(buf, schema=SCHEMA))
                    buf = []
        w.write_table(pa.Table.from_pylist(buf, schema=SCHEMA))
    tmp.replace(out)
    src = load_registry()["gnomad_joint"]
    mpath = folder / "manifest.json"
    lock = open(folder / ".manifest.lock", "w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    m = json.loads(mpath.read_text()) if mpath.exists() else {
        "source": "gnomad_joint", "version": version, "layer": src.layer, "licence": src.licence, "commercial_use": src.commercial_use,
        "url": src.url, "genome_build": "GRCh38", "input": template, "regions": f"coding exons of the gene models, {pad} bases either side", "parts": {}}
    m["parts"][f"chr{chrom}"] = {"rows": rows, "stretches_read": len(blocks), "bases_read": sum(e - s + 1 for s, e in blocks), "lines_read": lines,
                                 "counts_taken_from": by_data, "ingested_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    m["rows"] = sum(p["rows"] for p in m["parts"].values())
    m["data_glob"] = "parts/*.parquet"
    mpath.write_text(json.dumps(m, indent=2) + "\n")
    lock.close()
    return m
