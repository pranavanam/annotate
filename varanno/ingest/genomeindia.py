"""Ingest the GenomeIndia allele-frequency summary into a Parquet bundle.

The Indian Biological Data Centre publishes one archive,
9768GI_SummaryStats.tar.gz (https://ibdc.dbt.gov.in/genomeindia/), holding one
tab-separated file per chromosome with no header line:

    chr18   10679   .   A   C   0.073172

that is chromosome, position (GRCh38), an unused identifier, reference
allele, alternate allele and the frequency of the alternate allele among the
9,768 unrelated people sequenced. The file gives one pooled frequency for all
of India: no allele counts, no number of alleles examined and no breakdown
by the project's 83 population groups. Chromosomes 1 to 22 only. The
archive's README says the variants are those that passed the project's
filters (QUAL >= 30, genotyped in >= 98% of samples, Hardy-Weinberg and
allele-balance checks): a variant missing from the file is not proven absent.

LICENCE. The terms of the project's database (https://ibdc.dbt.gov.in/gidb/terms.php,
read 1 January 2027) forbid "commercial exploitation (including product
development or services) without explicit written permission from the
relevant DBT authorities and data custodians". The source is therefore
registered as not for commercial use: the commercial profile leaves it out,
and only the research profile reads it. See docs/indian-population-frequencies.md.

FILE may be the archive itself, a folder of the extracted files, or one file.
"""
from __future__ import annotations

import fcntl
import gzip
import hashlib
import io
import json
import tarfile
from datetime import datetime, timezone
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..normalize import is_canonical, norm_chrom, normalize
from ..registry import load_registry

GENOMES = 9768
SCHEMA = pa.schema([("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()), ("af", pa.float32())])
_BASES = set("ACGT")


class _Hashing(io.RawIOBase):
    """Pass-through reader that hashes the bytes it hands on."""

    def __init__(self, raw):
        self.raw, self.h, self.n = raw, hashlib.sha256(), 0

    def readable(self):
        return True

    def readinto(self, b):
        got = self.raw.readinto(b)
        if got:
            self.h.update(memoryview(b)[:got])
            self.n += got
        return got


def _members(path: Path):
    """(name, binary file object, hasher or None) for every chromosome file."""
    if path.is_dir():
        for p in sorted(path.rglob("*.tsv*")):
            h = _Hashing(open(p, "rb"))
            raw = io.BufferedReader(h)
            yield p.name, (gzip.open(raw) if p.name.endswith(".gz") else raw), h
    elif path.name.endswith((".tar.gz", ".tgz", ".tar")):
        h = _Hashing(open(path, "rb"))
        with tarfile.open(fileobj=io.BufferedReader(h, 1 << 20), mode="r|*") as tar:
            for m in tar:
                if m.isfile() and ".tsv" in m.name:
                    yield Path(m.name).name, tar.extractfile(m), None
        yield None, None, h          # the archive is hashed as a whole, once it has been read through
    else:
        h = _Hashing(open(path, "rb"))
        raw = io.BufferedReader(h)
        yield path.name, (gzip.open(raw) if path.name.endswith(".gz") else raw), h


def _read(fh) -> tuple[pa.Table, dict]:
    """One chromosome file -> a table with one row per variant, and counts."""
    import pyarrow.compute as pc
    from pyarrow import csv
    t = csv.read_csv(fh, read_options=csv.ReadOptions(column_names=["chrom", "pos", "id", "ref", "alt", "af"], block_size=64 << 20),
                     parse_options=csv.ParseOptions(delimiter="\t", quote_char=False),
                     convert_options=csv.ConvertOptions(column_types={"chrom": pa.string(), "pos": pa.int32(), "id": pa.string(), "ref": pa.string(),
                                                                      "alt": pa.string(), "af": pa.float64()}, include_columns=["chrom", "pos", "ref", "alt", "af"]))
    n = {"lines": t.num_rows}
    ref, alt = pc.utf8_upper(t["ref"]), pc.utf8_upper(t["alt"])
    t = t.set_column(2, "ref", ref).set_column(3, "alt", alt)
    # kept: a frequency above zero, and alleles written in bases (not *, <DEL> and the like)
    ok = pc.and_(pc.and_(pc.greater(t["af"], 0.0), pc.less_equal(t["af"], 1.0)),
                 pc.and_(pc.match_substring_regex(ref, "^[ACGT]+$"), pc.match_substring_regex(alt, "^[ACGT]+$")))
    t = t.filter(ok)
    chroms = {c: norm_chrom(c) for c in pc.unique(t["chrom"]).to_pylist()}
    t = t.filter(pc.is_in(t["chrom"], pa.array([c for c in chroms if is_canonical(c)])))
    n["skipped"] = n["lines"] - t.num_rows
    single = pc.and_(pc.equal(pc.utf8_length(t["ref"]), 1), pc.equal(pc.utf8_length(t["alt"]), 1))
    snv, rest = t.filter(single), t.filter(pc.invert(single))
    cols: dict[str, list] = {"chrom": [], "pos": [], "ref": [], "alt": []}
    for c, p, r, a in zip(*(rest[k].to_pylist() for k in ("chrom", "pos", "ref", "alt"))):
        # shared bases trimmed, as every other bundle stores its variants
        c, p, r, a = normalize(c, p, r, a)
        cols["chrom"].append(c); cols["pos"].append(p); cols["ref"].append(r); cols["alt"].append(a)
    snv = snv.set_column(0, "chrom", pa.array([chroms[c] for c in snv["chrom"].to_pylist()], pa.string())) if len(chroms) > 1 \
        else snv.set_column(0, "chrom", pa.array([next(iter(chroms.values()), "")] * snv.num_rows, pa.string()))
    rest = pa.table({**cols, "af": rest["af"]}, schema=snv.schema)
    both = pa.concat_tables([snv, rest])
    # the same change written twice (two ways of writing one indel): the carriers add up
    g = both.group_by(["chrom", "pos", "ref", "alt"]).aggregate([("af", "sum")])
    n["merged"] = both.num_rows - g.num_rows
    af = pc.min_element_wise(g["af_sum"], 1.0).cast(pa.float32())
    g = pa.table({"chrom": g["chrom"], "pos": g["pos"], "ref": g["ref"], "alt": g["alt"], "af": af}, schema=SCHEMA)
    return g.sort_by([("chrom", "ascending"), ("pos", "ascending"), ("ref", "ascending"), ("alt", "ascending")]), n


def ingest(path: str | Path, bundle_root: str | Path, version: str = "9768-2026-01") -> dict:
    path = Path(path)
    folder = Path(bundle_root) / "genomeindia" / version
    (folder / "parts").mkdir(parents=True, exist_ok=True)
    src = load_registry()["genomeindia"]
    parts: dict[str, dict] = {}
    hashes: dict[str, str] = {}
    size = 0
    for name, fh, hasher in _members(path):
        if fh is not None:
            table, n = _read(fh)
            import pyarrow.compute as pc
            for chrom in pc.unique(table["chrom"]).to_pylist():
                t = table.filter(pc.equal(table["chrom"], chrom))
                out = folder / "parts" / f"chr{chrom}.parquet"
                tmp = folder / "parts" / f"chr{chrom}.partial"
                if f"chr{chrom}" in parts:
                    raise RuntimeError(f"chromosome {chrom} appears in two input files ({name} and {parts[f'chr{chrom}']['input_file']})")
                pq.write_table(t, tmp, compression="zstd")
                tmp.replace(out)
                parts[f"chr{chrom}"] = {"rows": t.num_rows, "input_file": name, "lines": n["lines"], "lines_skipped": n["skipped"],
                                        "written_twice_and_added": n["merged"]}
        if hasher is not None:
            if fh is None:
                while hasher.read(1 << 20):        # whatever the archive reader left unread (padding)
                    pass
            hashes[name or path.name] = hasher.h.hexdigest()
            size += hasher.n
    if not parts:
        raise ValueError(f"no chromosome files with frequencies found in {path}")
    m = {"source": "genomeindia", "version": version, "layer": src.layer, "licence": src.licence, "commercial_use": src.commercial_use,
         "url": src.url, "genome_build": "GRCh38", "genomes": GENOMES,
         "input_file": path.name, "input_sha256": hashes.get(path.name) or hashlib.sha256("".join(sorted(hashes.values())).encode()).hexdigest(),
         "input_bytes": size, "parts": parts, "rows": sum(p["rows"] for p in parts.values()), "data_glob": "parts/*.parquet",
         "ingested_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    lock = open(folder / ".manifest.lock", "w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    (folder / "manifest.json").write_text(json.dumps(m, indent=2) + "\n")
    lock.close()
    return m
