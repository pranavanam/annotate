"""Ingest AlphaMissense predictions (AlphaMissense_hg38.tsv.gz) into a Parquet bundle.

File layout: leading '#' comment lines, then a '#CHROM' header line, then
tab-separated rows: CHROM POS REF ALT genome uniprot_id transcript_id
protein_variant am_pathogenicity am_class.

One row is kept per variant. Where a variant falls in more than one
transcript, the highest score wins, so the join never multiplies rows.
"""
from __future__ import annotations

from pathlib import Path

import duckdb

from ..bundle import write_manifest
from ..registry import load_registry
from ..vcf import open_text

COLUMNS = ["chrom", "pos", "ref", "alt", "genome", "uniprot_id", "transcript_id",
           "protein_variant", "am_pathogenicity", "am_class"]


def _leading_hash_lines(path) -> int:
    n = 0
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            n += 1
    return n


def _file_licence(path) -> str | None:
    """Return the licence named in the file's own header, if any."""
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if "Licensed under" in line:
                return line.lstrip("# ").strip()
    return None


# Checksums Zenodo publishes for record 10813168, version 3 (read 2027-01-01).
# That record states: "All materials are licensed under the Creative Commons
# Attribution 4.0 International License (CC-BY)".
ZENODO_RECORD = "https://zenodo.org/records/10813168"
ZENODO_MD5 = {"AlphaMissense_hg38.tsv.gz": "9fd167735f16a1b87da6eb3e4c25fcb5"}


def _md5(path) -> str:
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def ingest(tsv_path: str | Path, bundle_root: str | Path, version: str = "2023-09-19", licence_record: str | None = None) -> dict:
    """licence_record="zenodo": take the licence from the Zenodo record rather
    than from the line inside the file. Allowed only when the file is, byte
    for byte, the one that record publishes (checksum match). The published
    file still carries its first release's non-commercial line, so this is a
    decision the laboratory makes, and the manifest records both statements."""
    if licence_record not in (None, "zenodo"):
        raise ValueError("licence_record must be 'zenodo' or left out")
    if licence_record == "zenodo" and _md5(tsv_path) not in ZENODO_MD5.values():
        raise ValueError(f"{Path(tsv_path).name} is not the file published at {ZENODO_RECORD} (checksum differs): its own licence line stands")
    folder = Path(bundle_root) / "alphamissense" / version
    folder.mkdir(parents=True, exist_ok=True)
    out = str(folder / "data.parquet").replace("'", "''")
    src = str(tsv_path).replace("'", "''")
    skip = _leading_hash_lines(tsv_path)
    types = {c: "VARCHAR" for c in COLUMNS} | {"pos": "INTEGER", "am_pathogenicity": "DOUBLE"}
    con = duckdb.connect()
    con.execute(
        f"""
        COPY (
          SELECT
            CASE WHEN c IN ('M', 'MT') THEN 'MT' ELSE c END AS chrom,
            pos, upper(ref) AS ref, upper(alt) AS alt,
            max(am_pathogenicity) AS am_pathogenicity,
            arg_max(am_class, am_pathogenicity) AS am_class,
            arg_max(transcript_id, am_pathogenicity) AS transcript_id,
            arg_max(uniprot_id, am_pathogenicity) AS uniprot_id,
            arg_max(protein_variant, am_pathogenicity) AS protein_variant
          FROM (
            SELECT regexp_replace(chrom, '^chr', '') AS c, *
            FROM read_csv('{src}', delim='\t', header=false, skip={skip}, columns={types!r})
          )
          GROUP BY ALL
          ORDER BY chrom, pos
        ) TO '{out}' (FORMAT PARQUET, COMPRESSION ZSTD)
        """
    )
    rows = con.execute(f"SELECT count(*) FROM read_parquet('{out}')").fetchone()[0]
    # The predictions were relicensed to CC BY 4.0 on Zenodo, but older copies
    # still carry a non-commercial header. Trust the file in hand: a copy that
    # says NC is kept out of the commercial profile.
    extra = {}
    stated = _file_licence(tsv_path)
    if stated:
        extra["licence_in_file"] = stated
        if licence_record == "zenodo":
            extra["licence"] = f"CC BY 4.0 (stated by the Zenodo record, whose published checksum this file matches; the file's own first line still reads: {stated})"
            extra["licence_basis"] = ZENODO_RECORD
        elif "NC" in stated.upper().replace("-", " ").split():
            extra["commercial_use"] = "no"
            extra["licence"] = stated + " (this copy; the Zenodo record is CC BY 4.0)"
    return write_manifest(folder, load_registry()["alphamissense"], version, tsv_path, rows, extra)
