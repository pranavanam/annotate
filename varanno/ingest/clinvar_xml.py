"""Ingest a ClinVar VCV XML release into the same bundle layout as the VCF.

NCBI keeps monthly XML releases reachable long after the weekly VCFs move to
the archive, so this is how an older release is loaded for the hold-out
benchmark. The file is tens of gigabytes uncompressed, so it is read as a
stream of lines rather than parsed as a document. Only the fields the
benchmark needs are filled: location, gene, germline classification, review
status and the date the record first appeared.
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..normalize import is_canonical, normalize
from ..registry import load_registry
from .clinvar import SCHEMA as VCF_SCHEMA, stars_for

SCHEMA = VCF_SCHEMA.append(pa.field("date_created", pa.string()))
_ATTR = re.compile(rb'(\w+)="([^"]*)"')


def _lines(path):
    if str(path).endswith(".gz"):
        p = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE, bufsize=1 << 22)
        yield from p.stdout
        p.wait()
    else:
        with open(path, "rb") as fh:
            yield from fh


def records(path):
    cur = None
    in_cls = in_germ = False
    for line in _lines(path):
        s = line.lstrip()
        if s.startswith(b"<VariationArchive "):
            a = dict(_ATTR.findall(s))
            cur = {"variation_id": a.get(b"VariationID", b"").decode(), "date_created": a.get(b"DateCreated", b"").decode(),
                   "loc": None, "gene": None, "clnsig": None, "review_status": None}
            in_cls = in_germ = False
        elif cur is None:
            continue
        elif s.startswith(b"</VariationArchive>"):
            yield cur
            cur = None
        elif cur["loc"] is None and s.startswith(b"<SequenceLocation ") and b'Assembly="GRCh38"' in s and b"positionVCF" in s:
            a = dict(_ATTR.findall(s))
            cur["loc"] = (a[b"Chr"].decode(), int(a[b"positionVCF"]), a[b"referenceAlleleVCF"].decode(), a[b"alternateAlleleVCF"].decode())
        elif cur["gene"] is None and s.startswith(b"<Gene "):
            m = re.search(rb'Symbol="([^"]*)"', s)
            cur["gene"] = m.group(1).decode() if m else None
        elif line.startswith(b"    <Classifications>"):   # the aggregate, not the per-condition ones
            in_cls = True
        elif line.startswith(b"    </Classifications>"):
            in_cls = in_germ = False
        elif in_cls and s.startswith(b"<GermlineClassification"):
            in_germ = True
        elif in_cls and s.startswith(b"</GermlineClassification>"):
            in_germ = False
        elif in_germ and cur["review_status"] is None and s.startswith(b"<ReviewStatus>"):
            cur["review_status"] = s[14:s.index(b"</")].decode().replace(" ", "_")
        elif in_germ and cur["clnsig"] is None and s.startswith(b"<Description"):
            cur["clnsig"] = s[s.index(b">") + 1:s.index(b"</")].decode().replace(" ", "_")


def ingest(xml_path, bundle_root, version: str | None = None, batch: int = 200_000) -> dict:
    if version is None:
        m = re.search(r"(\d{4}-\d{2})", Path(xml_path).name)
        version = f"xml-{m.group(1)}" if m else "unversioned"
    folder = Path(bundle_root) / "clinvar" / version
    folder.mkdir(parents=True, exist_ok=True)
    rows = skipped = 0
    seen: set[tuple] = set()
    buf: list[dict] = []
    empty = {f.name: None for f in SCHEMA}
    with pq.ParquetWriter(folder / "data.parquet", SCHEMA, compression="zstd") as w:
        for r in records(xml_path):
            if r["loc"] is None or not is_canonical(r["loc"][0]) or r["clnsig"] is None:
                skipped += 1
                continue
            key = normalize(*r["loc"])
            if key in seen:      # the same allele under two records: keep the first
                skipped += 1
                continue
            seen.add(key)
            buf.append({**empty, "chrom": key[0], "pos": key[1], "ref": key[2], "alt": key[3],
                        "variation_id": r["variation_id"], "gene": r["gene"], "clnsig": r["clnsig"],
                        "review_status": r["review_status"], "stars": stars_for(r["review_status"]),
                        "date_created": r["date_created"]})
            rows += 1
            if len(buf) >= batch:
                w.write_table(pa.Table.from_pylist(buf, schema=SCHEMA)); buf = []
        if buf:
            w.write_table(pa.Table.from_pylist(buf, schema=SCHEMA))
    return write_manifest(folder, load_registry()["clinvar"], version, xml_path, rows, {"skipped": skipped, "format": "VCV XML"})
