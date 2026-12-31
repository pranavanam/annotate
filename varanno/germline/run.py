"""Classify every row of an annotated Parquet file."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import find_bundles
from .engine import KnownMissense, classify, load_rules


def classify_file(annotated: str | Path, out: str | Path, rules_path: str | Path | None = None, bundle_root=None) -> dict:
    rules = load_rules(rules_path)
    known = None
    if bundle_root:
        p = {b["source"]: b["path"] for b in find_bundles(bundle_root)}
        known = KnownMissense.load(p["pathogenic_aa"]) if "pathogenic_aa" in p else None
    t = pq.read_table(annotated)
    have_freq = any(c.startswith("gnomad_") for c in t.column_names)
    cls, pts, codes, why = [], [], [], []
    for row in t.to_pylist():
        r = classify(row, rules, have_frequency_data=have_freq, known=known)
        cls.append(r.classification)
        pts.append(r.points)
        codes.append(",".join(f"{e.code}({e.points:+d})" for e in r.evidence))
        why.append(json.dumps([{"code": e.code, "points": e.points, "source": e.source, "detail": e.detail} for e in r.evidence]))
    t = (t.append_column("germline_class", pa.array(cls)).append_column("germline_points", pa.array(pts, pa.int16()))
          .append_column("germline_codes", pa.array(codes)).append_column("germline_evidence", pa.array(why)))
    pq.write_table(t, out, compression="zstd")
    return {"variants": t.num_rows, "rules_version": str(rules.get("version")), "frequency_data": have_freq, "known_missense_loaded": known is not None,
            "classes": dict(Counter(cls))}
