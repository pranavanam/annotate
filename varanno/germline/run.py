"""Classify every row of an annotated Parquet file."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import rows_of, find_bundles, frequency_chromosomes
from .engine import KnownMissense, classify, load_rules


POPULATIONS = {"afr": "African / African American", "amr": "Admixed American", "asj": "Ashkenazi Jewish", "eas": "East Asian",
               "fin": "Finnish", "mid": "Middle Eastern", "nfe": "European (non-Finnish)", "sas": "South Asian"}


def classify_file(annotated: str | Path, out: str | Path, rules_path: str | Path | None = None, bundle_root=None,
                  ancestry: str | None = None) -> dict:
    """ancestry is one of POPULATIONS (gnomAD's groups), from the request form.
    It adds the frequency in the patient's population to the output and to
    the frequency evidence; see frequency.patient_population in the rules."""
    if ancestry is not None and ancestry not in POPULATIONS:
        raise ValueError(f"ancestry must be one of {sorted(POPULATIONS)}, got {ancestry!r}")
    rules = load_rules(rules_path)
    known = None
    if bundle_root:
        p = {b["source"]: b["path"] for b in find_bundles(bundle_root)}
        known = KnownMissense.load(p["pathogenic_aa"]) if "pathogenic_aa" in p else None
    t = pq.read_table(annotated)
    have_freq = any(c.startswith("gnomad_") for c in t.column_names)
    # frequency evidence only on chromosomes whose frequency data is loaded
    covered = frequency_chromosomes(bundle_root) if have_freq else None
    cls, pts, codes, why, own = [], [], [], [], []
    for row in rows_of(t):
        if ancestry:
            row["patient_population_af"] = row.get(f"gnomad_af_{ancestry}")
            own.append(row["patient_population_af"])
        r = classify(row, rules, have_frequency_data=have_freq and (covered is None or row.get("chrom") in covered), known=known)
        cls.append(r.classification)
        pts.append(r.points)
        codes.append(",".join(f"{e.code}({e.points:+d})" for e in r.evidence))
        why.append(json.dumps([{"code": e.code, "points": e.points, "source": e.source, "detail": e.detail} for e in r.evidence]))
    t = (t.append_column("germline_class", pa.array(cls)).append_column("germline_points", pa.array(pts, pa.int16()))
          .append_column("germline_codes", pa.array(codes)).append_column("germline_evidence", pa.array(why)))
    if ancestry:
        for name in ("patient_population", "patient_population_af"):
            if name in t.column_names:
                t = t.drop_columns([name])
        t = (t.append_column("patient_population", pa.array([ancestry] * t.num_rows))
              .append_column("patient_population_af", pa.array(own, pa.float32())))
    pq.write_table(t, out, compression="zstd")
    return {"variants": t.num_rows, "patient_population": POPULATIONS.get(ancestry), "rules_version": str(rules.get("version")), "frequency_data": have_freq,
            "frequency_chromosomes": sorted(covered) if covered is not None else None, "known_missense_loaded": known is not None,
            "classes": dict(Counter(cls))}
