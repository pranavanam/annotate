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


_S: dict = {}


def _setup(rules_path, known_path, ancestry, have_freq, covered, rules=None, known=None) -> None:
    """What every row needs; a worker process loads its own copy of the rules and the known changes."""
    _S.update(rules=rules or load_rules(rules_path), known=known if known is not None or not known_path else KnownMissense.load(known_path),
              ancestry=ancestry, have_freq=have_freq, covered=covered)


def _classify_rows(rows) -> tuple[list, list, list, list, list]:
    rules, known, ancestry, have_freq, covered = _S["rules"], _S["known"], _S["ancestry"], _S["have_freq"], _S["covered"]
    cls, pts, codes, why, own = [], [], [], [], []
    for row in rows:
        if ancestry:
            row["patient_population_af"] = row.get(f"gnomad_af_{ancestry}")
            own.append(row["patient_population_af"])
        r = classify(row, rules, have_frequency_data=have_freq and (covered is None or row.get("chrom") in covered), known=known)
        cls.append(r.classification)
        pts.append(r.points)
        codes.append(",".join(f"{e.code}({e.points:+d})" for e in r.evidence))
        why.append(json.dumps([{"code": e.code, "points": e.points, "source": e.source, "detail": e.detail} for e in r.evidence]))
    return cls, pts, codes, why, own


def _classify_group(task) -> tuple[list, list, list, list, list]:
    path, group = task
    return _classify_rows(rows_of(pq.ParquetFile(path).read_row_group(group)))


def classify_file(annotated: str | Path, out: str | Path, rules_path: str | Path | None = None, bundle_root=None,
                  ancestry: str | None = None) -> dict:
    """ancestry is one of POPULATIONS (gnomAD's groups), from the request form.
    It adds the frequency in the patient's population to the output and to
    the frequency evidence; see frequency.patient_population in the rules."""
    if ancestry is not None and ancestry not in POPULATIONS:
        raise ValueError(f"ancestry must be one of {sorted(POPULATIONS)}, got {ancestry!r}")
    rules = load_rules(rules_path)
    known = known_path = None
    if bundle_root:
        p = {b["source"]: b["path"] for b in find_bundles(bundle_root)}
        known_path = p.get("pathogenic_aa")
        known = KnownMissense.load(known_path) if known_path else None
    t = pq.read_table(annotated)
    have_freq = any(c.startswith("gnomad_") for c in t.column_names)
    # frequency evidence only on chromosomes whose frequency data is loaded
    covered = frequency_chromosomes(bundle_root) if have_freq else None
    cls, pts, codes, why, own = [], [], [], [], []
    setup = (rules_path, known_path, ancestry, have_freq, covered)
    from ..annotate import _workers
    workers = _workers(t.num_rows)
    groups = pq.ParquetFile(annotated).metadata.num_row_groups
    if workers > 1 and groups > 1:
        # large inputs: each worker process reads one block of the file and classifies it
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(min(workers, groups), initializer=_setup, initargs=setup) as pool:
            parts = pool.imap(_classify_group, ((str(annotated), g) for g in range(groups)))
            for part in parts:
                for have, got in zip((cls, pts, codes, why, own), part):
                    have.extend(got)
    else:
        _setup(*setup, rules=rules, known=known)
        for have, got in zip((cls, pts, codes, why, own), _classify_rows(rows_of(t))):
            have.extend(got)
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
