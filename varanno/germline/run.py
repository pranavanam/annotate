"""Classify every row of an annotated Parquet file."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import rows_of, find_bundles, frequency_chromosomes
from .engine import KnownMissense, classify, conclude, load_rules, patient_population_af


POPULATIONS = {"afr": "African / African American", "amr": "Admixed American", "asj": "Ashkenazi Jewish", "eas": "East Asian",
               "fin": "Finnish", "mid": "Middle Eastern", "nfe": "European (non-Finnish)", "sas": "South Asian",
               # not a gnomAD group: read as South Asian there, plus any Indian data set the profile may use
               "ind": "Indian"}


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
            row["patient_population_af"] = patient_population_af(row, ancestry, rules)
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
                  ancestry: str | None = None, case=None, vcf: str | Path | None = None, profile: str = "commercial") -> dict:
    """ancestry is one of POPULATIONS (gnomAD's groups, or "ind"), from the request form.
    It adds the frequency in the patient's population to the output and to
    the frequency evidence; see frequency.patient_population in the rules.

    case (varanno.case.Case) adds evidence from the patient's phenotype and
    family; vcf is then the VCF the table came from, read again for the
    relatives' genotypes. The class without that evidence is kept beside the
    final one."""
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
    covered = frequency_chromosomes(bundle_root, mito=True) if have_freq else None
    cls, pts, codes, why, own = [], [], [], [], []
    setup = (rules_path, known_path, ancestry, have_freq, covered)
    from ..annotate import _workers
    workers = _workers(t.num_rows)
    groups = pq.ParquetFile(annotated).metadata.num_row_groups
    patient = None
    if case is not None:
        # Patient evidence looks across all of a gene's variants, so the rows are
        # held together and classified in this process.
        from ..phenotype import PhenotypeModel
        from .patient import patient_evidence, read_family
        rows, results = list(rows_of(t)), []
        for row in rows:
            if ancestry:
                row["patient_population_af"] = patient_population_af(row, ancestry, rules)
                own.append(row["patient_population_af"])
            results.append(classify(row, rules, have_frequency_data=have_freq and (covered is None or row.get("chrom") in covered), known=known))
        model = PhenotypeModel.load(bundle_root, profile) if bundle_root and case.hpo else None
        family = None
        if vcf is not None and case.proband and case.samples:
            family = read_family(vcf, case, case.proband, {(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows}, rules)
        patient = patient_evidence(rows, results, case, family, rules, model, proband=case.proband or "")
        base_cls = [r.classification for r in results]
        for r, e in zip(results, patient.evidence):
            r = conclude(r.evidence + e, rules) if e else r
            cls.append(r.classification)
            pts.append(r.points)
            codes.append(",".join(f"{e.code}({e.points:+d})" for e in r.evidence))
            why.append(json.dumps([{"code": e.code, "points": e.points, "source": e.source, "detail": e.detail} for e in r.evidence]))
    elif workers > 1 and groups > 1:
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
    if patient is not None:
        extra = {"germline_class_without_patient": pa.array(base_cls),
                 "patient_notes": pa.array([json.dumps(n) if n else None for n in patient.notes], pa.string()),
                 "phenotype_match": pa.array([json.dumps(p) if p else None for p in patient.phenotype], pa.string())}
        for name, col in extra.items():
            if name in t.column_names:
                t = t.drop_columns([name])
            t = t.append_column(name, col)
    if ancestry:
        for name in ("patient_population", "patient_population_af"):
            if name in t.column_names:
                t = t.drop_columns([name])
        t = (t.append_column("patient_population", pa.array([ancestry] * t.num_rows))
              .append_column("patient_population_af", pa.array(own, pa.float32())))
    pq.write_table(t, out, compression="zstd")
    return {"variants": t.num_rows, "patient_population": POPULATIONS.get(ancestry), "rules_version": str(rules.get("version")), "frequency_data": have_freq,
            "frequency_chromosomes": sorted(covered) if covered is not None else None, "known_missense_loaded": known is not None,
            "classes": dict(Counter(cls)),
            **({"patient": patient.summary | {"class_changed_by_patient_evidence": sum(a != b for a, b in zip(base_cls, cls))}}
               if patient is not None else {})}
