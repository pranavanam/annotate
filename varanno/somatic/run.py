"""Somatic classification of every row of an annotated Parquet file."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import rows_of, find_bundles, frequency_chromosomes
from ..germline.engine import load_rules as load_germline_rules
from .engine import Knowledge, load_rules, oncogenicity, origin, tier


def load_knowledge(bundle_root, profile: str = "commercial") -> Knowledge:
    """Knowledge the licence profile allows. A recurrence cohort whose terms
    are not cleared for commercial use is left out of the commercial profile.
    Counts from every allowed cohort are added together."""
    ok = [b for b in find_bundles(bundle_root) if profile == "research" or b.get("commercial_use") == "yes"]
    p = {b["source"]: b["path"] for b in ok}
    rec = [b["path"] for b in ok if b.get("content") == "recurrence"]
    return Knowledge.load(p.get("civic"), p.get("oncogenic"), rec, p.get("doid"))


def established(row, kb) -> str | None:
    """An existing expert classification of this variant as oncogenic or
    disease-causing, as the words for the tier basis; None without one. The
    same records `run` shows as the reported class: a CIViC assertion, a
    ClinVar somatic classification with stated criteria, or a ClinVar
    germline classification at two stars or more."""
    from ..pipeline import known_germline, known_somatic
    cls, basis = known_somatic(row, kb)
    if cls in ("oncogenic", "likely_oncogenic"):
        return f"the variant is classified {cls.replace('_', ' ')} by {basis}"
    cls, basis = known_germline(row)
    if cls in ("pathogenic", "likely_pathogenic"):
        return f"the variant is classified {cls.replace('_', ' ')} (germline) by {basis}"
    return None


def classify_file(annotated, out, bundle_root, tumour_type: str | None = None, rules_path=None, profile: str = "commercial") -> dict:
    rules, grules = load_rules(rules_path), load_germline_rules()
    kb = load_knowledge(bundle_root, profile)
    t = pq.read_table(annotated)
    have_freq = any(c.startswith("gnomad_") for c in t.column_names)
    covered = frequency_chromosomes(bundle_root) if have_freq else None   # frequency evidence only where the data is loaded
    onc_c, onc_p, onc_codes, onc_ev, tiers, basis, recs, orig, orig_why = [], [], [], [], [], [], [], [], []
    for row in rows_of(t):
        o = oncogenicity(row, kb, rules, grules, have_frequency_data=have_freq and (covered is None or row.get("chrom") in covered))
        tr = tier(row, kb, rules, o, tumour_type, established=established(row, kb))
        og = origin(row, rules)
        orig.append(og[0]); orig_why.append(og[1])
        onc_c.append(o.classification); onc_p.append(o.points)
        onc_codes.append(",".join(f"{e.code}({e.points:+d})" for e in o.evidence))
        # the reason behind each code, for the report: a code alone tells a reviewer nothing
        onc_ev.append(json.dumps([{"code": e.code, "points": e.points, "source": e.source, "detail": e.detail} for e in o.evidence]))
        tiers.append(tr.tier); basis.append(tr.basis); recs.append(json.dumps(tr.records))
    t = (t.append_column("oncogenicity_class", pa.array(onc_c)).append_column("oncogenicity_points", pa.array(onc_p, pa.int16()))
          .append_column("oncogenicity_codes", pa.array(onc_codes)).append_column("oncogenicity_evidence", pa.array(onc_ev))
          .append_column("amp_tier", pa.array(tiers))
          .append_column("amp_tier_basis", pa.array(basis)).append_column("amp_tier_records", pa.array(recs))
          .append_column("origin", pa.array(orig)).append_column("origin_basis", pa.array(orig_why)))
    pq.write_table(t, out, compression="zstd")
    doid = kb.diseases.resolve(tumour_type) if kb.diseases is not None and tumour_type else None
    placed = {"doid": f"DOID:{doid}", "name": kb.diseases.name[doid]} if doid else \
        ("not recognised in the disease hierarchy: matched to evidence by shared words" if tumour_type else None)
    return {"variants": t.num_rows, "tumour_type": tumour_type, "tumour_type_read_as": placed, "rules_version": str(rules.get("version")),
            "frequency_data": have_freq, "profile": profile, "origin": dict(Counter(orig)), "hotspot_data": bool(kb.recurrence), "oncogenicity": dict(Counter(onc_c)), "tiers": dict(Counter(tiers))}
