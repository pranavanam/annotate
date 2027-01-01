"""One command from a VCF to a classified table.

Germline run: one sample, every carried variant gets its germline class.
Tumour run: tumour with or without a matched normal. Every variant gets both
its germline class and its oncogenicity and tier, and `report_as` says which
one applies: germline for variants the normal carries, somatic otherwise.
"""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from .annotate import annotate
from .germline.run import classify_file
from .somatic.run import classify_file as somatic_file
from .somatic.run import load_knowledge
from .vcf import sample_names

# Reported class. The computed class never uses an existing classification of
# the same variant, which keeps the benchmarks honest. A report should still
# show what expert curation already concluded, so where such a record exists
# it is the reported class and the computed one stands beside it.
KNOWN_MIN_STARS = 2          # ClinVar: several submitters in agreement, expert panel or practice guideline
_GERMLINE = {"Pathogenic": "pathogenic", "Likely_pathogenic": "likely_pathogenic", "Pathogenic/Likely_pathogenic": "likely_pathogenic",
             "Benign": "benign", "Likely_benign": "likely_benign", "Benign/Likely_benign": "likely_benign",
             "Uncertain_significance": "uncertain"}
_SOMATIC = {"Oncogenic": "oncogenic", "Likely_oncogenic": "likely_oncogenic", "Oncogenic/Likely_oncogenic": "likely_oncogenic",
            "Benign": "benign", "Likely_benign": "likely_benign", "Uncertain_significance": "uncertain"}


def known_germline(row: dict) -> tuple[str | None, str | None]:
    sig, stars = row.get("clinvar_clnsig"), row.get("clinvar_stars")
    cls = _GERMLINE.get((sig or "").split("|")[0].split(",")[0])
    if cls and stars is not None and stars >= KNOWN_MIN_STARS:
        return cls, f"ClinVar VCV{row.get('clinvar_variation_id')} ({stars} stars)"
    return None, None


def known_somatic(row: dict, kb) -> tuple[str | None, str | None]:
    gene, aa = row.get("csq_gene"), row.get("csq_aa_change")
    for k in kb.known.get(gene, []) if gene and aa else []:
        if k["source"] == "civic" and k["record"].startswith("AID") and k["aa_change"] == aa:
            return k["strength"], f"CIViC assertion {k['record']}"
    cls = _SOMATIC.get(row.get("clinvar_oncogenicity") or "")
    if cls:
        return cls, f"ClinVar VCV{row.get('clinvar_variation_id')} (somatic classification)"
    return None, None


def run(vcf, out, bundle_root, sample: str | None = None, tumour: str | None = None, normal: str | None = None,
        ancestry: str | None = None, tumour_type: str | None = None, profile: str = "commercial", case=None) -> dict:
    """case (varanno.case.Case): the patient's phenotype and family, for a
    germline run. Its proband is the sample classified."""
    names = sample_names(vcf)
    if case is not None:
        if tumour:
            raise ValueError("a case (phenotype and family) applies to a germline run, not to a tumour run")
        if sample and case.proband and sample != case.proband:
            raise ValueError(f"sample {sample!r} and the case's proband {case.proband!r} differ")
        sample = sample or case.proband
    if normal and not tumour:
        raise ValueError("a normal sample needs a tumour sample")
    if tumour:
        roles = {"tumour": tumour} | ({"normal": normal} if normal else {})
    else:
        if sample is None and len(names) > 1:
            raise ValueError(f"the VCF has several samples {names}: name one with sample=, or tumour= and normal=")
        roles = {"sample": sample or names[0]} if names else {}
        if case is not None:
            if not roles:
                raise ValueError("a case needs a VCF with sample columns")
            case.proband = roles["sample"]
    out = Path(out)
    summary = {"mode": "tumour" if tumour else "germline", "samples": roles}
    summary["annotation"] = annotate(vcf, bundle_root, out, profile, roles)
    summary["germline"] = classify_file(out, out, bundle_root=bundle_root, ancestry=ancestry, case=case, vcf=vcf, profile=profile)
    kb = None
    if tumour:
        summary["somatic"] = somatic_file(out, out, bundle_root, tumour_type, profile=profile)
        kb = load_knowledge(bundle_root, profile)
    t = pq.read_table(out)
    rows = t.to_pylist()
    as_, cls, basis, known = [], [], [], 0
    for r in rows:
        somatic = tumour is not None and r.get("origin") != "germline"
        as_.append("somatic" if somatic else "germline")
        k, why = known_somatic(r, kb) if somatic else known_germline(r)
        known += k is not None
        cls.append(k or (r.get("oncogenicity_class") if somatic else r.get("germline_class")))
        basis.append(why or "computed by varanno")
    if tumour:
        t = t.append_column("report_as", pa.array(as_))
    t = t.append_column("reported_class", pa.array(cls)).append_column("reported_basis", pa.array(basis))
    pq.write_table(t, out, compression="zstd")
    summary["reported_from_existing_expert_classification"] = known
    # keep the run's settings beside the table, for the report and for audit
    meta = Path(str(out) + ".run.json")
    rec = json.loads(meta.read_text())
    rec["run"] = {"mode": summary["mode"], "samples": roles, "ancestry": ancestry, "tumour_type": tumour_type,
                  "case": case.to_dict() if case is not None else None, "patient": summary["germline"].get("patient"),
                  "germline_rules": summary["germline"]["rules_version"],
                  "somatic_rules": summary["somatic"]["rules_version"] if tumour else None}
    meta.write_text(json.dumps(rec, indent=2) + "\n")
    return summary
