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
import pyarrow.compute as pc
import pyarrow.parquet as pq

from .annotate import annotate
from .bundle import rows_of
from .germline.run import classify_file
from .ingest.clinvar import stars_for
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
    term = (sig or "").split("|")[0].split(",")[0]
    cls = _GERMLINE.get(term)
    if cls and stars is not None and stars >= KNOWN_MIN_STARS:
        basis = f"ClinVar VCV{row.get('clinvar_variation_id')} ({stars} stars)"
        if sig != term:
            # ClinVar said more than the class: "Pathogenic, low penetrance",
            # "Pathogenic|risk factor". The reviewer must see the whole term.
            basis += f": {sig.replace('_', ' ').replace('|', '; ')}"
        return cls, basis
    return None, None


KNOWN_SOMATIC_MIN_STARS = 1  # ClinVar somatic record: the submitter must at least have stated its criteria


def known_somatic(row: dict, kb) -> tuple[str | None, str | None]:
    gene, aa = row.get("csq_gene"), row.get("csq_aa_change")
    for k in kb.known.get(gene, []) if gene and aa else []:
        if k["source"] == "civic" and k["record"].startswith("AID") and k["aa_change"] == aa:
            return k["strength"], f"CIViC assertion {k['record']}"
    cls = _SOMATIC.get(row.get("clinvar_oncogenicity") or "")
    status = row.get("clinvar_onc_review_status")
    if cls and stars_for(status) >= KNOWN_SOMATIC_MIN_STARS:
        return cls, f"ClinVar VCV{row.get('clinvar_variation_id')} (somatic classification, {(status or '').replace('_', ' ')})"
    return None, None


def run(vcf, out, bundle_root, sample: str | None = None, tumour: str | None = None, normal: str | None = None,
        ancestry: str | None = None, tumour_type: str | None = None, profile: str = "commercial", regions: str | None = None,
        genome: str | None = None, cnv: str | None = None, fusions: str | None = None,
        purity: float | None = None, ploidy: float = 2.0, case=None, germline_cnv: str | None = None,
        sv: str | None = None, hrd_segments: str | None = None, msi_result: str | None = None,
        include_filtered: bool = False, check_build: bool = True) -> dict:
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
    summary["annotation"] = annotate(vcf, bundle_root, out, profile, roles, genome, include_filtered, check_build)
    summary["germline"] = classify_file(out, out, bundle_root=bundle_root, ancestry=ancestry, case=case, vcf=vcf, profile=profile)
    kb = None
    if tumour:
        summary["somatic"] = somatic_file(out, out, bundle_root, tumour_type, profile=profile)
        kb = load_knowledge(bundle_root, profile)
    t = pq.read_table(out)
    rows = lambda: rows_of(t)          # a fresh pass each time: the rows are never all held at once
    # sex from the X chromosome of the germline sample (the matched normal in a tumour run: a tumour loses and copies chromosomes)
    who = "normal" if normal else None if tumour else "sample" if roles else None
    if who and f"{who}_gt" in t.column_names:
        from . import sexcheck
        from .germline.engine import load_rules as _germline_rules
        x = t.select(["chrom", "pos", "ref", "alt", f"{who}_gt"]).filter(pc.equal(t["chrom"], "X"))
        summary["sex_check"] = sexcheck.check(x.to_pylist(), who, _germline_rules(), getattr(case, "sex", None) if case is not None else None)
    as_, cls, basis, known = [], [], [], 0
    for r in rows():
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
    if germline_cnv:
        from .germline import cnv as gcnv
        who = normal if tumour else roles.get("sample")
        try:
            summary["germline_cnv"] = gcnv.classify_file(germline_cnv, bundle_root, sample=who)
        except gcnv.SampleNotFound:
            # the copy number caller often names the sample differently: take the file's first sample and say so
            summary["germline_cnv"] = gcnv.classify_file(germline_cnv, bundle_root)
            summary["germline_cnv"]["sample_note"] = f"sample {who!r} is not named in the copy number file; its first sample was read"
    if tumour and (cnv or fusions or sv):
        from .bundle import find_bundles
        from .somatic import structural
        from .somatic.engine import ROLE_SOURCES, load_rules
        ok = [b for b in find_bundles(bundle_root) if profile == "research" or b.get("commercial_use") == "yes"]
        path = {b["source"]: b["path"] for b in ok}
        roles: dict = {}
        for src in ROLE_SOURCES:                     # a gene's role from any allowed source
            for r in (pq.read_table(path[src], columns=["gene", "tsg", "oncogene"]).to_pylist() if src in path else []):
                d = roles.setdefault(r["gene"], {"tsg": False, "oncogene": False})
                d["tsg"] |= bool(r["tsg"]); d["oncogene"] |= bool(r["oncogene"])
        models = next((b["path"] for b in ok if "/genemodels/" in str(b["path"])), None)
        if (cnv or sv) and not models:
            raise ValueError("copy number and structural variants need the gene models bundle, to place them on genes")
        summary["structural"] = structural.annotate_events(kb, path.get("civic"), load_rules(), tumour_type, models, cnv, fusions, roles, purity, ploidy,
                                                           sv_path=sv, tumour=tumour, normal=normal)
    if tumour:
        from .bundle import find_bundles
        from .somatic import burden as tmb
        from .somatic.engine import load_rules
        gm = next((b["path"] for b in find_bundles(bundle_root) if "/genemodels/" in str(b["path"])), None)
        if gm:
            territory = tmb.coding_territory(gm)
            if regions:
                territory = tmb.intersect(territory, tmb.read_bed(regions))
            summary["tmb"] = tmb.burden(rows(), load_rules(), territory, has_normal=normal is not None, whole_coding=regions is None)
            from .somatic import hrd, msi
            rules = load_rules()
            base = None
            if genome:
                from .reference import Genome
                base = Genome(genome).base
            else:
                from .consequence import GeneModels
                from .reference import near_exons
                models_ = GeneModels.load(gm)
                if any(t.windows for ts in models_.by_chrom.values() for t in ts):
                    base = near_exons(models_)
            summary["msi"] = {"estimate": msi.estimate(rows(), rules, territory, base, has_normal=normal is not None)}
            if msi_result:
                summary["msi"]["caller"] = msi.read_caller_result(msi_result, rules)
            found = hrd.repair_gene_findings(rows(), rules, tumour=True)
            summary["hrd"] = hrd.annotate(hrd_segments, rules, found, profile) if hrd_segments else {"repair_gene_findings": found}
    # keep the run's settings beside the table, for the report and for audit
    meta = Path(str(out) + ".run.json")
    rec = json.loads(meta.read_text())
    rec["run"] = {"mode": summary["mode"], "samples": roles, "ancestry": ancestry, "tumour_type": tumour_type,
                  "case": case.to_dict() if case is not None else None, "patient": summary["germline"].get("patient"),
                  # chromosomes the population frequencies cover: elsewhere "not found" would be wrong
                  "frequency_chromosomes": summary["germline"].get("frequency_chromosomes"),
                  "sex_check": summary.get("sex_check"),
                  "germline_rules": summary["germline"]["rules_version"],
                  "somatic_rules": summary["somatic"]["rules_version"] if tumour else None,
                  "tumour_type_read_as": summary["somatic"].get("tumour_type_read_as") if tumour else None,
                  "regions": str(regions) if regions else None, "tmb": summary.get("tmb"), "structural": summary.get("structural"),
                  "msi": summary.get("msi"), "hrd": summary.get("hrd"),
                  "germline_cnv": summary.get("germline_cnv"),
                  # what a later re-analysis needs to repeat this run exactly
                  "settings": {"profile": profile, "genome": str(genome) if genome else None, "cnv": str(cnv) if cnv else None,
                               "fusions": str(fusions) if fusions else None, "sv": str(sv) if sv else None, "hrd_segments": str(hrd_segments) if hrd_segments else None,
                               "msi_result": str(msi_result) if msi_result else None, "purity": purity, "ploidy": ploidy,
                               "germline_cnv": str(germline_cnv) if germline_cnv else None,
                               "include_filtered": include_filtered}}
    meta.write_text(json.dumps(rec, indent=2) + "\n")
    return summary
