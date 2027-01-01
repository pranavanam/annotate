"""Report draft from a classified table written by `varanno run`.

build() returns the report as plain data (also written as JSON, for a LIMS);
to_html() renders it as one self-contained page that prints cleanly. The
report only arranges what the table already holds: it adds no evidence and
makes no call of its own.
"""
from __future__ import annotations

import html
import json
from pathlib import Path

import pyarrow.parquet as pq

from .evidence import render as _evidence
from .germline.run import POPULATIONS
from .sexcheck import on_single_x

DISCLAIMER = ("Draft for research use. The classification rules are not clinically validated. "
              "Every finding must be reviewed by a qualified clinical scientist before any clinical use.")
P_LP = ("pathogenic", "likely_pathogenic")
ONC = ("oncogenic", "likely_oncogenic")
# The reported class follows an existing expert classification where there is
# one. When the evidence computed here points to disease and that record does
# not, the variant would otherwise vanish from the report.
CLASH_TITLE = "Computed class is more severe than the existing classification"
CLASH_NOTE = ("The reported class follows ClinVar or CIViC, which does not call these variants pathogenic or oncogenic, while the evidence "
              "computed here does. Shown so the disagreement is reviewed, not as findings.")
_ZYG = {"het": "heterozygous", "hom": "homozygous", "hemi": "hemizygous"}


def read_panel(path) -> list[str]:
    """Gene symbols, one per line; blank lines and # comments are skipped."""
    genes = []
    for line in Path(path).read_text().splitlines():
        g = line.split("#")[0].strip().split()[0:1]
        if g:
            genes.append(g[0].upper())
    if not genes:
        raise ValueError(f"no gene symbols in {path}")
    return sorted(set(genes))


def _pct(x):
    return None if x is None else f"{100 * x:.3g}%"


def _name(r: dict) -> str:
    gene = r.get("csq_gene") or ("chrM" if r.get("chrom") == "MT" else "no gene")
    c, p = r.get("csq_hgvs_c"), r.get("csq_hgvs_p")
    if c:
        gene = f"{r['csq_refseq']}({gene}):" if r.get("csq_refseq") else f"{gene} "
        return f"{gene}{c} ({p})" if p else f"{gene}{c}"
    aa = r.get("csq_aa_change")
    csq = (r.get("csq_consequence") or "").replace("_", " ")
    what = aa if aa else csq
    return f"{gene} {what}".strip()


def _highest(r: dict) -> dict:
    """Highest frequency in any gnomAD group: the exomes, or exomes and genomes together where that is loaded and higher."""
    ex = r.get("gnomad_af_grpmax") if r.get("gnomad_af_grpmax") is not None else r.get("gnomad_af")
    if r.get("gnomad_filter") not in (None, "", "PASS", "."):
        ex = None                                   # a site the exomes failed: not a number to print
    both = r.get("gnomad_joint_af_max")
    if both is not None and (ex is None or both > ex):
        return {"frequency_highest": _pct(both), "frequency_highest_population": POPULATIONS.get(r.get("gnomad_joint_grpmax") or "")}
    return {"frequency_highest": _pct(ex), "frequency_highest_population": POPULATIONS.get(r.get("gnomad_grpmax") or "") if ex is not None else None}


_QUALITY = None


def _quality() -> dict:
    """Read-support floors from the two rule files, loaded once."""
    global _QUALITY
    if _QUALITY is None:
        from .germline.engine import load_rules as g
        from .somatic.engine import load_rules as s
        _QUALITY = {"germline": (g().get("patient") or {}).get("quality") or {}, "tumour": s().get("call_caution") or {}}
    return _QUALITY


CONFIRM_TITLE = "Pathogenic or likely pathogenic calls to confirm by a second method before reporting"
CONFIRM_NOTE = ("The classification of these variants stands, but the call itself is in doubt: the site fails the population data's own "
                "quality filters{dups}. Calls at such sites are often artefacts that short-read sequencing repeats from person to "
                "person (in seven healthy reference exomes, all 25 that could be checked were false and no true finding sat at one). "
                "ACMG's sequencing standard asks for orthogonal confirmation where no validated alternative exists; treat these as not "
                "found until a second method shows them.")


def _confirm_reasons() -> list[str]:
    """report.needs_confirmation in the germline rules: which doubts about a call move a finding to the confirmation section."""
    from .germline.engine import load_rules
    return list((load_rules().get("report") or {}).get("needs_confirmation") or [])


def needs_confirmation(r: dict, reasons: list[str]) -> bool:
    if "gnomad_failed_site" in reasons and r.get("gnomad_filter") not in (None, "", ".", "PASS"):
        return True
    return "segmental_duplication" in reasons and bool(r.get("in_segmental_duplication"))


def call_caution(r: dict, role: str, somatic: bool) -> str | None:
    """Why the call itself, not its interpretation, needs a second look.
    Nothing is removed for this: a weakly supported call of a serious
    variant is exactly what a reviewer must see, with the reason."""
    dp, alt, vaf, gt = r.get(f"{role}_dp"), r.get(f"{role}_alt_reads"), r.get(f"{role}_vaf"), r.get(f"{role}_gt")
    why = []
    if r.get("input_filter") not in (None, "", ".", "PASS") and "PASS" not in str(r.get("input_filter")).split(";"):
        why.append(f"the variant caller marked this record as failing its filters ({r['input_filter']})")
    if somatic:
        q = _quality()["tumour"]
        if alt is not None and alt < q.get("min_tumour_alt_reads", 0):
            why.append(f"{alt} supporting read{'s' if alt != 1 else ''} in the tumour")
        if vaf is not None and vaf < q.get("min_tumour_vaf", 0):
            why.append(f"allele fraction {_pct(vaf)}, below {_pct(q['min_tumour_vaf'])}")
        if dp is not None and dp < q.get("min_tumour_depth", 0):
            why.append(f"{dp} reads at the position in the tumour")
    elif r.get("chrom") != "MT":
        q = _quality()["germline"]
        if dp is not None and dp < q.get("proband_min_depth", 0):
            why.append(f"{dp} read{'s' if dp != 1 else ''} at the position")
        if alt is not None and alt < q.get("proband_min_alt_reads", 0):
            why.append(f"{alt} supporting read{'s' if alt != 1 else ''}")
        if gt == "het" and vaf is not None and vaf < q.get("proband_min_vaf", 0):
            why.append(f"heterozygous call at allele fraction {_pct(vaf)}: possible mosaic or artefact")
    if dp is None and alt is None and vaf is None and gt is not None:
        why.append("the caller gave no read counts for this call")
    out = ("Weak call, confirm before reporting: " + "; ".join(why) + ".") if why else None
    flt = r.get("gnomad_filter")
    if flt not in (None, "", ".", "PASS"):
        # In the Genome in a Bottle exomes, 29 of 29 listed pathogenic calls at such sites were absent from the person's benchmark.
        bad = (f"The population data (gnomAD) marks this site as failing its own quality filters ({flt}): sequencing goes wrong here "
               "in many people, and a call at such a site is often an artefact. Confirm by an independent method before reporting.")
        out = bad if out is None else out + " " + bad
    if r.get("in_segmental_duplication"):
        dup = ("This position lies in a segmental duplication: a near-identical copy exists elsewhere in the genome, and reads from that copy "
               "placed here look like a variant. Confirm with a method that tells the copies apart before reporting.")
        out = dup if out is None else out + " " + dup
    return out


def _single_x(caution: str | None, r: dict, role: str, male: bool) -> str | None:
    if not (male and r.get(f"{role}_gt") == "het" and on_single_x(r["chrom"], r["pos"])):
        return caution
    more = "heterozygous call on the single X chromosome of a male: an artefact of similar sequence elsewhere, or a mosaic"
    return (caution[:-1] + "; " + more + ".") if caution else f"Weak call, confirm before reporting: {more}."


def _variant(r: dict, mode: str, covered: set | None = None, male: bool = False) -> dict:
    role = "tumour" if mode == "tumour" else "sample"
    own = r.get("patient_population")
    somatic = r.get("report_as") == "somatic"
    if not somatic:
        ev = [f"{e['code']} ({e['points']:+d}): {e['detail']}" for e in json.loads(r.get("germline_evidence") or "[]")]
    elif r.get("oncogenicity_evidence"):
        ev = [f"{e['code']} ({e['points']:+d}): {e['detail']}" for e in json.loads(r["oncogenicity_evidence"])]
    else:                                        # a table written before the reasons were stored
        ev = [c for c in (r.get("oncogenicity_codes") or "").split(",") if c]
    records = json.loads(r.get("amp_tier_records") or "[]") if somatic else []
    return {
        "name": _name(r),
        "gene": r.get("csq_gene"),
        "genomic": f"chr{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']} (GRCh38)",
        "transcript": " / ".join(x for x in (r.get("csq_refseq"), r.get("csq_transcript")) if x) or None, "exon": r.get("csq_exon"),
        "consequence": (r.get("csq_consequence") or "").replace("_", " "), "note": r.get("csq_note"),
        "class": r.get("reported_class"), "class_basis": r.get("reported_basis"),
        "computed_class": r.get("oncogenicity_class") if somatic else r.get("germline_class"),
        "evidence": ev,
        "call_caution": _single_x(call_caution(r, role, somatic), r, role, male and mode != "tumour"),
        # False when the population frequencies were not loaded for this chromosome: then nothing is known, which is not "not found"
        "frequency_data_covers": None if covered is None else (r.get("chrom") in covered),
        # a mitochondrial variant is in a share of the cell's many copies, not on one of two
        "mitochondrial": r.get("chrom") == "MT",
        # a man's one X: what a caller assuming two copies writes as homozygous is hemizygous
        "zygosity": None if r.get("chrom") == "MT" else "hemizygous" if male and mode != "tumour" and r.get(f"{role}_gt") == "hom"
        and on_single_x(r["chrom"], r["pos"]) else _ZYG.get(r.get(f"{role}_gt") or ""),
        "frequency_homoplasmic": _pct(r.get("gnomad_mito_af_hom")) if r.get("gnomad_mito_an") is not None else None,
        "frequency_heteroplasmic": _pct(r.get("gnomad_mito_af_het")) if r.get("gnomad_mito_an") is not None else None,
        "allele_fraction": _pct(r.get(f"{role}_vaf")), "depth": r.get(f"{role}_dp"),
        "normal_allele_fraction": _pct(r.get("normal_vaf")) if "normal_vaf" in r else None,
        "origin": r.get("origin"), "origin_basis": r.get("origin_basis"),
        "frequency_patient_population": _pct(r.get("patient_population_af")) if own else None,
        "frequency_indian_genomes": _pct(r.get("genomeindia_af")) if "genomeindia_af" in r else None,
        **_highest(r),
        "gene_disease": r.get("gencc_diseases"),
        "tier": r.get("amp_tier") if somatic else None,
        "tier_basis": r.get("amp_tier_basis") if somatic else None,
        "therapy_evidence": [{k: x.get(k) for k in ("record", "tier", "type", "significance", "disease", "therapies", "same_tumour", "link", "match", "profile")}
                             for x in records[:6]],
        "therapy_evidence_more": max(0, len(records) - 6),
        # gene-wide evidence ("PALB2 mutation") applied to a variant whose own effect is not established
        "tier_caution": ("The tier rests on evidence for mutations of this gene in general, and this variant's own oncogenicity is "
                         f"{(r.get('reported_class') or 'uncertain').replace('_', ' ')}. Confirm that the evidence applies to it.")
        if somatic and records and records[0].get("match") != "exact" and not records[0].get("held") and r.get("reported_class") not in ONC else None,
        "class_without_patient": r.get("germline_class_without_patient") if not somatic else None,
        "patient_notes": json.loads(r.get("patient_notes") or "[]") if not somatic else [],
        "phenotype_match": json.loads(r.get("phenotype_match") or "null") if not somatic else None,
        "conditions": None if somatic else (r.get("clinvar_condition") or "").replace("_", " ").replace("|", "; ") or None,
    }


def _cnv(c: dict) -> dict:
    """An inherited deletion or duplication, shaped like a variant for the page."""
    size = f"{c['size'] / 1e6:.2f} Mb" if c["size"] >= 1e6 else f"{c['size'] / 1e3:.1f} kb"
    word = "deletion" if c["type"] == "loss" else "duplication"
    genes = ", ".join(c["dosage_genes"][:6]) or ", ".join(c["gene_names"][:4])
    scored = "; ".join(f"{e['code']} {e['points']:+.2f}: {e['detail']}" for e in c["evidence"] if e["points"] or e["code"] in ("2B", "2G"))
    return {"event": True, "name": f"chr{c['chrom']}:{c['start']:,}-{c['end']:,} {word} ({size})", "gene": genes or None,
            "genomic": f"GRCh38 · {c['genes']} protein-coding genes" + (f" · genotype {c['genotype']}" if c.get("genotype") else "")
                       + (f" · {c['copies']} copies" if c.get("copies") is not None else ""),
            "consequence": (f"dosage-sensitive: {', '.join((c.get('dosage_regions') or [])[:3] + c['dosage_genes'][:8])}"
                            if c["dosage_genes"] or c.get("dosage_regions") else None),
            "class": c["class"].lower().replace(" ", "_").replace("uncertain_significance", "uncertain"), "tier": None,
            "basis_label": f"{c['points']:+.2f} points from", "tier_basis": scored or "no scored evidence", "notes": c.get("notes") or [],
            "therapy_evidence": [], "therapy_evidence_more": 0}


def _event(e: dict) -> dict:
    """A copy number change or fusion, shaped like a variant for the page."""
    if e["type"] == "fusion":
        name = f"{e['gene5']}::{e['gene3']} fusion"
        facts = f"breakpoints {e.get('breakpoint5')} and {e.get('breakpoint3')} · {e['reads']} supporting reads"
        csq = "in frame" if e.get("in_frame") else "out of frame" if e.get("in_frame") is False else "reading frame not given by the caller"
        if e.get("from") == "DNA":
            facts = f"found in DNA ({e.get('svtype')}) · " + facts + (f" · {e['junctions']} junctions" if e.get("junctions", 1) > 1 else "")
            csq = {True: "predicted in frame", False: "predicted out of frame", None: "reading frame not predictable"}[e.get("predicted_in_frame")] \
                  + (f" · {e['exons']}" if e.get("exons") else f" · {e['frame_note']}" if e.get("frame_note") else "") + " · confirm by RNA"
        elif e.get("also_in_dna"):
            facts += f" · also found in DNA ({e['also_in_dna']})"
    elif e["type"] == "rearrangement":
        name = f"{e['gene']} {e['named']}" if e.get("named") and not e["named"].startswith(e["gene"]) else e.get("named") or f"{e['gene']} rearrangement"
        facts = f"found in DNA ({e.get('svtype')}) · {e['where']} (GRCh38)" + (f" · {e['reads']} supporting reads" if e.get("reads") is not None else "")
        csq = e["what"] + ({True: " · coding length lost or gained is a multiple of three", False: " · shifts the reading frame", None: ""}[e.get("predicted_in_frame")]) \
              + (f" · {e['role_note']}" if e.get("role_note") else "")
    else:
        name = f"{e['gene']} {'amplification' if e['type'] == 'amplification' else 'deep deletion'}"
        facts = f"{e['where']} (GRCh38) · log2 ratio {e['log2']}" + (f" · {e['copies']} copies" if e.get("copies") is not None else "")
        csq = f"{int(e['gene_fraction'] * 100)}% of the gene" + (f" · {e['role_note']}" if e.get("role_note") else "")
    recs = e.get("records") or []
    return {"event": True, "name": name, "gene": e.get("gene") or e.get("gene3"), "genomic": facts, "consequence": csq, "class": None,
            "tier": e.get("tier"), "tier_basis": e.get("tier_basis"),
            "therapy_evidence": [{k: x.get(k) for k in ("record", "tier", "type", "significance", "disease", "therapies", "same_tumour", "link", "match", "profile")}
                                 for x in recs[:6]],
            "therapy_evidence_more": max(0, len(recs) - 6)}


def _read_as(placed) -> str | None:
    if isinstance(placed, dict):
        return f"{placed['name']} ({placed['doid']})"
    return placed


def _tmb_line(t: dict | None) -> str | None:
    if not t or t.get("per_megabase") is None:
        return None
    return (f"{t['per_megabase']} per megabase ({t['mutations']} mutations over {t['coding_megabases']} megabases of coding sequence), "
            + (f"at or above the setting of {t['high_at']}" if t.get("high") else f"below the setting of {t['high_at']}, or not judged"))


def _scope_limit(mode: str, run: dict) -> str:
    """What the run looked at beyond small variants: only what it was given files for."""
    if mode != "tumour":
        return ("Small variants" + (", and inherited deletions and duplications from the copy number file given" if run.get("germline_cnv") else
                                    " only: no copy number changes") + "; no other structural variants.")
    given = (run.get("settings") or {})
    have = [w for k, w in (("cnv", "copy number"), ("fusions", "fusions from RNA"), ("sv", "structural variants from DNA"),
                           ("hrd_segments", "allele-specific copy number for genomic scars"), ("msi_result", "an MSI caller's result")) if given.get(k)]
    lack = [w for k, w in (("cnv", "copy number changes"), ("fusions", "fusions from RNA"), ("sv", "structural variants from DNA"),
                           ("hrd_segments", "genomic scar scores"), ("msi_result", "a measured microsatellite status")) if not given.get(k)]
    return ("Beyond small variants the report holds only what the callers' files given to the run show"
            + (f" (given: {', '.join(have)})" if have else " (none were given)")
            + (f". Not assessed: {', '.join(lack)}." if lack else "."))


def _msi_line(m: dict | None) -> str | None:
    if not m:
        return None
    c, e = m.get("caller"), m.get("estimate") or {}
    parts = []
    if c:
        parts.append(f"{c['status']} by {c['caller']}: {c['score']} ({c['score_is']}; unstable at {c['high_at']} or more)")
    if e.get("per_megabase") is not None:
        parts.append(f"{'estimate from the variant calls: ' if not c else 'the variant calls give '}{e['status']}, {e['microsatellite_indels']} indels in coding "
                     f"microsatellites over {e['coding_megabases']} Mb = {e['per_megabase']} per Mb (unstable at {e['high_at']} or more, stable below {e['stable_below']})")
    elif not c:
        parts.append("not assessed: " + (e.get("notes") or [""])[0])
    if c and e.get("status") in ("MSI-high", "stable") and c["status"] in ("MSI-high", "stable") and e["status"] != c["status"]:
        parts.append("THE TWO DISAGREE: review")
    return "; ".join(parts)


def _hrd_line(h: dict | None) -> str | None:
    if not h:
        return None
    genes = "; ".join(f"{f['gene']} {f['variant']} ({f['class'].replace('_', ' ')}, {f['origin']})" for f in h.get("repair_gene_findings") or [])
    genes = f"repair gene findings: {genes}" if genes else "no pathogenic variant in the repair genes examined"
    if h.get("withheld"):
        return f"genomic scar scores withheld in the commercial profile pending patent clearance (see limits); {genes}"
    if "sum" not in h:
        return f"genomic scars not assessed (no allele-specific copy number segments given); {genes}"
    if not h["enough_genome"]:
        return f"genomic scars not assessed ({h['notes'][0]}); {genes}"
    return (f"scar score {h['sum']} (LOH {h['loh']} + TAI {h['tai']} + LST {h['lst']}; {'at or above' if h['high'] else 'below'} the published cut-off of {h['sum_high_at']}), "
            f"genomic LOH {h['loh_percent']}% ({'at or above' if h['loh_percent_high'] else 'below'} {h['loh_percent_high_at']}%), from {h['caller']} segments; {genes}")


def _case_summary(run: dict) -> dict | None:
    """What was given about the patient and family, and what the run made of it."""
    case, pat = run.get("case"), run.get("patient") or {}
    if not case:
        return None
    rel = [f"{m['relation']}{'' if m.get('sample') else ' (not sequenced)'}, "
           f"{'affected' if m.get('affected') else 'unaffected' if m.get('affected') is False else 'status not given'}" for m in case.get("members", [])]
    par = [f"{k}: {v.get('verdict', v) if isinstance(v, dict) else v}" for k, v in (pat.get("parentage") or {}).items()]
    return {"phenotype_terms": case.get("hpo") or [], "excluded_terms": case.get("excluded_hpo") or [],
            "terms_not_recognised": pat.get("phenotype_terms_not_recognised") or [], "relatives": rel, "parentage_check": par,
            "relatives_missing_from_vcf": pat.get("relatives_missing_from_vcf") or [], "phenotype_sources": pat.get("phenotype_sources") or [],
            "evidence_items": pat.get("evidence_items") or {}}


def _patient_limit(run: dict) -> str:
    if not run.get("case"):
        return "Evidence from the patient and family (phenotype, segregation, de novo status) is not used and can change a classification."
    return ("Patient and family evidence (PS2/PM6, PM3, BP2, PP1, BS4, PP4) is computed from the phenotype terms and the relatives given, "
            "with draft thresholds. A de novo call rests on the parents' reads at that position and should be confirmed by a second method; "
            "phenotype evidence is only as good as the terms supplied; functional studies and case counts from the literature are not used.")


_AUTOSOMES_XY = [str(i) for i in range(1, 23)] + ["X", "Y"]


def _input_summary(meta: dict, covered: set | None) -> dict:
    """What happened to the input before anything was classified."""
    n = meta.get("records_failing_the_callers_own_filters")
    by = meta.get("records_failing_the_callers_own_filters_by_filter") or {}
    kept = str(meta.get("records_failing_filters_were") or "").startswith("kept")
    build = meta.get("genome_build_check") or {}
    return {
        "records_failing_caller_filters": n, "failing_by_filter": by, "failing_records_kept": kept,
        "not_carried_by_the_samples": meta.get("variants_not_carried_by_the_samples"),
        "genome_build": "; ".join(x for x in (build.get("header"), build.get("reference_alleles")) if x) or ("not checked" if build.get("checked") is False else None),
        "frequency_chromosomes_missing": [c for c in _AUTOSOMES_XY if c not in covered] if covered is not None else None,
    }


def _sex_line(sx: dict | None) -> str | None:
    if not sx or sx.get("x_variants") is None:
        return None
    if not sx.get("inferred"):
        return f"not determined ({sx.get('why')})"
    line = f"{sx['inferred']} ({sx['heterozygous_fraction']:.0%} of {sx['x_variants']:,} X chromosome variants heterozygous)"
    if sx.get("agrees") is False:
        line += f"; THE REQUEST SAYS {sx['stated'].upper()}"
    elif sx.get("stated"):
        line += ", as stated on the request"
    return line


def _sex_limits(sx: dict | None) -> list[str]:
    if sx and sx.get("agrees") is False:
        return [f"The sample's X chromosome looks {sx['inferred']} and the request says {sx['stated']}. Rule out a sample mix-up before using this report; "
                "a difference can also have a medical reason."]
    return []


_SPLICE_COLUMNS = ("spliceai_ds_max", "openspliceai_ds_max")


def _splice_limits(variants: int, scored: int) -> list[str]:
    """Say so when the run had no splice predictions: without them a variant
    that disturbs splicing away from the two bases at an exon's edge is not
    recognised, and silent or intronic variants get no benign evidence."""
    if variants and scored == 0:
        return ["No splice predictions were loaded for this sample: variants that disturb splicing outside the two bases at each exon edge "
                "are not recognised, and silent and intronic variants were classified without splice evidence either way."]
    return []


def _region_limits(marked: bool) -> list[str]:
    if not marked:
        return ["Segmental duplications were not marked (the region list was not loaded): calls in genes with a near-identical copy elsewhere, "
                "such as PRSS1 or PMS2, carry no warning in this report."]
    return []


def _input_limits(meta: dict, covered: set | None) -> list[str]:
    i, out = _input_summary(meta, covered), []
    if i["records_failing_caller_filters"]:
        top = ", ".join(f"{k} {v:,}" for k, v in list(i["failing_by_filter"].items())[:4])
        out.append(f"{i['records_failing_caller_filters']:,} records that the variant caller marked as failing its own filters were "
                   + ("kept and are flagged where listed" if i["failing_records_kept"] else "left out before analysis") + f" ({top}).")
    if i["frequency_chromosomes_missing"]:
        out.append("Population frequencies are not loaded for chromosome(s) " + ", ".join(i["frequency_chromosomes_missing"])
                   + ": variants there were classified without frequency evidence, neither as rare nor as common.")
    unjudged, total = meta.get("records_without_a_filter_verdict"), meta.get("variants")
    if unjudged and total and unjudged >= 0.99 * total:
        out.append(f"The variant caller wrote no filter verdict on {unjudged:,} of the {total:,} records analysed: its filtering step "
                   "(for example FilterMutectCalls after Mutect2, or GATK's variant filtering) may not have been run on this file, "
                   "so unfiltered calls, which hold many more artefacts, were analysed as given.")
    if not meta.get("samples"):
        out.append("The input named no sample (a list of sites, or a file without genotype columns): zygosity, read depth and allele fraction "
                   "are unknown, so weak calls are not flagged and nothing rests on how the patient carries a variant.")
    if i["genome_build"] == "not checked":
        out.append("The genome build of the input was not checked (the check was switched off).")
    return out


def build(result_parquet, panel_genes: list[str] | None = None, panel_name: str | None = None, patient_id: str | None = None,
          secondary_findings: bool = False) -> dict:
    # A genome holds five million variants and a report lists a few dozen:
    # only a handful of narrow columns are read for everything, and whole rows
    # only for the variants that can appear. (Reading every row as it stood
    # took more than 15 GB for one genome and the report was killed.)
    names = pq.read_schema(result_parquet).names
    meta_path = Path(str(result_parquet) + ".run.json")
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
    run = meta.get("run") or {}
    light = pq.read_table(result_parquet, columns=[c for c in ("chrom", "csq_gene", "reported_class", "germline_class", "germline_points", "report_as")
                                                   + _SPLICE_COLUMNS if c in names])
    total = light.num_rows
    if total and "reported_class" not in names:
        raise ValueError("this table was not written by `varanno run`; it has no reported_class")
    mode = run.get("mode") or ("tumour" if "report_as" in names else "germline")
    covered = set(run["frequency_chromosomes"]) if run.get("frequency_chromosomes") is not None else None
    sx = run.get("sex_check") or {}
    # the sex on the request decides; without one, what the X chromosome shows
    male = ((run.get("case") or {}).get("sex") or sx.get("stated") or sx.get("inferred")) == "male"
    col = lambda c: light[c].to_pylist() if c in light.column_names else [None] * total
    cls, gcls, pts, genes = col("reported_class"), col("germline_class"), col("germline_points"), col("csq_gene")
    in_panel = [True] * total
    if panel_genes is not None:
        keep = set(panel_genes)
        hit = {g: any(x in keep for x in (g or "").upper().split("|")) for g in set(genes)}
        in_panel = [hit[g] for g in genes]
    n_panel = sum(in_panel)
    facts = {"any_mt": "MT" in set(col("chrom")), "has_regions": "in_segmental_duplication" in names or not total,
             "splice_scored": sum(1 for cs in zip(*(col(c) for c in _SPLICE_COLUMNS)) if any(x is not None for x in cs))}
    if mode == "tumour":
        wanted = [True] * total                       # a tumour file holds the somatic calls only: every row may be listed
    else:
        wanted = [c in P_LP or g in P_LP or (c == "uncertain" and (p or 0) >= 3 and ok) for c, g, p, ok in zip(cls, gcls, pts, in_panel)]
    n_benign = sum(1 for c, ok in zip(cls, in_panel) if ok and c in ("benign", "likely_benign"))
    n_uncertain = sum(1 for c, ok in zip(cls, in_panel) if ok and c == "uncertain")
    del light, cls, gcls, pts
    all_rows, at = [], 0
    for batch in pq.ParquetFile(result_parquet).iter_batches(batch_size=50000):
        take = [i for i in range(batch.num_rows) if wanted[at + i]]
        if take:
            for i, r in zip(take, batch.take(take).to_pylist()):
                r["_in_panel"] = in_panel[at + i]
                all_rows.append(r)
        at += batch.num_rows
    rows = [r for r in all_rows if r.pop("_in_panel")]
    sections: list[dict] = []
    add = lambda title, note, items: sections.append({"title": title, "note": note, "variants": items})
    reasons = _confirm_reasons()
    confirm_note = CONFIRM_NOTE.format(dups=", or the position lies in a segmental duplication" if "segmental_duplication" in reasons else "")
    by = lambda r: (r.get("csq_gene") or "", r["pos"])
    if mode == "tumour":
        som = [r for r in rows if r["report_as"] == "somatic"]
        germ = [r for r in rows if r["report_as"] == "germline"]
        t12 = [r for r in som if (r.get("amp_tier") or "").startswith(("I-", "II-"))]
        t12.sort(key=lambda r: (r["amp_tier"], by(r)))
        onc3 = sorted((r for r in som if r not in t12 and r.get("reported_class") in ONC), key=by)
        add("Somatic variants with clinical significance (Tier I and II)",
            "Tier from curated CIViC evidence for this variant; the evidence rows show the tumour type each applies to.", [_variant(r, mode, covered, male) for r in t12])
        add("Other oncogenic or likely oncogenic somatic variants (Tier III)",
            "Oncogenic by the ClinGen/CGC/VICC standard, with no curated therapy, diagnostic or prognostic evidence found.", [_variant(r, mode, covered, male) for r in onc3])
        und = [r for r in t12 + onc3 if r.get("origin") == "undetermined"]
        gplp = sorted((r for r in germ if r.get("reported_class") in P_LP), key=by)
        doubt = [r for r in gplp if needs_confirmation(r, reasons)]
        add("Germline findings in the matched normal",
            "Pathogenic or likely pathogenic variants carried by the normal sample. These are inherited findings: confirm in an "
            "accredited germline test and offer genetic counselling before reporting.",
            [_variant(r, mode, covered, male) for r in gplp if r not in doubt])
        if doubt:
            add(CONFIRM_TITLE, confirm_note, [_variant(r, mode, covered, male) for r in doubt])
        clash = [r for r in som if r.get("oncogenicity_class") in ONC and r.get("reported_class") not in ONC] + \
                [r for r in germ if r.get("germline_class") in P_LP and r.get("reported_class") not in P_LP]
        if clash:
            add(CLASH_TITLE, CLASH_NOTE, [_variant(r, mode, covered, male) for r in sorted(clash, key=by)])
        st = run.get("structural") or {}
        if st:
            ev = [e for e in st.get("events", []) if panel_genes is None or {e.get("gene"), e.get("gene5"), e.get("gene3")} & set(panel_genes)]
            files = "; ".join(f"{k.replace('_', ' ')} from {v['caller']} ({v['file']})" for k, v in st.items() if isinstance(v, dict) and "caller" in v)
            add("Copy number changes, gene fusions and rearrangements" if "structural_variants" in st else "Copy number changes and gene fusions", f"Read from the callers' files: {files}. " + " ".join(st.get("notes", [])), [_event(e) for e in ev])
        counts = {"somatic_or_undetermined": len(som), "germline": len(germ), "origin_undetermined_among_reported": len(und),
                  "somatic_uncertain_or_benign_not_listed": len(som) - len(t12) - len(onc3)}
    else:
        plp_all = sorted((r for r in rows if r.get("reported_class") in P_LP), key=by)
        doubt = [r for r in plp_all if needs_confirmation(r, reasons)]
        plp = [r for r in plp_all if r not in doubt]
        vus = sorted((r for r in rows if r.get("reported_class") == "uncertain"
                      and json.loads(r.get("germline_evidence") or "[]") and (r.get("germline_points") or 0) >= 3), key=by)
        add("Pathogenic and likely pathogenic variants", "ACMG/AMP classification. Zygosity and the gene's inheritance pattern decide "
            "whether a finding explains the patient's condition; that judgement is the reviewer's.", [_variant(r, mode, covered, male) for r in plp])
        add("Variants of uncertain significance closest to likely pathogenic",
            "Uncertain variants with three or more points of pathogenic evidence (likely pathogenic starts at six). Listed for review, not as findings.",
            [_variant(r, mode, covered, male) for r in vus])
        if doubt:
            add(CONFIRM_TITLE, confirm_note, [_variant(r, mode, covered, male) for r in doubt])
        clash = sorted((r for r in rows if r.get("germline_class") in P_LP and r.get("reported_class") not in P_LP), key=by)
        if clash:
            add(CLASH_TITLE, CLASH_NOTE, [_variant(r, mode, covered, male) for r in clash])
        counts = {"pathogenic_or_likely": len(plp), "pathogenic_or_likely_to_confirm_first": len(doubt), "uncertain_listed": len(vus),
                  "uncertain_not_listed": n_uncertain - len(vus), "benign_or_likely_not_listed": n_benign}
    gc = run.get("germline_cnv") or {}
    if gc:
        shown = [c for c in gc.get("cnvs", []) if c["class"] in ("Pathogenic", "Likely pathogenic")
                 or (c["class"] == "Uncertain significance" and (c["points"] > 0 or c["dosage_genes"] or c.get("dosage_regions")))]
        if panel_genes is not None:
            shown = [c for c in shown if set(c["gene_names"]) & set(panel_genes)]
        add("Inherited deletions and duplications (copy number variants)",
            f"Read from {gc.get('file')}: {gc.get('variants')} deletions and duplications, classified by the ACMG/ClinGen copy number standard. "
            + gc.get("note", "") + " Listed: pathogenic, likely pathogenic, and uncertain ones with any pathogenic evidence or a dosage-sensitive gene.",
            [_cnv(c) for c in shown])
    sf_summary = None
    if secondary_findings:
        # Secondary findings are looked for in the whole exome or genome, not
        # only in the panel, and in the inherited variants only.
        from .germline.secondary import findings
        role = "normal" if mode == "tumour" else "sample"
        pool = [r for r in all_rows if mode != "tumour" or r.get("report_as") == "germline"]
        sf = findings(pool, role)
        items = []
        for f in sf["findings"]:
            for r in sorted(f["variants"], key=by):
                v = _variant(r, "germline")
                v["tier_caution"] = f"{f['disease']}. Reportable because: {f['why']}." + (f" {f['reviewer_note']}" if f["reviewer_note"] else "")
                items.append(v)
        add(f"Secondary findings (ACMG SF v{sf['list_version']})",
            f"Pathogenic and likely pathogenic variants in the {sf['genes_on_list']} genes of the ACMG secondary findings list that meet its "
            "reporting rules. Return them only if the patient agreed to receive secondary findings, and confirm before reporting. "
            + sf["citation"], items)
        sf_summary = {"list_version": sf["list_version"], "reportable_genes": [f["gene"] for f in sf["findings"]],
                      "not_reportable": sf["not_reportable"]}
        counts["secondary_findings_genes"] = len(sf["findings"])
    rep = {
        "secondary_findings": sf_summary,
        "title": "Tumour variant report" if mode == "tumour" else "Germline variant report",
        "status": DISCLAIMER,
        "patient_id": patient_id, "mode": mode, "samples": run.get("samples"), "case": _case_summary(run),
        "ancestry": POPULATIONS.get(run.get("ancestry") or ""), "tumour_type": run.get("tumour_type"), "tumour_type_read_as": _read_as(run.get("tumour_type_read_as")), "tmb": run.get("tmb"), "msi": run.get("msi"), "hrd": run.get("hrd"),
        "panel": {"name": panel_name, "genes": len(panel_genes), "variants_outside_panel": total - n_panel} if panel_genes is not None else None,
        "variants_analysed": n_panel, "counts": counts, "sections": sections,
        "input": _input_summary(meta, covered),
        "sex_check": sx or None,
        "methods": {
            "profile": meta.get("profile"), "varanno_version": meta.get("varanno_version"), "run_at": meta.get("run_at"),
            "germline_rules": run.get("germline_rules"), "somatic_rules": run.get("somatic_rules"),
            "sources": [{k: s.get(k) for k in ("source", "version", "licence")} for s in meta.get("sources_used", [])],
            "sources_excluded_by_licence": meta.get("sources_excluded_by_licence", []),
        },
        "limits": [
            _scope_limit(mode, run),
            "Variant names follow HGVS on the MANE Select transcript, given by its RefSeq number where the pairing is loaded. An insertion or deletion more than 60 bases into an intron is named where it was called, without moving it to the 3' end of a repeat.",
            "Regions the sequencing did not cover are not known to this report: absence of a finding is not a negative result for those regions.",
            ("Mitochondrial variants are classified only when the mitochondrial gene models and frequencies are loaded; "
             if facts["any_mt"] else "The input held no mitochondrial variants. ")
            + "Symbolic records such as <DEL> are not interpreted. "
            "Each gene is read on its MANE Select transcript only: a change that is silent or intronic there can alter the protein of another transcript.",
            _patient_limit(run),
        ] + _input_limits(meta, covered) + _splice_limits(total, facts["splice_scored"]) + _region_limits(facts["has_regions"]) + _sex_limits(sx),
    }
    # papers, open trials and drug labels for the listed variants, when `varanno evidence` has been run
    return _evidence.attach(rep, result_parquet)


# --- HTML ------------------------------------------------------------------
_CSS = """
body{font:14px/1.45 -apple-system,Segoe UI,Helvetica,Arial,sans-serif;color:#1c2024;max-width:960px;margin:24px auto;padding:0 20px}
h1{font-size:22px;margin:0 0 4px} h2{font-size:16px;margin:28px 0 4px;border-bottom:1px solid #d5d9de;padding-bottom:4px}
.status{background:#fff4e5;border:1px solid #f0c987;padding:8px 12px;border-radius:6px;margin:12px 0}
.meta td{padding:2px 16px 2px 0;vertical-align:top} .meta td:first-child{color:#5b6470}
.note{color:#5b6470;margin:2px 0 10px} .none{color:#5b6470;font-style:italic}
.v{border:1px solid #d5d9de;border-radius:6px;padding:10px 14px;margin:10px 0;page-break-inside:avoid}
.v h3{font-size:15px;margin:0 0 2px} .tag{display:inline-block;border-radius:10px;padding:1px 9px;font-size:12px;margin-left:6px;background:#e8ecf1}
.tag.bad{background:#fde3e1;color:#8c1d18} .tag.tier{background:#e1ecfd;color:#173f8a}
.sub{color:#5b6470;font-size:13px} ul{margin:4px 0 4px 18px;padding:0} table{border-collapse:collapse}
.ev td,.ev th{border-top:1px solid #e3e6ea;padding:3px 10px 3px 0;font-size:13px;text-align:left;vertical-align:top}
.src td,.src th{padding:2px 14px 2px 0;font-size:13px;text-align:left} @media print{body{margin:0}}
"""


def _e(x) -> str:
    return html.escape("" if x is None else str(x))


def _evidence_table(v: dict) -> str:
    out: list[str] = []
    if v.get("therapy_evidence"):
        out.append('<table class="ev"><tr><th>Tier</th><th>Evidence</th><th>Therapy</th><th>Tumour type</th><th>Record</th></tr>')
        for x in v["therapy_evidence"]:
            sig = {"SENSITIVITYRESPONSE": "sensitivity or response"}.get(x.get("significance"), (x.get("significance") or "").replace("_", " ").lower())
            what = f'{(x.get("type") or "").capitalize()}: {sig}' + ("" if x.get("match") == "exact" else f' (evidence for "{x.get("profile")}")')
            rec = f'<a href="{_e(x.get("link"))}">{_e(x.get("record"))}</a>' if (x.get("link") or "").startswith("https://") else _e(x.get("record"))
            out.append(f'<tr><td>{_e(x.get("tier"))}</td><td>{_e(what)}</td><td>{_e((x.get("therapies") or "").replace("|", " + "))}</td>'
                       f'<td>{_e(x.get("disease"))}{"" if x.get("same_tumour") else " (other tumour type)"}</td><td>{rec}</td></tr>')
        out.append("</table>")
        if v.get("therapy_evidence_more"):
            out.append(f'<div class="sub">and {v["therapy_evidence_more"]} more records in the data file</div>')
    return "".join(out)


def _variant_html(v: dict) -> str:
    kind = "bad" if v["class"] in P_LP + ONC else ""
    tags = f'<span class="tag {kind}">{_e((v["class"] or "").replace("_", " "))}</span>'
    if v.get("tier"):
        tags += f'<span class="tag tier">Tier {_e(v["tier"])}</span>'
    facts = [v["genomic"], v["consequence"]]
    if v.get("transcript"):
        facts.append(f'{v["transcript"]}' + (f', exon {v["exon"]}' if v.get("exon") else ""))
    reads = []
    if v.get("zygosity") and not v.get("tier") and v.get("origin") is None:
        reads.append(v["zygosity"])
    if v.get("allele_fraction"):
        reads.append(f'{"heteroplasmy (share of mitochondrial copies)" if v.get("mitochondrial") else "allele fraction"} {v["allele_fraction"]}' + (f' of {v["depth"]} reads' if v.get("depth") else ""))
    if v.get("normal_allele_fraction") is not None:
        reads.append(f'normal {v["normal_allele_fraction"]}')
    if v.get("origin"):
        reads.append(f'origin {v["origin"]} ({v["origin_basis"]})')
    freq = []
    if v.get("frequency_patient_population") is not None:
        freq.append(f'patient population {v["frequency_patient_population"]}')
    elif "frequency_patient_population" in v and v.get("frequency_highest") is None:
        pass
    if v.get("frequency_homoplasmic") is not None:
        freq.append(f'in all copies in {v["frequency_homoplasmic"]} of people, in some copies in {v["frequency_heteroplasmic"]}')
    if v.get("frequency_indian_genomes") is not None:
        freq.append(f'Indian genomes (GenomeIndia) {v["frequency_indian_genomes"]}')
    if v.get("frequency_highest") is not None:
        freq.append(f'highest {v["frequency_highest"]}' + (f' ({v["frequency_highest_population"]})' if v.get("frequency_highest_population") else ""))
    out = [f'<div class="v"><h3>{_e(v["name"])}{tags}</h3>', f'<div class="sub">{_e(" · ".join(x for x in facts if x))}</div>']
    if v.get("event"):
        out[0] = out[0].replace('<span class="tag "></span>', "")
        out.append(f'<div class="sub">{_e(v.get("basis_label") or "Tier from")}: {_e(v.get("tier_basis") or "")}</div>')
        for n in v.get("notes") or []:
            out.append(f'<div class="sub">{_e(n)}</div>')
        return "".join(out) + _evidence_table(v) + _evidence.variant_html(v) + "</div>"
    if reads:
        out.append(f'<div class="sub">{_e(" · ".join(reads))}</div>')
    absent = "population data not loaded for this chromosome" if v.get("frequency_data_covers") is False else "not found in gnomAD"
    out.append(f'<div class="sub">Population frequency: {_e(", ".join(freq) if freq else absent)}</div>')
    basis = v.get("class_basis") or ""
    line = f'Classification from: {_e(basis)}'
    if basis != "computed by varanno":
        line += f' · computed independently: {_e((v.get("computed_class") or "").replace("_", " "))}'
    out.append(f'<div class="sub">{line}</div>')
    if v.get("conditions"):
        out.append(f'<div class="sub">Conditions in ClinVar: {_e(v["conditions"][:300])}</div>')
    if v.get("class_without_patient") and v.get("computed_class") and v["class_without_patient"] != v["computed_class"]:
        out.append(f'<div class="sub">Patient and family evidence moved the computed class from '
                   f'{_e(v["class_without_patient"].replace("_", " "))} to {_e(v["computed_class"].replace("_", " "))}</div>')
    m = v.get("phenotype_match")
    if m:
        out.append(f'<div class="sub">Phenotype: gene ranks {_e(m.get("rank"))} of {_e(m.get("genes"))} for the patient\'s findings'
                   f' (estimated share {100 * (m.get("share") or 0):.0f}%; {_e(m.get("disease"))})</div>')
    if v.get("evidence"):
        out.append("<ul>" + "".join(f"<li>{_e(x)}</li>" for x in v["evidence"]) + "</ul>")
    if v.get("patient_notes"):
        out.append('<div class="sub">Considered and not counted: ' + _e("; ".join(v["patient_notes"])) + "</div>")
    if v.get("note"):
        out.append(f'<div class="sub">Note: {_e(v["note"])}</div>')
    if v.get("call_caution"):
        out.append(f'<div class="status">{_e(v["call_caution"])}</div>')
    if v.get("tier_caution"):
        out.append(f'<div class="status">{_e(v["tier_caution"])}</div>')
    out.append(_evidence_table(v))
    out.append(_evidence.variant_html(v))
    out.append("</div>")
    return "".join(out)


def to_html(rep: dict) -> str:
    rows = [("Patient", rep.get("patient_id")), ("Samples", ", ".join(f"{k}: {v}" for k, v in (rep.get("samples") or {}).items()) or None),
            ("Phenotype given", ", ".join((rep.get("case") or {}).get("phenotype_terms") or []) or None),
            ("Relatives", "; ".join((rep.get("case") or {}).get("relatives") or []) or None),
            ("Parentage check", "; ".join((rep.get("case") or {}).get("parentage_check") or []) or None),
            ("Ancestry given", rep.get("ancestry")), ("Tumour type", rep.get("tumour_type")), ("Tumour type read as", rep.get("tumour_type_read_as")),
            ("Tumour mutation burden (draft)", _tmb_line(rep.get("tmb"))),
            ("Microsatellite instability (draft)", _msi_line(rep.get("msi"))),
            ("Homologous recombination deficiency (draft)", _hrd_line(rep.get("hrd"))),
            ("Panel", f'{rep["panel"]["name"] or "gene list"} ({rep["panel"]["genes"]} genes; {rep["panel"]["variants_outside_panel"]} variants outside it not analysed)'
             if rep.get("panel") else None),
            ("Gene list taken from", f'{rep["panel"]["source"]["document"]}, {rep["panel"]["source"]["where"]}. {rep["panel"]["note"]}'
             if (rep.get("panel") or {}).get("source") else None),
            ("Variants analysed", rep.get("variants_analysed")),
            ("Left out before analysis", f'{(rep.get("input") or {}).get("records_failing_caller_filters"):,} records the variant caller marked as failing its own filters'
             if (rep.get("input") or {}).get("records_failing_caller_filters") and not rep["input"]["failing_records_kept"] else None),
            ("Genome build of the input", (rep.get("input") or {}).get("genome_build")),
            ("Sex from the X chromosome", _sex_line(rep.get("sex_check"))),
            ("Not listed below", ", ".join(f'{v} {k.replace("_", " ")}' for k, v in rep["counts"].items() if "not_listed" in k) or None)]
    out = ['<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">', f"<title>{_e(rep['title'])}</title><style>{_CSS}{_evidence.CSS}</style></head><body>",
           f"<h1>{_e(rep['title'])}</h1>", f'<div class="status">{_e(rep["status"])}</div>', '<table class="meta">']
    out += [f"<tr><td>{_e(k)}</td><td>{_e(v)}</td></tr>" for k, v in rows if v not in (None, "")]
    out.append("</table>")
    for s in rep["sections"]:
        out.append(f"<h2>{_e(s['title'])} ({len(s['variants'])})</h2><div class=\"note\">{_e(s['note'])}</div>")
        out += [_variant_html(v) for v in s["variants"]] or ['<div class="none">None found.</div>']
    m = rep["methods"]
    out.append("<h2>Limits of this analysis</h2><ul>" + "".join(f"<li>{_e(x)}</li>" for x in rep["limits"] + [f"Mutation burden: {n}" for n in (rep.get("tmb") or {}).get("notes", [])]
                                                            + [f"Microsatellite instability: {n}" for k in ("caller", "estimate") for n in ((rep.get("msi") or {}).get(k) or {}).get("notes", [])]
                                                            + [f"Homologous recombination deficiency: {n}" for n in (rep.get("hrd") or {}).get("notes", [])]) + "</ul>")
    out.append(_evidence.footer_html(rep))
    out.append("<h2>Methods and data versions</h2>")
    out.append(f'<div class="note">varanno {_e(m.get("varanno_version"))}, {_e(m.get("profile"))} licence profile, run {_e(m.get("run_at"))}. '
               f'Germline rules {_e(m.get("germline_rules"))}' + (f', somatic rules {_e(m.get("somatic_rules"))}' if m.get("somatic_rules") else "") + ".</div>")
    out.append('<table class="src"><tr><th>Source</th><th>Version</th><th>Licence</th></tr>')
    out += [f"<tr><td>{_e(s['source'])}</td><td>{_e(s['version'])}</td><td>{_e(s['licence'])}</td></tr>" for s in m.get("sources", [])]
    out.append("</table>")
    if m.get("sources_excluded_by_licence"):
        out.append(f'<div class="note">Loaded but not used under this licence profile: {_e(", ".join(m["sources_excluded_by_licence"]))}.</div>')
    out.append("</body></html>")
    return "\n".join(out)


def write(result_parquet, out_html, panel: str | None = None, panel_name: str | None = None, patient_id: str | None = None,
          secondary_findings: bool = False) -> dict:
    genes = name = source = None
    if panel:
        from .panels import resolve
        genes, name, source = resolve(panel)
    rep = build(result_parquet, genes, panel_name or name, patient_id, secondary_findings)
    if source and rep.get("panel"):
        # a built-in list: say where it came from, and that it is the gene content only
        rep["panel"]["source"] = source
        rep["panel"]["note"] = ("Gene content as published in the maker's FDA document; the variants were called and interpreted by this "
                                "pipeline, not by the maker's test.")
    out_html = Path(out_html)
    out_html.write_text(to_html(rep), encoding="utf-8")
    out_html.with_suffix(".json").write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
    return {"report": str(out_html), "data": str(out_html.with_suffix(".json")), "mode": rep["mode"], "variants_analysed": rep["variants_analysed"],
            "listed": {s["title"]: len(s["variants"]) for s in rep["sections"]}, "counts": rep["counts"]}
