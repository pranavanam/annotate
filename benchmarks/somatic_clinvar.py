"""Somatic engine against ClinVar's somatic classifications.

Usage: python benchmarks/somatic_clinvar.py BUNDLES [commercial|research]

Oncogenicity is scored against ClinVar's oncogenicity field. The engine never
uses a variant's own ClinVar record, and here it also leaves out CIViC
oncogenic records of the same protein change (they carry no coordinates, so
they may describe the same variant). Results in benchmarks/results/ from
before January 2027 were run WITHOUT that second exclusion.
Tiers are scored against ClinVar's somatic clinical impact field. Our tiers
come from CIViC; CIViC itself submitted 10 of the 1,752 clinical impact
records in ClinVar (submission_summary, December 2026), so the two are
close to independent. Note who the truth is: one laboratory submitted 2,218
of ClinVar's 2,457 oncogenicity records and one paediatric laboratory 1,497
of the 1,752 clinical impact records. No tumour type is used on either side,
so this compares the best tier in any tumour type.
"""
import sys
from collections import Counter

import duckdb

from varanno.bundle import find_bundles
from varanno.consequence import GeneModels
from varanno.germline.engine import load_rules as germline_rules
from varanno.somatic.engine import load_rules, oncogenicity, tier
from varanno.somatic.run import load_knowledge

root = sys.argv[1]
p = {b["source"]: b["path"] for b in find_bundles(root)}
gm = GeneModels.load(p["ensembl"])
profile = sys.argv[2] if len(sys.argv) > 2 else "commercial"
kb, R, G = load_knowledge(root, profile), load_rules(), germline_rules()
con = duckdb.connect()
allowed = {b["source"] for b in find_bundles(root) if profile == "research" or b.get("commercial_use") == "yes"}
p = {k: v for k, v in p.items() if k in allowed}
roles = {g: (t, o) for g, t, o in con.execute(f"SELECT gene,tsg,oncogene FROM read_parquet('{p['generoles']}')").fetchall()}
roles2 = {}
for src in ("cohort_roles", "tcga_roles"):
    if src in p:
        for g, t, o in con.execute(f"SELECT gene,tsg,oncogene FROM read_parquet('{p[src]}')").fetchall():
            a, b = roles2.get(g, (False, False))
            roles2[g] = (a or t, b or o)
extra, joins, have_freq = "", "", "gnomad" in p
if "alphamissense" in p:
    extra += ", am.am_pathogenicity"; joins += f" LEFT JOIN read_parquet('{p['alphamissense']}') am USING (chrom,pos,ref,alt)"
if have_freq:
    extra += ", g.af_grpmax, g.af"; joins += f" LEFT JOIN read_parquet('{p['gnomad']}') g USING (chrom,pos,ref,alt)"
rows = con.execute(f"SELECT c.chrom,c.pos,c.ref,c.alt,c.oncogenicity,c.somatic_impact,c.clnsig,c.stars,c.variation_id{extra} FROM read_parquet('{p['clinvar']}') c{joins} "
                   "WHERE c.oncogenicity IS NOT NULL OR c.somatic_impact IS NOT NULL").fetchall()
cols = [d[0] for d in con.description]
onc, tr, tr_germ, tr_strict = Counter(), Counter(), Counter(), Counter()
# Three readings of evidence about "mutations of the gene" (tiers.category_needs_oncogenic):
#   tr         the rules as loaded (default false: it counts for any protein-changing variant)
#   tr_strict  the switch on: it counts only when the engine itself computes the variant (likely) oncogenic
#   tr_germ    the switch on, and it also counts when ClinVar holds a germline pathogenic classification of
#              the variant at two stars or more. A different ClinVar field from the tier being tested,
#              but not independent of it.
import copy
from varanno.pipeline import known_germline
R_strict = copy.deepcopy(R)
R_strict["tiers"]["category_needs_oncogenic"] = True
for r in rows:
    d = dict(zip(cols, r))
    c = gm.annotate(d["chrom"], d["pos"], d["ref"], d["alt"])
    row = {f"csq_{k}": v for k, v in c.to_dict().items()} | {k: d[k] for k in ("chrom", "pos", "ref", "alt")}
    row["alphamissense_am_pathogenicity"] = d.get("am_pathogenicity")
    row["gnomad_af_grpmax"], row["gnomad_af"] = d.get("af_grpmax"), d.get("af")
    row["generoles_tsg"], row["generoles_oncogene"] = roles.get(c.gene, (False, False))
    row["cohort_roles_tsg"], row["cohort_roles_oncogene"] = roles2.get(c.gene, (False, False))
    o = oncogenicity(row, kb, R, G, have_frequency_data=have_freq, leave_out_same_change=True)
    t = tier(row, kb, R, o)
    truth = {"Oncogenic": "oncogenic", "Likely_oncogenic": "oncogenic", "Oncogenic/Likely_oncogenic": "oncogenic",
             "Uncertain_significance": "uncertain", "Benign": "benign", "Likely_benign": "benign"}.get(d["oncogenicity"])
    if truth:
        ours = {"likely_oncogenic": "oncogenic", "likely_benign": "benign"}.get(o.classification, o.classification)
        onc[(truth, ours)] += 1
    if d["somatic_impact"] and d["somatic_impact"].startswith("Tier_"):
        tr[(d["somatic_impact"].split("_")[1], t.tier.split("-")[0])] += 1
        g_cls, g_basis = known_germline({"clinvar_clnsig": d["clnsig"], "clinvar_stars": d["stars"], "clinvar_variation_id": d["variation_id"]})
        est = f"classified {g_cls} (germline) by {g_basis}" if g_cls in ("pathogenic", "likely_pathogenic") else None
        tr_germ[(d["somatic_impact"].split("_")[1], tier(row, kb, R_strict, o, established=est).tier.split("-")[0])] += 1
        tr_strict[(d["somatic_impact"].split("_")[1], tier(row, kb, R_strict, o).tier.split("-")[0])] += 1
print("profile:", profile, "| hotspot data:", bool(kb.recurrence), "| frequency data:", have_freq, "| predictor:", "alphamissense" in p)
print("oncogenicity (ClinVar, ours):")
for k, v in sorted(onc.items()):
    print("  ", k, v)
print("tier (ClinVar, ours):")
for k, v in sorted(tr.items()):
    print("  ", k, v)
print("tier (ClinVar, ours), with tiers.category_needs_oncogenic on: gene-wide evidence only for variants computed oncogenic or likely oncogenic:")
for k, v in sorted(tr_strict.items()):
    print("  ", k, v)
print("tier (ClinVar, ours), the same, and also where ClinVar holds a germline pathogenic classification (2 stars or more):")
for k, v in sorted(tr_germ.items()):
    print("  ", k, v)
