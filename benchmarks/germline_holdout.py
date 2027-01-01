"""Germline engine on a temporal hold-out.

Usage: python benchmarks/germline_holdout.py BUNDLES OLD_CLINVAR.parquet [min_stars] [chroms|all] [rules.yaml|-] [vus]

Truth: variants that ClinVar classifies pathogenic or benign in the newest
release at min_stars or more, and that were uncertain, conflicting or absent
in the old release. The engine sees no ClinVar classification of the variant
itself, and PS1/PM5/PM1 see only the old release. The other inputs (ClinGen,
GenCC, gnomAD, predictors) are the loaded, current ones, not frozen copies.

Precision here counts only variants that ClinVar resolved. With a sixth
argument "vus", variants first submitted in the new release as uncertain are
scored too and reported under "uncertain_in_clinvar": the share of those the
engine calls pathogenic or benign is its over-call rate against laboratories.
Set VUS_SAMPLE to a Parquet of chrom, pos, ref, alt to score only those
uncertain variants (for example the ones splice scores were computed for).
"chroms" (comma separated) limits the run to chromosomes whose frequency
data is loaded.
"""
import json
import sys
import tempfile
from collections import Counter

import duckdb

from varanno.benchmark import temporal
from varanno.bundle import find_bundles
from varanno.consequence import GeneModels
from varanno.germline.engine import KnownMissense, classify, load_rules
from varanno.somatic.knowledge import build_pathogenic_aa

root, old = sys.argv[1], sys.argv[2]
min_stars = int(sys.argv[3]) if len(sys.argv) > 3 else 2
chroms = sys.argv[4].split(",") if len(sys.argv) > 4 and sys.argv[4] != "all" else None
p = {b["source"]: b["path"] for b in find_bundles(root)}
truth = tempfile.mktemp(suffix=".parquet")
with_vus = len(sys.argv) > 6 and sys.argv[6] == "vus"
summary = temporal.build(old, p["clinvar"], truth, min_stars=min_stars, new_classes=("P", "B", "VUS") if with_vus else ("P", "B"))
con = duckdb.connect()
where = "" if not chroms else " WHERE t.chrom IN (" + ",".join(f"'{c}'" for c in chroms) + ")"
gn = ", g.af_grpmax, g.af, g.faf95_max, g.grpmax, g.filter AS gnomad_filter, g.chrom IS NOT NULL AS in_gnomad" if "gnomad" in p else ""
gj = f" LEFT JOIN read_parquet('{p['gnomad']}') g USING (chrom,pos,ref,alt)" if "gnomad" in p else ""
sp = "openspliceai" in p   # splice scores, if that bundle is present
gn += ", s.ds_max" if sp else ""
gj += f" LEFT JOIN read_parquet('{p['openspliceai']}') s USING (chrom,pos,ref,alt)" if sp else ""
cs = "gnomad_constraint" in p   # gene constraint, for PP2
gn += ", k.mis_z" if cs else ""
rows = con.execute(
    f"SELECT t.chrom,t.pos,t.ref,t.alt,t.gene,t.new_class,t.old_class, am.am_pathogenicity{gn} FROM read_parquet('{truth}') t "
    f"LEFT JOIN read_parquet('{p['alphamissense']}') am USING (chrom,pos,ref,alt){gj}"
    + (f" LEFT JOIN read_parquet('{p['gnomad_constraint']}') k ON k.gene = t.gene" if cs else "") + f"{where}").fetchall()
cols = [d[0] for d in con.description]
gm = GeneModels.load(p["ensembl"])
hi = dict(con.execute(f"SELECT gene,hi_score FROM read_parquet('{p['clingen']}')").fetchall())
gc = dict(con.execute(f"SELECT gene,best_classification FROM read_parquet('{p['gencc']}')").fetchall())
R = load_rules(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != "-" else load_rules()
# PS1 and PM5 may only know what ClinVar knew at the old release
# (built once and kept beside the old release: it takes several minutes)
import os
kdir = old + ".known"
if not os.path.exists(f"{kdir}/pathogenic_aa/old/data.parquet"):
    os.makedirs(f"{kdir}/genemodels", exist_ok=True)
    if not os.path.exists(f"{kdir}/genemodels/v"):
        os.symlink(os.path.dirname(p["ensembl"]), f"{kdir}/genemodels/v")
    build_pathogenic_aa(kdir, "old", gm=gm, clinvar_parquet=old)
known = KnownMissense.load(f"{kdir}/pathogenic_aa/old/data.parquet")
# the test of whether loss of function is a disease mechanism (PVS1) may likewise only count what ClinVar held then
if not os.path.exists(f"{kdir}/lofcounts/old/data.parquet"):
    from varanno.somatic.knowledge import build_lof_counts
    build_lof_counts(kdir, "old", gm=gm, clinvar_parquet=old)
lofc = {r[0]: r[1:] for r in con.execute(
    f"SELECT gene,pathogenic_lof,reported_lof,pathogenic_all,lof_locations,single_exon FROM read_parquet('{kdir}/lofcounts/old/data.parquet')").fetchall()}
tab, by_csq, codes, wrong_benign, vus_called, points = Counter(), Counter(), Counter(), Counter(), Counter(), Counter()
vus_keep, vus_all = None, 0
if os.environ.get("VUS_SAMPLE"):
    vus_keep = set(duckdb.sql(f"SELECT chrom,pos,ref,alt FROM read_parquet('{os.environ['VUS_SAMPLE']}')").fetchall())
for r in rows:
    d = dict(zip(cols, r))
    vus_all += d["new_class"] == "VUS"
    if vus_keep is not None and d["new_class"] == "VUS" and (d["chrom"], d["pos"], d["ref"], d["alt"]) not in vus_keep:
        continue
    if len(d["ref"]) > 300 or len(d["alt"]) > 300:
        continue
    c = gm.annotate(d["chrom"], d["pos"], d["ref"], d["alt"])
    row = {f"csq_{k}": v for k, v in c.to_dict().items()}
    row |= {k: d[k] for k in ("chrom", "pos", "ref", "alt")}
    row |= {"alphamissense_am_pathogenicity": d["am_pathogenicity"], "gnomad_af_grpmax": d.get("af_grpmax"), "gnomad_af": d.get("af"),
            "openspliceai_ds_max": d.get("ds_max"), "clingen_hi_score": hi.get(c.gene), "gencc_best_classification": gc.get(c.gene),
            "gnomad_constraint_mis_z": d.get("mis_z") if c.gene == d.get("gene") else None}
    if "gnomad" in p:
        # the filtering frequency BA1 reads, and gnomAD's own verdict on the site
        row |= {"gnomad_faf95_max": d.get("faf95_max"), "gnomad_grpmax": d.get("grpmax"), "gnomad_filter": d.get("gnomad_filter")}
    n = lofc.get(c.gene, (0, 0, 0, 0, False))
    row |= dict(zip(("lofcounts_pathogenic_lof", "lofcounts_reported_lof", "lofcounts_pathogenic_all", "lofcounts_lof_locations", "lofcounts_single_exon"), n))
    res = classify(row, R, have_frequency_data="gnomad" in p, known=known)
    call = {"pathogenic": "P", "likely_pathogenic": "P", "benign": "B", "likely_benign": "B"}.get(res.classification, "VUS")
    tab[(d["new_class"], call)] += 1
    if call == "VUS":
        points[(d["new_class"], res.points)] += 1
    kind = "loss of function" if c.lof_type else c.consequence if c.consequence in ("missense", "synonymous", "intron", "splice_region", "utr") else "other"
    by_csq[(kind, d["new_class"], call)] += 1
    for e in res.evidence:
        codes[(d["new_class"], e.code)] += 1
    if d["new_class"] == "VUS" and call != "VUS":
        vus_called[(call, kind, "+".join(sorted(e.code for e in res.evidence if e.points)))] += 1
    if d["new_class"] == "P" and call == "B":
        wrong_benign[(kind, "+".join(sorted(e.code for e in res.evidence)))] += 1
g = lambda a, b: tab.get((a, b), 0)
P, B = sum(g("P", x) for x in ("P", "B", "VUS")), sum(g("B", x) for x in ("P", "B", "VUS"))
out = {
    "truth_set": summary, "scored": P + B, "splice_scores": sp, "chromosomes": chroms or "all", "pathogenic": P, "benign": B,
    "pathogenic_called_pathogenic": g("P", "P"), "pathogenic_left_uncertain": g("P", "VUS"), "pathogenic_called_benign": g("P", "B"),
    "benign_called_benign": g("B", "B"), "benign_left_uncertain": g("B", "VUS"), "benign_called_pathogenic": g("B", "P"),
    "sensitivity": round(g("P", "P") / P, 4) if P else None, "specificity": round(g("B", "B") / B, 4) if B else None,
    "serious_discordance": round((g("P", "B") + g("B", "P")) / (P + B), 5) if P + B else None,
    "precision_of_pathogenic_calls": round(g("P", "P") / (g("P", "P") + g("B", "P")), 4) if g("P", "P") + g("B", "P") else None,
    "precision_of_benign_calls": round(g("B", "B") / (g("B", "B") + g("P", "B")), 4) if g("B", "B") + g("P", "B") else None,
}
if with_vus:
    V = sum(g("VUS", x) for x in ("P", "B", "VUS"))
    w = vus_all / V if V else 0            # each scored uncertain variant stands for this many (1 unless a sample was scored)
    vp, vb = g("VUS", "P") * w, g("VUS", "B") * w
    out["uncertain_in_clinvar"] = {
        "in_hold_out": vus_all, "scored": V, "called_pathogenic": g("VUS", "P"), "called_benign": g("VUS", "B"), "left_uncertain": g("VUS", "VUS"),
        "share_called_pathogenic": round(g("VUS", "P") / V, 4) if V else None, "share_called_benign": round(g("VUS", "B") / V, 4) if V else None,
        # of all our calls on hold-out variants, the share a laboratory made too; the scored sample is scaled up to the whole set
        "pathogenic_calls_confirmed_counting_uncertain": round(g("P", "P") / (g("P", "P") + g("B", "P") + vp), 4) if g("P", "P") + g("B", "P") + vp else None,
        "benign_calls_confirmed_counting_uncertain": round(g("B", "B") / (g("B", "B") + g("P", "B") + vb), 4) if g("B", "B") + g("P", "B") + vb else None,
    }
print(json.dumps(out, indent=2))
# What further evidence of a given strength would change: variants left
# uncertain that would reach likely pathogenic (6 points) with +1, +2, +4.
print("uncertain variants that would become likely pathogenic with added evidence (points added: pathogenic, benign):")
for add in (1, 2, 3, 4):
    print("  ", f"+{add}", sum(v for (t, pt), v in points.items() if t == "P" and pt + add >= 6), sum(v for (t, pt), v in points.items() if t == "B" and pt + add >= 6))
print("by consequence (kind, truth, call):")
for k, v in sorted(by_csq.items()):
    print("  ", k, v)
print("pathogenic called benign, by consequence and evidence:")
for k, v in sorted(wrong_benign.items()):
    print("  ", k, v)
if vus_called:
    print("uncertain in ClinVar, called by us (call, consequence, evidence), 40 most common:")
    for k, v in vus_called.most_common(40):
        print("  ", k, v)
print("evidence codes by truth class:")
for k, v in sorted(codes.items()):
    print("  ", k, v)
