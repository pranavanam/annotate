"""What Indian population frequencies change on the germline hold-out.

Usage: python benchmarks/indian_frequencies.py BUNDLES OLD_CLINVAR.parquet [min_stars] [chroms|all]

Same truth set and inputs as germline_holdout.py. Every variant is classified
three times: with the gnomAD exomes alone (the engine before this work), with
gnomAD's exomes and genomes together added (the commercial profile now), and
with the GenomeIndia frequency added as well (the research profile). The
script reports every variant whose class changes, and whether ClinVar's
later classification agrees with the change. Only chromosomes loaded in all
of the sources are scored.

The point of the measure: more population data should move benign variants
out of "uncertain" (BA1) and take the rarity point (PM2) away from variants
that are in fact seen in Indians, without pushing disease variants to benign.
"""
import json
import os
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
min_stars = int(sys.argv[3]) if len(sys.argv) > 3 else 1
chroms = sys.argv[4].split(",") if len(sys.argv) > 4 and sys.argv[4] != "all" else None
p = {b["source"]: b["path"] for b in find_bundles(root)}
truth = tempfile.mktemp(suffix=".parquet")
summary = temporal.build(old, p["clinvar"], truth, min_stars=min_stars, new_classes=("P", "B", "VUS"))
con = duckdb.connect()
gi_chroms = {r[0] for r in con.execute(f"SELECT DISTINCT chrom FROM read_parquet('{p['genomeindia']}')").fetchall()}
gn_chroms = {r[0] for r in con.execute(f"SELECT DISTINCT chrom FROM read_parquet('{p['gnomad']}')").fetchall()}
jt = "gnomad_joint" in p
if jt:
    gn_chroms &= {r[0] for r in con.execute(f"SELECT DISTINCT chrom FROM read_parquet('{p['gnomad_joint']}')").fetchall()}
both = sorted((gi_chroms & gn_chroms) if not chroms else (gi_chroms & gn_chroms & set(chroms)))
where = " WHERE t.chrom IN (" + ",".join(f"'{c}'" for c in both) + ")"
sp, cs = "openspliceai" in p, "gnomad_constraint" in p
rows = con.execute(
    "SELECT t.chrom,t.pos,t.ref,t.alt,t.gene,t.new_class, am.am_pathogenicity, g.af_grpmax, g.af, g.af_sas, g.an_sas, g.filter, "
    "g.chrom IS NOT NULL AS in_gnomad, i.af AS gi_af" + (", j.af_max AS joint_af, j.data AS joint_data" if jt else "")
    + (", s.ds_max" if sp else "") + (", k.mis_z" if cs else "")
    + f" FROM read_parquet('{truth}') t LEFT JOIN read_parquet('{p['alphamissense']}') am USING (chrom,pos,ref,alt)"
    f" LEFT JOIN read_parquet('{p['gnomad']}') g USING (chrom,pos,ref,alt)"
    f" LEFT JOIN read_parquet('{p['genomeindia']}') i USING (chrom,pos,ref,alt)"
    + (f" LEFT JOIN read_parquet('{p['gnomad_joint']}') j USING (chrom,pos,ref,alt)" if jt else "")
    + (f" LEFT JOIN read_parquet('{p['openspliceai']}') s USING (chrom,pos,ref,alt)" if sp else "")
    + (f" LEFT JOIN read_parquet('{p['gnomad_constraint']}') k ON k.gene = t.gene" if cs else "") + where).fetchall()
cols = [d[0] for d in con.description]
gm = GeneModels.load(p["ensembl"])
hi = dict(con.execute(f"SELECT gene,hi_score FROM read_parquet('{p['clingen']}')").fetchall())
gc = dict(con.execute(f"SELECT gene,best_classification FROM read_parquet('{p['gencc']}')").fetchall())
R = load_rules()
kdir = old + ".known"
if not os.path.exists(f"{kdir}/pathogenic_aa/old/data.parquet"):
    os.makedirs(f"{kdir}/genemodels", exist_ok=True)
    if not os.path.exists(f"{kdir}/genemodels/v"):
        os.symlink(os.path.dirname(p["ensembl"]), f"{kdir}/genemodels/v")
    build_pathogenic_aa(kdir, "old", gm=gm, clinvar_parquet=old)
known = KnownMissense.load(f"{kdir}/pathogenic_aa/old/data.parquet")

CALL = {"pathogenic": "P", "likely_pathogenic": "P", "benign": "B", "likely_benign": "B"}
SETUPS = ("exomes_only", "with_genomes", "with_genomes_and_genomeindia")
tab = {k: Counter() for k in SETUPS}
moves = {"adding gnomAD genomes": Counter(), "adding GenomeIndia on top": Counter()}
seen, examples = Counter(), []
for r in rows:
    d = dict(zip(cols, r))
    if len(d["ref"]) > 300 or len(d["alt"]) > 300:
        continue
    c = gm.annotate(d["chrom"], d["pos"], d["ref"], d["alt"])
    row = {f"csq_{k}": v for k, v in c.to_dict().items()}
    row |= {k: d[k] for k in ("chrom", "pos", "ref", "alt")}
    row |= {"alphamissense_am_pathogenicity": d["am_pathogenicity"], "gnomad_af_grpmax": d["af_grpmax"], "gnomad_af": d["af"], "gnomad_filter": d["filter"],
            "openspliceai_ds_max": d.get("ds_max"), "clingen_hi_score": hi.get(c.gene), "gencc_best_classification": gc.get(c.gene),
            "gnomad_constraint_mis_z": d.get("mis_z") if c.gene == d.get("gene") else None}
    res = [classify(row, R, have_frequency_data=True, known=known),
           classify(row | {"gnomad_joint_af_max": d.get("joint_af")}, R, have_frequency_data=True, known=known),
           classify(row | {"gnomad_joint_af_max": d.get("joint_af"), "genomeindia_af": d["gi_af"]}, R, have_frequency_data=True, known=known)]
    calls = [CALL.get(x.classification, "VUS") for x in res]
    t = d["new_class"]
    for k, call in zip(SETUPS, calls):
        tab[k][(t, call)] += 1
    gi, gn = d["gi_af"], d["af_grpmax"] if d["af_grpmax"] is not None else d["af"]
    # where the sources stand for this variant
    seen[(t, "in GenomeIndia" if gi is not None else "not in GenomeIndia", "in gnomAD exomes" if d["in_gnomad"] else "not in gnomAD exomes")] += 1
    if gi is not None and gi >= 0.05 and (gn is None or gn < 0.05):
        seen[(t, "5% or more in GenomeIndia, under 5% or absent in gnomAD exomes")] += 1
    pm2 = [any(e.code == "PM2_Supporting" for e in x.evidence) for x in res]
    if pm2[0] and not pm2[1]:
        seen[(t, "rarity point (PM2) taken away by gnomAD genomes")] += 1
    if pm2[1] and not pm2[2]:
        seen[(t, "rarity point (PM2) taken away by GenomeIndia, after genomes")] += 1
    for step, (a, b) in zip(moves, ((0, 1), (1, 2))):
        if calls[a] != calls[b]:
            moves[step][(t, calls[a], calls[b])] += 1
            if t == "P" or len(examples) < 400:
                examples.append({"step": step, "truth": t, "from": calls[a], "to": calls[b], "variant": f"{d['chrom']}:{d['pos']}:{d['ref']}>{d['alt']}",
                                 "gene": c.gene, "hgvs_c": c.hgvs_c, "consequence": c.consequence, "genomeindia_af": gi, "gnomad_exomes_max_af": gn,
                                 "gnomad_joint_max_af": d.get("joint_af"), "joint_counts_from": d.get("joint_data"), "gnomad_af_sas": d["af_sas"],
                                 "gnomad_an_sas": d["an_sas"], "gnomad_exomes_filter": d["filter"], "evidence_after": ",".join(e.code for e in res[b].evidence)})


def table(t):
    g = lambda x, y: t.get((x, y), 0)
    P, B, V = (sum(g(k, x) for x in ("P", "B", "VUS")) for k in ("P", "B", "VUS"))
    return {"pathogenic": P, "benign": B, "uncertain_in_clinvar": V,
            "pathogenic_called_pathogenic": g("P", "P"), "pathogenic_called_benign": g("P", "B"),
            "benign_called_benign": g("B", "B"), "benign_called_pathogenic": g("B", "P"),
            "uncertain_called_pathogenic": g("VUS", "P"), "uncertain_called_benign": g("VUS", "B"),
            "sensitivity": round(g("P", "P") / P, 4) if P else None, "benign_called": round(g("B", "B") / B, 4) if B else None,
            "precision_of_benign_calls": round(g("B", "B") / (g("B", "B") + g("P", "B")), 4) if g("B", "B") + g("P", "B") else None}


out = {"truth_set": summary, "min_stars": min_stars, "chromosomes": both, "rules_version": str(R.get("version")), "gnomad_joint_loaded": jt,
       **{k: table(tab[k]) for k in SETUPS},
       "class_changes (ClinVar class, before, after)": {step: {" ".join(k): v for k, v in sorted(m.items())} for step, m in moves.items()},
       "where_the_sources_stand": {" | ".join(k): v for k, v in sorted(seen.items())}}
print(json.dumps(out, indent=2))
print("pathogenic in ClinVar whose class changed:")
for e in examples:
    if e["truth"] == "P":
        print("  ", json.dumps(e))
print("other changed variants (first 40):")
for e in [e for e in examples if e["truth"] != "P"][:40]:
    print("  ", json.dumps(e))
