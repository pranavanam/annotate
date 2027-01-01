"""What gnomAD alone gets wrong about rarity in an Indian patient's exome.

Usage: python benchmarks/indian_exome_burden.py BUNDLES [chroms|all]

The hold-out (indian_frequencies.py) asks whether GenomeIndia changes the
class of variants ClinVar newly classified; those are mostly too rare to be
in 9,768 genomes. This script asks the question a laboratory meets daily:
of the variants an Indian patient actually carries in coding sequence, how
many does gnomAD call rare (so the engine gives the rarity point PM2, and a
reviewer has to look) although they are not rare in India?

No patient file is needed. For every variant, the chance that one person
carries it is 1 - (1 - AF)^2 with GenomeIndia's frequency, so the sum over a
set of variants is the number of them an average Indian carries.

Also listed: variants ClinVar holds as pathogenic that are frequent in
GenomeIndia (what a frequency rule must not push to benign), and ClinVar
uncertain variants that are common in India only.

Coding sequence is the MANE Select coding exons with 2 bases either side.
Chromosomes 1 to 22 (GenomeIndia has no others).
"""
import json
import sys
from collections import Counter, defaultdict

import duckdb

from varanno.bundle import find_bundles
from varanno.consequence import GeneModels
from varanno.germline.engine import load_rules

root = sys.argv[1]
want = sys.argv[2].split(",") if len(sys.argv) > 2 and sys.argv[2] != "all" else None
p = {b["source"]: b["path"] for b in find_bundles(root)}
R = load_rules()
PM2, BA1 = R["frequency"]["pm2_max_af"], R["frequency"]["ba1_min_af"]
con = duckdb.connect()
con.execute("SET threads = 3")
gi_c = {r[0] for r in con.execute(f"SELECT DISTINCT chrom FROM read_parquet('{p['genomeindia']}')").fetchall()}
gn_c = {r[0] for r in con.execute(f"SELECT DISTINCT chrom FROM read_parquet('{p['gnomad']}')").fetchall()}
chroms = sorted(gi_c & gn_c & (set(want) if want else gi_c), key=lambda c: int(c))
inlist = ",".join(f"'{c}'" for c in chroms)

# coding exons of MANE Select, 2 bases either side, one row per exon
con.execute(f"""CREATE TABLE exons AS SELECT chrom, gene, unnest(cds_starts) - 2 AS s, unnest(cds_ends) + 2 AS e
                FROM read_parquet('{p['ensembl']}') WHERE chrom IN ({inlist})""")
con.execute(f"""CREATE TABLE gi AS SELECT DISTINCT i.chrom, i.pos, i.ref, i.alt, i.af AS gi_af FROM read_parquet('{p['genomeindia']}') i
                JOIN exons x ON i.chrom = x.chrom AND i.pos BETWEEN x.s AND x.e WHERE i.chrom IN ({inlist})""")
jt = "gnomad_joint" in p
if jt:
    jc = {r[0] for r in con.execute(f"SELECT DISTINCT chrom FROM read_parquet('{p['gnomad_joint']}')").fetchall()}
    con.execute("DELETE FROM gi WHERE chrom NOT IN (" + ",".join(f"'{c}'" for c in jc) + ")")
    chroms = [c for c in chroms if c in jc]
con.execute(f"""CREATE TABLE v AS SELECT gi.*, g.chrom IS NOT NULL AS in_gnomad, g.filter, coalesce(g.af_grpmax, g.af) AS gn_max, g.af_sas, g.an_sas, g.an,
                {"j.af_max" if jt else "NULL::FLOAT"} AS joint_max, {"j.data" if jt else "NULL::VARCHAR"} AS joint_data
                FROM gi LEFT JOIN read_parquet('{p['gnomad']}') g USING (chrom, pos, ref, alt)"""
            + (f" LEFT JOIN read_parquet('{p['gnomad_joint']}') j USING (chrom, pos, ref, alt)" if jt else ""))
CARRY = "sum(1 - (1 - gi_af) * (1 - gi_af))"
PASS = "(filter IS NULL OR filter IN ('PASS', '.', ''))"
# What the engine concludes from the gnomAD exomes alone, and with gnomAD's
# exomes and genomes together added (the highest of the two counts; at a site
# the exomes failed, the joint data alone).
RARE = f"(({PASS} AND (NOT in_gnomad OR gn_max <= {PM2})))"
BEST = f"greatest(CASE WHEN {PASS} THEN coalesce(gn_max, 0) ELSE 0 END, coalesce(joint_max, 0))"
KNOWN = f"({PASS} OR joint_max IS NOT NULL)"            # some gnomAD data speaks for the site
RARE2 = f"({KNOWN} AND {BEST} <= {PM2})"
groups = {
    "all coding variants in GenomeIndia": "true",
    "EXOMES ONLY: gnomAD gives the rarity point (absent, or at most 0.01%)": RARE,
    "EXOMES ONLY ... of those, GenomeIndia above 0.01% (rarity point wrongly given)": f"{RARE} AND gi_af > {PM2}",
    "EXOMES ONLY ... of those, GenomeIndia 0.1% or more": f"{RARE} AND gi_af >= 0.001",
    "EXOMES ONLY ... of those, GenomeIndia 1% or more": f"{RARE} AND gi_af >= 0.01",
    "EXOMES ONLY: site failed in gnomAD (no frequency evidence either way)": f"NOT {PASS}",
    "EXOMES ONLY: under 5% or no evidence in gnomAD, GenomeIndia 5% or more (benign by frequency missed)": f"(NOT {PASS} OR NOT in_gnomad OR gn_max < {BA1}) AND gi_af >= {BA1}",
    "EXOMES ONLY: 5% or more in gnomAD (benign by frequency)": f"{PASS} AND gn_max >= {BA1}",
    "WITH GENOMES: gnomAD gives the rarity point": RARE2,
    "WITH GENOMES ... of those, GenomeIndia above 0.01% (rarity point wrongly given)": f"{RARE2} AND gi_af > {PM2}",
    "WITH GENOMES ... of those, GenomeIndia 0.1% or more": f"{RARE2} AND gi_af >= 0.001",
    "WITH GENOMES ... of those, GenomeIndia 1% or more": f"{RARE2} AND gi_af >= 0.01",
    "WITH GENOMES: site failed in both (no frequency evidence either way)": f"NOT {KNOWN}",
    "WITH GENOMES: under 5% or no evidence in gnomAD, GenomeIndia 5% or more (benign by frequency missed)": f"(NOT {KNOWN} OR {BEST} < {BA1}) AND gi_af >= {BA1}",
    "WITH GENOMES: 5% or more in gnomAD (benign by frequency)": f"{BEST} >= {BA1}",
}
out = {"chromosomes": chroms, "gnomad_joint_loaded": jt, "rules_version": str(R.get("version")), "pm2_max_af": PM2, "ba1_min_af": BA1, "sets": {}}
for name, cond in groups.items():
    n, carried = con.execute(f"SELECT count(*), {CARRY} FROM v WHERE {cond}").fetchone()
    out["sets"][name] = {"variants": n, "carried_by_an_average_indian": round(carried or 0.0, 1)}

# consequences for the wrongly-rare set: which of them a reviewer would have to read
gm = GeneModels.load(p["ensembl"])
gc = dict(con.execute(f"SELECT gene, best_classification FROM read_parquet('{p['gencc']}')").fetchall())
rows = con.execute(f"SELECT chrom, pos, ref, alt, gi_af, {BEST}, af_sas, an_sas, in_gnomad FROM v WHERE {RARE2} AND gi_af > {PM2}").fetchall()
kinds, disease = defaultdict(lambda: [0, 0.0]), defaultdict(lambda: [0, 0.0])
top = []
for chrom, pos, ref, alt, gi_af, gn_max, af_sas, an_sas, in_gnomad in rows:
    if len(ref) > 300 or len(alt) > 300:
        continue
    c = gm.annotate(chrom, pos, ref, alt)
    kind = "loss of function" if c.lof_type else c.consequence if c.consequence in ("missense", "synonymous", "splice_region", "inframe_deletion", "inframe_insertion") else "other"
    carry = 1 - (1 - gi_af) ** 2
    kinds[kind][0] += 1; kinds[kind][1] += carry
    if kind in ("loss of function", "missense", "inframe_deletion", "inframe_insertion") and gc.get(c.gene) in ("Definitive", "Strong", "Moderate"):
        disease[kind][0] += 1; disease[kind][1] += carry
        top.append((gi_af, f"{chrom}:{pos}:{ref}>{alt}", c.gene, c.hgvs_c, c.hgvs_p, kind, gn_max, af_sas, an_sas))
out["WITH GENOMES: rarity point wrongly given, by consequence"] = {k: {"variants": v[0], "carried_by_an_average_indian": round(v[1], 2)} for k, v in sorted(kinds.items())}
out["... protein-changing, in genes with an established disease (GenCC definitive, strong or moderate)"] = \
    {k: {"variants": v[0], "carried_by_an_average_indian": round(v[1], 2)} for k, v in sorted(disease.items())}
out["... total"] = {"variants": sum(v[0] for v in disease.values()), "carried_by_an_average_indian": round(sum(v[1] for v in disease.values()), 2)}

# ClinVar against GenomeIndia, whole genome (not only coding)
inlist = ",".join(f"'{c}'" for c in chroms)
con.execute(f"""CREATE TABLE cv AS SELECT c.chrom, c.pos, c.ref, c.alt, c.gene, c.clnsig, c.stars, c.hgvs_g, c.variation_id, i.af AS gi_af,
                greatest(CASE WHEN g.filter IS NULL OR g.filter IN ('PASS', '.', '') THEN coalesce(g.af_grpmax, g.af, 0) ELSE 0 END,
                         {"coalesce(j.af_max, 0)" if jt else "0"}) AS gn_max,
                (g.filter IS NULL OR g.filter IN ('PASS', '.', '')) AS ok FROM read_parquet('{p['clinvar']}') c
                JOIN read_parquet('{p['genomeindia']}') i USING (chrom, pos, ref, alt)
                LEFT JOIN read_parquet('{p['gnomad']}') g USING (chrom, pos, ref, alt)"""
            + (f" LEFT JOIN read_parquet('{p['gnomad_joint']}') j USING (chrom, pos, ref, alt)" if jt else "")
            + f" WHERE c.chrom IN ({inlist}) AND c.stars >= 1")
PATH = "(clnsig ILIKE 'Pathogenic%' OR clnsig ILIKE 'Likely_pathogenic%') AND clnsig NOT ILIKE '%Conflicting%'"
VUS = "clnsig ILIKE 'Uncertain%'"
out["clinvar (one star or more) against GenomeIndia"] = {
    "pathogenic or likely pathogenic, found in GenomeIndia": con.execute(f"SELECT count(*) FROM cv WHERE {PATH}").fetchone()[0],
    "... at 5% or more (BA1 would call these benign)": con.execute(f"SELECT count(*) FROM cv WHERE {PATH} AND gi_af >= {BA1}").fetchone()[0],
    "... at 1% or more": con.execute(f"SELECT count(*) FROM cv WHERE {PATH} AND gi_af >= 0.01").fetchone()[0],
    "... at 0.1% or more": con.execute(f"SELECT count(*) FROM cv WHERE {PATH} AND gi_af >= 0.001").fetchone()[0],
    "uncertain, found in GenomeIndia": con.execute(f"SELECT count(*) FROM cv WHERE {VUS}").fetchone()[0],
    "uncertain, 5% or more in GenomeIndia and under 5% or absent in gnomAD, genomes included (benign by frequency only with GenomeIndia)":
        con.execute(f"SELECT count(*) FROM cv WHERE {VUS} AND gi_af >= {BA1} AND gn_max < {BA1}").fetchone()[0],
    "uncertain, 1% or more in GenomeIndia and under 0.1% or absent in gnomAD, genomes included":
        con.execute(f"SELECT count(*) FROM cv WHERE {VUS} AND gi_af >= 0.01 AND gn_max < 0.001").fetchone()[0],
}
print(json.dumps(out, indent=2))
print("pathogenic in ClinVar, 0.5% or more in GenomeIndia (variant, gene, ClinVar class, stars, GenomeIndia, gnomAD maximum):")
for r in con.execute(f"SELECT chrom||':'||pos||':'||ref||'>'||alt, gene, clnsig, stars, round(gi_af, 4), gn_max, variation_id FROM cv WHERE {PATH} AND gi_af >= 0.005 ORDER BY gi_af DESC LIMIT 60").fetchall():
    print("  ", r)
print("rarity point wrongly given, protein-changing, disease genes, most frequent in GenomeIndia first:")
print("   (GenomeIndia, variant, gene, coding change, protein change, kind, gnomAD maximum, gnomAD South Asian, South Asian alleles examined)")
for t in sorted(top, reverse=True)[:40]:
    print("  ", t)
