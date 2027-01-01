"""Phenotype matching measured on real published cases.

Usage: python benchmarks/phenotype_phenopackets.py BUNDLES all_phenopackets.zip [commercial|research] [tune|calibrate] [nocases]

Cases are the GA4GH phenopackets of Phenopacket Store (Danis et al. 2025,
HGG Advances 6:100371; BSD-3-Clause): individuals from published reports,
each with HPO terms and the gene found to be causal. The model is given only
the HPO terms a case lists as present and is scored on where the causal gene
lands among all annotated genes.

Two things keep the test honest.

1. The same archive is also a source of gene profiles (pheno_cases). A case
   is therefore never scored by a model that has seen it, or any other case
   from the same publication: publications are dealt into five folds, and
   each fold is scored by a model built without it. A gene whose cases all
   come from one publication is scored with no case profile at all, which is
   what a new patient with a newly described gene would meet.
2. Genes are split in two halves by a hash of the gene symbol. Parameters
   and the calibration table are chosen on the first half ("tune") and every
   number reported is from the second half.

Limits: published cases are better described than a routine test request;
every case here is a solved case; and in the research profile the
OMIM-numbered annotations were partly written from these same publications,
so research numbers are optimistic. "nocases" leaves the case profiles out,
to show what the disease annotations give alone.
"""
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import pyarrow.parquet as pq

from varanno.bundle import find_bundles
from varanno.ingest.phenotype import case_link_rows, read_phenopackets
from varanno.phenotype import CALIBRATION, Ontology, PhenotypeModel, calibrate

FOLDS = 5
EDGES = (0.0, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 1.0001)


def half(gene: str) -> int:
    return hashlib.sha256(gene.encode()).digest()[0] % 2


def fold(publication: str) -> int:
    return hashlib.sha256(publication.encode()).digest()[0] % FOLDS


def build_models(root, profile, cases, with_cases=True, params=None):
    onto, rows, used = None, [], []
    for b in find_bundles(root):
        if profile != "research" and b.get("commercial_use") != "yes":
            continue
        if b.get("key") == "ontology":
            onto = Ontology.load(b["path"], b.get("version", ""))
        elif b.get("key") == "phenotype" and b["source"] != "pheno_cases":
            rows += pq.read_table(b["path"]).to_pylist()
            used.append(b["source"])
    models = []
    for k in range(FOLDS):
        extra = case_link_rows([c for c in cases if fold(c["publication"]) != k]) if with_cases else []
        models.append(PhenotypeModel(onto, rows + extra, used + (["pheno_cases (other publications only)"] if with_cases else []), params, profile))
    return models


def evaluate(models, cases, use_excluded=False):
    """Per case: rank and share of the causal gene, and the share vector."""
    out = []
    for c in cases:
        m = models[fold(c["publication"])]
        i = m.gene_index.get(c["gene"])
        res = m.gene_scores(c["observed"], c["excluded"] if use_excluded else ()) if i is not None else None
        out.append(None if res is None else (int(res[1][i]), float(res[0][i]), res[0], i))
    return out


def summarise(cases, res):
    by_gene = defaultdict(list)
    for c, r in zip(cases, res):
        if r is not None:
            by_gene[c["gene"]].append(r)
    n = sum(len(v) for v in by_gene.values())
    s = {"cases_scored": n, "genes": len(by_gene)}
    for k in (1, 5, 10, 50):
        s[f"top{k}_per_case"] = round(sum(r[0] <= k for v in by_gene.values() for r in v) / n, 4) if n else None
        s[f"top{k}_per_gene"] = round(float(np.mean([np.mean([r[0] <= k for r in v]) for v in by_gene.values()])), 4) if n else None
    s["mean_log_share_per_gene"] = round(float(np.mean([np.mean([np.log(max(r[1], 1e-12)) for r in v]) for v in by_gene.values()])), 4) if n else None
    return s


def reliability(res, table=None, edges=EDGES):
    """Over every (case, gene) pair, by the share the model gave (after the
    calibration table, if one is passed): how often that gene was the causal
    one. For a calibrated model the two columns agree."""
    tot, hit, mean = np.zeros(len(edges)), np.zeros(len(edges)), np.zeros(len(edges))
    for r in res:
        if r is None:
            continue
        share = r[2] if table is None else calibrate(r[2], table)
        b = np.searchsorted(edges, share, side="right") - 1
        tot += np.bincount(b, minlength=len(edges))
        mean += np.bincount(b, weights=share, minlength=len(edges))
        hit[b[r[3]]] += 1
    return [{"from": edges[k], "to": round(min(edges[k + 1], 1.0), 3), "gene_case_pairs": int(tot[k]),
             "mean_estimate": round(mean[k] / tot[k], 4), "causal": int(hit[k]), "observed_rate": round(hit[k] / tot[k], 4)}
            for k in range(len(edges) - 1) if tot[k]]


def isotonic(rows):
    """Pool neighbouring bins until the observed rate never falls as the
    share rises; returns [[mean share, observed rate], ...]."""
    blocks = [[r["mean_estimate"] * r["gene_case_pairs"], r["causal"], r["gene_case_pairs"]] for r in rows]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][1] / blocks[i][2] > blocks[i + 1][1] / blocks[i + 1][2]:
            blocks[i] = [a + b for a, b in zip(blocks[i], blocks[i + 1])]
            del blocks[i + 1]
            i = max(i - 1, 0)
        else:
            i += 1
    return [[round(b[0] / b[2], 5), round(b[1] / b[2], 5)] for b in blocks]


def tiers(res, table, cuts=(0.191, 0.33, 0.48, 0.5, 0.83)):
    """How often the causal gene, and how many other genes per case, reach
    each calibrated share; and the same for plain rank cut-offs."""
    n = sum(r is not None for r in res)
    out = {"cases": n}
    for cut in cuts:
        t = o = 0
        for r in res:
            if r is None:
                continue
            p = calibrate(r[2], table)
            t += p[r[3]] >= cut
            o += int((p >= cut).sum()) - int(p[r[3]] >= cut)
        out[f"share>={cut}"] = {"causal_gene_reaches_it": round(t / n, 4), "other_genes_per_case": round(o / n, 4)}
    for frac in (0.01, 0.02, 0.05, 0.1):
        t = sum(r[0] <= max(1, int(frac * len(r[2]))) for r in res if r is not None)
        out[f"rank_in_top_{frac:.0%}_of_genes"] = {"causal_gene_reaches_it": round(t / n, 4), "other_genes_reach_it": frac}
    return out


def main():
    root, zpath = sys.argv[1], sys.argv[2]
    profile = sys.argv[3] if len(sys.argv) > 3 else "commercial"
    tune, with_cases = "tune" in sys.argv[4:], "nocases" not in sys.argv[4:]
    recalibrate = "calibrate" in sys.argv[4:]     # keep the packaged parameters, refit only the calibration table
    cases, release = read_phenopackets(zpath)
    models = build_models(root, profile, cases, with_cases)
    out = {"profile": profile, "sources": models[0].sources, "hpo_version": models[0].onto.version, "phenopacket_store": release,
           "model_genes": [len(m.genes) for m in models], "cases_with_one_causal_gene": len(cases),
           "genes_in_cases": len({c["gene"] for c in cases})}
    known = lambda c: c["gene"] in models[fold(c["publication"])].gene_index
    out["cases_whose_gene_has_no_profile"] = sum(not known(c) for c in cases)
    usable = [c for c in cases if known(c) and c["observed"]]
    train = [c for c in usable if half(c["gene"]) == 0]
    test = [c for c in usable if half(c["gene"]) == 1]
    table = CALIBRATION.get(profile)
    if tune:
        # at most 8 cases per gene, so that no gene dominates and the grid stays quick
        seen, sub = Counter(), []
        for c in sorted(train, key=lambda c: hashlib.sha256(c["id"].encode()).hexdigest()):
            if seen[c["gene"]] < 8:
                seen[c["gene"]] += 1
                sub.append(c)
        grid = []
        for u, rp in itertools.product((0.1, 0.4, 0.7, 1.0), (0.05, 0.1, 0.25, 0.5)):
            for m in models:
                m.params.update(unexplained_lr=u, relative_penalty=rp, temperature=1.0)
            s = summarise(sub, evaluate(models, sub))
            grid.append({"unexplained_lr": u, "relative_penalty": rp, "top1_per_gene": s["top1_per_gene"], "top10_per_gene": s["top10_per_gene"]})
        grid.sort(key=lambda g: (-g["top1_per_gene"], -g["top10_per_gene"]))
        best = grid[0]
        temps = []
        for t in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0):
            for m in models:
                m.params.update(unexplained_lr=best["unexplained_lr"], relative_penalty=best["relative_penalty"], temperature=t)
            temps.append({"temperature": t, "mean_log_share_per_gene": summarise(sub, evaluate(models, sub))["mean_log_share_per_gene"]})
        temps.sort(key=lambda g: -g["mean_log_share_per_gene"])
        for m in models:
            m.params["temperature"] = temps[0]["temperature"]
        table = isotonic(reliability(evaluate(models, train)))
        out["tuning"] = {"training_cases_for_the_grid": len(sub), "training_cases_for_calibration": len(train), "training_genes": len(seen),
                         "ranking_grid_best_5": grid[:5], "temperature_grid": temps,
                         "chosen": {k: models[0].params[k] for k in ("unexplained_lr", "relative_penalty", "temperature")},
                         "calibration_table": table}
    if recalibrate:
        table = isotonic(reliability(evaluate(models, train)))
        out["calibration_table_from_training_half"] = table
    out["parameters"] = dict(models[0].params)
    res = evaluate(models, test)
    out["held_out_half"] = summarise(test, res)
    out["held_out_half_reliability_raw_share"] = reliability(res)
    if table:
        out["held_out_half_reliability_calibrated"] = reliability(res, table)
        out["held_out_half_tiers"] = tiers(res, table)
    out["held_out_half_with_excluded_findings"] = summarise(test, evaluate(models, test, use_excluded=True))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
