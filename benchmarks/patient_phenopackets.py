"""What patient-level evidence changes, measured on real cases and on the hold-out.

Usage: python benchmarks/patient_phenopackets.py BUNDLES all_phenopackets.zip OLD_CLINVAR.parquet [commercial|research]

Part A, published cases (Phenopacket Store, Danis et al. 2025). Each case
gives HPO terms, the causal variant or variants and their zygosity. The
variants are classified first without and then with the case's phenotype
and zygosity, as a single patient with no relatives sequenced. Controls:
the same variants with the phenotype of a patient whose disease gene is a
different one, which must not earn phenotype evidence.

Part B, temporal hold-out. Variants ClinVar newly classified (see
germline_holdout.py) that lie in a gene with published cases are each given
to a patient with that gene's disease: the HPO terms of one published case
of the gene. This is the hardest test of the phenotype criterion, because a
benign variant in the right gene of a patient with the right phenotype is
exactly where PP4 can mislead. Newly pathogenic variants show the gain,
newly benign ones the cost.

Kept honest the same way as phenotype_phenopackets.py: only genes of the
held-out half are scored (the calibration table was fitted on the other
half), and the phenotype model scoring a case never saw any case from the
same publication. Known-missense evidence (PS1, PM5, PM1) reads the OLD
ClinVar release. In part A the second variant of a pair takes its class
from the engine alone ("computed") or from ClinVar at two stars or more
("with ClinVar", what a production run does); the ClinVar entry can rest on
the very publication the case comes from, so "computed" is the clean figure.

No parents are available in either part, so de novo, phase from parents
and segregation are not exercised here; tests/test_patient.py covers their
logic, and the points table at the end of germline_holdout.py shows what
any added evidence of a given strength would change.
"""
import copy
import hashlib
import json
import os
import sys
import tempfile
from collections import Counter, defaultdict

import pyarrow.parquet as pq

from varanno.annotate import annotate
from varanno.benchmark import temporal
from varanno.bundle import find_bundles, frequency_chromosomes
from varanno.case import Case
from varanno.consequence import GeneModels
from varanno.germline.engine import KnownMissense, classify, conclude, load_rules
from varanno.germline.patient import patient_evidence
from varanno.ingest.phenotype import read_phenopackets
from varanno.somatic.knowledge import build_pathogenic_aa

sys.path.insert(0, os.path.dirname(__file__))
from phenotype_phenopackets import build_models, fold, half  # noqa: E402

GROUP = {"pathogenic": "P", "likely_pathogenic": "P", "benign": "B", "likely_benign": "B"}
STATE = {"heterozygous": "het", "homozygous": "hom", "hemizygous": "hemi"}


def h(text: str) -> int:
    return int.from_bytes(hashlib.sha256(text.encode()).digest()[:4], "big")


def annotate_keys(keys, root, profile):
    """Annotated rows for variant keys, through the product's own annotate step."""
    d = tempfile.mkdtemp()
    order = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24, "MT": 25}
    with open(f"{d}/in.vcf", "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p, r, a in sorted(keys, key=lambda k: (order.get(k[0], 99), k[1])):
            f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n")
    annotate(f"{d}/in.vcf", root, f"{d}/out.parquet", profile)
    return {(r["chrom"], r["pos"], r["ref"], r["alt"]): r for r in pq.read_table(f"{d}/out.parquet").to_pylist()}


def main():
    root, zpath, old = sys.argv[1], sys.argv[2], sys.argv[3]
    profile = sys.argv[4] if len(sys.argv) > 4 else "commercial"
    rules = load_rules()
    loose = copy.deepcopy(rules)
    rules_computed = copy.deepcopy(rules)
    rules_computed["patient"]["partner_known_min_stars"] = 99
    p = {b["source"]: b["path"] for b in find_bundles(root)}
    covered = frequency_chromosomes(root)
    gm = GeneModels.load(p["ensembl"])
    kdir = old + ".known"     # built once and kept beside the old release
    if not os.path.exists(f"{kdir}/pathogenic_aa/old/data.parquet"):
        os.makedirs(f"{kdir}/genemodels", exist_ok=True)
        if not os.path.exists(f"{kdir}/genemodels/v"):
            os.symlink(os.path.dirname(p["ensembl"]), f"{kdir}/genemodels/v")
        build_pathogenic_aa(kdir, "old", gm=gm, clinvar_parquet=old)
    known = KnownMissense.load(f"{kdir}/pathogenic_aa/old/data.parquet")

    cases, release = read_phenopackets(zpath)
    models = build_models(root, profile, cases)
    test = [c for c in cases if half(c["gene"]) == 1]

    def base_of(row):
        return classify(row, rules, have_frequency_data=covered is not None and row["chrom"] in covered, known=known)

    def with_patient(rows, base, hpo, excluded, sex, model, r=rules):
        case = Case(sex=sex, hpo=list(hpo), excluded_hpo=list(excluded))
        pe = patient_evidence(rows, base, case, None, r, model)
        return [conclude(b.evidence + e, r) if e else b for b, e in zip(base, pe.evidence)], pe

    # ---------------------------------------------------------------- part A
    from varanno.normalize import normalize
    norm = lambda v: normalize(str(v["chrom"]).replace("chr", ""), v["pos"], v["ref"], v["alt"])
    usable = []
    for c in test:
        vs = [v for v in c["variants"] if v.get("ref") and v.get("alt") and len(v["ref"]) <= 300 and len(v["alt"]) <= 300
              and set(v["ref"] + v["alt"]) <= set("ACGT") and STATE.get(v["state"])]
        if vs and len(vs) == len(c["variants"]):
            usable.append((c, vs))
    ann = annotate_keys({norm(v) for _, vs in usable for v in vs}, root, profile)
    by_gene = defaultdict(list)
    for c in test:
        by_gene[c["gene"]].append(c)
    genes = sorted(by_gene)
    A = {k: Counter() for k in ("computed", "with_clinvar", "mismatched_phenotype")}
    codes = Counter()
    skipped = Counter()
    for c, vs in usable:
        rows = []
        for v in vs:
            r = dict(ann[norm(v)])
            r["sample_gt"] = STATE[v["state"]]
            rows.append(r)
        if any(r["chrom"] not in (covered or ()) for r in rows):
            skipped["chromosome without frequency data"] += 1
            continue
        if any(r.get("csq_gene") != c["gene"] for r in rows):
            skipped["variant not placed in the case's gene"] += 1
            continue
        sex = {"MALE": "male", "FEMALE": "female"}.get(c.get("sex"))
        base = [base_of(r) for r in rows]
        model = models[fold(c["publication"])]
        other = by_gene[genes[(genes.index(c["gene"]) + 1 + h(c["id"]) % (len(genes) - 1)) % len(genes)]]
        other = other[h(c["id"] + "x") % len(other)]
        for name, r_, hpo, exc in (("computed", rules_computed, c["observed"], c["excluded"]), ("with_clinvar", rules, c["observed"], c["excluded"]),
                                  ("mismatched_phenotype", rules_computed, other["observed"], other["excluded"])):
            final, pe = with_patient(rows, base, hpo, exc, sex, model, r_)
            for b, f_, ev in zip(base, final, pe.evidence):
                A[name][(GROUP.get(b.classification, "VUS"), GROUP.get(f_.classification, "VUS"))] += 1
                for e in ev:
                    codes[(name, e.code)] += 1
    outA = {"cases_in_held_out_genes": len(test), "cases_with_usable_variants": len(usable), "cases_skipped": dict(skipped)}
    for name, t in A.items():
        n = sum(t.values())
        vus = sum(v for (b, _), v in t.items() if b == "VUS")
        outA[name] = {
            "causal_variants": n,
            "pathogenic_before": sum(v for (b, _), v in t.items() if b == "P"), "pathogenic_after": sum(v for (_, f_), v in t.items() if f_ == "P"),
            "uncertain_before": vus, "uncertain_made_pathogenic": t.get(("VUS", "P"), 0),
            "share_of_uncertain_resolved": round(t.get(("VUS", "P"), 0) / vus, 4) if vus else None,
            "benign_before": sum(v for (b, _), v in t.items() if b == "B"), "benign_after": sum(v for (_, f_), v in t.items() if f_ == "B"),
            "evidence_items": {k[1]: v for k, v in sorted(codes.items()) if k[0] == name},
        }
    print(json.dumps({"part_A_published_cases": outA, "phenopacket_store": release, "profile": profile,
                      "frequency_chromosomes": sorted(covered) if covered else None}, indent=2))

    # ---------------------------------------------------------------- part B
    truth = tempfile.mktemp(suffix=".parquet")
    temporal.build(old, p["clinvar"], truth, min_stars=1)
    tr = [r for r in pq.read_table(truth).to_pylist() if r["chrom"] in (covered or ()) and len(r["ref"]) <= 300 and len(r["alt"]) <= 300]
    ann = annotate_keys({(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in tr}, root, profile)
    B = {k: Counter() for k in ("heterozygous", "homozygous")}
    codesB = Counter()
    n_genes = set()
    for t in tr:
        row = ann.get((t["chrom"], t["pos"], t["ref"], t["alt"]))
        if row is None or row.get("csq_gene") not in by_gene:
            continue
        n_genes.add(row["csq_gene"])
        pool = by_gene[row["csq_gene"]]
        c = pool[h(f"{t['chrom']}:{t['pos']}:{t['ref']}:{t['alt']}") % len(pool)]
        model = models[fold(c["publication"])]
        base = base_of(row)
        for name, gt in (("heterozygous", "het"), ("homozygous", "hom")):
            r = dict(row)
            r["sample_gt"] = gt
            final, pe = with_patient([r], [base], c["observed"], c["excluded"], None, model, rules)
            B[name][(t["new_class"], GROUP.get(base.classification, "VUS"), GROUP.get(final[0].classification, "VUS"))] += 1
            for e in pe.evidence[0]:
                codesB[(name, t["new_class"], e.code)] += 1
    outB = {"genes": len(n_genes)}
    for name, t in B.items():
        g = lambda truth_, b, f_: sum(v for (tt, bb, ff), v in t.items() if tt == truth_ and (b is None or bb == b) and (f_ is None or ff == f_))
        outB[name] = {
            "pathogenic": g("P", None, None), "pathogenic_called_before": g("P", "P", None), "pathogenic_called_after": g("P", None, "P"),
            "pathogenic_uncertain_before": g("P", "VUS", None), "pathogenic_uncertain_resolved": g("P", "VUS", "P"),
            "benign": g("B", None, None), "benign_called_pathogenic_before": g("B", "P", None), "benign_called_pathogenic_after": g("B", None, "P"),
            "benign_called_benign_before": g("B", "B", None), "benign_called_benign_after": g("B", None, "B"),
            "precision_of_pathogenic_calls_before": round(g("P", "P", None) / max(1, g("P", "P", None) + g("B", "P", None)), 4),
            "precision_of_pathogenic_calls_after": round(g("P", None, "P") / max(1, g("P", None, "P") + g("B", None, "P")), 4),
            "evidence_items_pathogenic": {k[2]: v for k, v in sorted(codesB.items()) if k[:2] == (name, "P")},
            "evidence_items_benign": {k[2]: v for k, v in sorted(codesB.items()) if k[:2] == (name, "B")},
        }
    print(json.dumps({"part_B_hold_out_with_the_gene_s_phenotype": outB}, indent=2))


if __name__ == "__main__":
    main()
