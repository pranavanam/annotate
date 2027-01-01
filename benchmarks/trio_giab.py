"""Trio logic on real genotypes: the Genome in a Bottle Ashkenazi trio.

Usage: python benchmarks/trio_giab.py TRIO.vcf CHILD MOTHER FATHER [BENCH_DIR]

TRIO.vcf is a joint-called family VCF with read counts, here the exome of
HG002 (son), HG004 (mother) and HG003 (father) called together with GATK by
Oslo University Hospital and released by Genome in a Bottle (GRCh37). The
family is healthy and carries no disease answer, so nothing here measures a
classification. It measures the three mechanical steps family evidence
rests on:

1. Parentage check: true parents should come out "confirmed"; the father
   stated as a parent of the mother (spouses, unrelated) should not.
2. De novo detection: a person has about one true de novo variant in the
   exome. Every heterozygous call of the child that both parents lack is
   counted before and after the read-count gates; what is left is the
   number of de novo claims a real exome would produce, nearly all false.
   To count every call, each variant is treated here as rare and in a
   disease gene, which is far more than a real run lets through.
3. Each de novo claim is then looked up in the Genome in a Bottle v4.2.1
   benchmarks of the three samples (BENCH_DIR holds their VCFs and BED
   files): a real variant new in the child, inherited after all, or not a
   real variant. The samples are cell lines, so "new in the child" includes
   mutations that arose in culture.
4. How often the parents' genotypes decide the phase of two nearby
   heterozygous variants. The benchmark VCFs carry no phase, so this is a
   count, not an accuracy.
"""
import copy
import gzip
import sys
from collections import Counter

from varanno.case import Case, Member
from varanno.germline.engine import Evidence, Result, load_rules
from varanno.germline.patient import _Ctx, patient_evidence, read_family
from varanno.normalize import normalize
from varanno.vcf import _call


def main():
    vcf, child, mother, father = sys.argv[1:5]
    bench = sys.argv[5] if len(sys.argv) > 5 else None
    rules = load_rules()
    open_rules = copy.deepcopy(rules)                 # count de novo calls whatever the phenotype
    open_rules["patient"]["de_novo"]["without_phenotype"] = "heterogeneous"
    rows, filters = [], {}
    with open(vcf) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                col = 9 + names.index(child)
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            fmt = f[8].split(":")
            for n, alt in enumerate(f[4].split(","), 1):
                if alt in ("*", "."):
                    continue
                c = _call(fmt, f[col], n)
                if c["gt"] not in ("het", "hom"):
                    continue
                k = normalize(f[0], int(f[1]), f[3], alt)
                filters[k] = f[6]
                rows.append({"chrom": k[0], "pos": k[1], "ref": k[2], "alt": k[3], "csq_gene": f"V{len(rows)}", "csq_consequence": "missense",
                             "sample_gt": c["gt"], "sample_dp": c["dp"], "sample_alt_reads": c["alt_reads"], "sample_vaf": c["vaf"],
                             "gencc_moi": "Autosomal dominant", "gencc_best_classification": "Definitive"})
    keys = {(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows}
    case = Case(proband=child, sex="male", members=[Member(mother, "mother", False, "female"), Member(father, "father", False, "male")])
    fam = read_family(vcf, case, child, keys, rules)
    print("1. parentage check")
    for rel, v in fam.parentage.items():
        print(f"   {rel}: {v}")
    spouse = Case(proband=mother, sex="female", members=[Member(father, "mother", False)])
    print(f"   control, father stated as a parent of the mother: {read_family(vcf, spouse, mother, set(), rules).parentage['mother']}")

    base = [Result("uncertain", 1, [Evidence("PM2_Supporting", 1, "frequency", "treated as rare")], "t")] * len(rows)
    auto = [r for r in rows if r["chrom"] not in ("X", "Y", "MT")]
    het = [r for r in auto if r["sample_gt"] == "het"]
    absent = 0
    for r in het:
        c = fam.calls[(r["chrom"], r["pos"], r["ref"], r["alt"])]
        absent += c[mother]["gt"] == "ref" and c[father]["gt"] == "ref"
    pe = patient_evidence(rows, base, case, fam, open_rules, None, proband=child)
    dn = [i for i, ev in enumerate(pe.evidence) if any(e.code.startswith(("PS2", "PM6")) for e in ev) and rows[i]["chrom"] not in ("X", "Y", "MT")]
    why = Counter(n.split(":")[0] if n.startswith("possibly de novo") else n[:60] for i, ns in enumerate(pe.notes) for n in ns
                  if "de novo" in n or "absent from both parents" in n)
    print("2. de novo")
    print(f"   child's autosomal variant calls: {len(auto)}, heterozygous: {len(het)}")
    print(f"   heterozygous with both parents genotyped reference: {absent}")
    print(f"   still counted as de novo after the read-count gates: {len(dn)}, of which PASS in the VCF: {sum(filters[(rows[i]['chrom'], rows[i]['pos'], rows[i]['ref'], rows[i]['alt'])] == 'PASS' for i in dn)}")
    for n, k in why.most_common(6):
        print(f"      not counted, {n}: {k}")
    for i in dn[:40]:
        r = rows[i]
        c = fam.calls[(r["chrom"], r["pos"], r["ref"], r["alt"])]
        print(f"      {r['chrom']}:{r['pos']} {r['ref'][:12]}>{r['alt'][:12]} {filters[(r['chrom'], r['pos'], r['ref'], r['alt'])]} child {r['sample_alt_reads']}/{r['sample_dp']} "
              f"mother {c[mother]['alt_reads']}/{c[mother]['dp']} father {c[father]['alt_reads']}/{c[father]['dp']}")

    if bench:
        # Truth for each claim from the v4.2.1 benchmarks (many technologies, each sample alone)
        import bisect
        import glob
        cand = [i for i, r in enumerate(rows) if r in het and all(fam.calls[(r["chrom"], r["pos"], r["ref"], r["alt"])][s]["gt"] == "ref" for s in (mother, father))]
        want = {(rows[i]["chrom"], rows[i]["pos"], rows[i]["ref"], rows[i]["alt"]) for i in cand}
        seen, conf = {}, {}
        for who in ("HG002", "HG003", "HG004"):
            seen[who] = set()
            with gzip.open(glob.glob(f"{bench}/{who}_*benchmark.vcf.gz")[0], "rt") as fh:
                for line in fh:
                    if line[0] == "#":
                        continue
                    f = line.split("\t", 5)
                    for alt in f[4].split(","):
                        k = normalize(f[0], int(f[1]), f[3], alt)
                        if k in want:
                            seen[who].add(k)
            conf[who] = {}
            with open(glob.glob(f"{bench}/{who}_*.bed")[0]) as fh:
                for line in fh:
                    c, a, b = line.split()[:3]
                    conf[who].setdefault(c, []).append((int(a), int(b)))
        def inside(who, k):
            iv = conf[who].get(k[0], [])
            n = bisect.bisect_right(iv, (k[1], 10 ** 12)) - 1
            return n >= 0 and iv[n][0] < k[1] <= iv[n][1]
        def verdict(k):
            if k in seen["HG003"] or k in seen["HG004"]:
                return "inherited: a parent carries it in the benchmark"
            if not all(inside(w, k) for w in ("HG002", "HG003", "HG004")):
                return "cannot be judged: outside a benchmark's confident regions"
            return "real, new in the child (de novo or arisen in the cell line)" if k in seen["HG002"] else "not a real variant in the child"
        print("3. the same claims against the Genome in a Bottle v4.2.1 benchmarks of the three samples")
        for name, idx in (("all heterozygous calls with both parents genotyped reference", cand), ("those counted as de novo after the gates", dn)):
            t = Counter(verdict((rows[i]["chrom"], rows[i]["pos"], rows[i]["ref"], rows[i]["alt"])) for i in idx)
            print(f"   {name}: {len(idx)}")
            for k, v in sorted(t.items()):
                print(f"      {k}: {v}")
        if "--detail" in sys.argv:
            for i in dn:
                r = rows[i]
                k = (r["chrom"], r["pos"], r["ref"], r["alt"])
                c = fam.calls[k]
                near = sum(1 for j in cand if rows[j]["chrom"] == r["chrom"] and abs(rows[j]["pos"] - r["pos"]) <= 150) - 1
                print("DETAIL", verdict(k)[:12], filters[k][:12], "snv" if len(r["ref"]) == len(r["alt"]) == 1 else "indel", f"vaf={r['sample_vaf']:.2f}", f"dp={r['sample_dp']}",
                      f"alt={r['sample_alt_reads']}", f"mdp={c[mother]['dp']}", f"fdp={c[father]['dp']}", f"near={near}", sep="\t")
        hets = sorted((r for r in het if len(r["ref"]) == 1 and len(r["alt"]) == 1), key=lambda r: (r["chrom"], r["pos"]))
        pairs = [(a, b) for a, b in zip(hets, hets[1:]) if a["chrom"] == b["chrom"] and b["pos"] - a["pos"] <= 10000]
        tally = Counter()
        for a, b in pairs:
            x = _Ctx([dict(a, csq_gene="G"), dict(b, csq_gene="G")], base[:2], case, fam, rules, None)
            x.proband = child
            tally[x.phase(0, 1)[0]] += 1
        print(f"4. phase from the parents, {len(pairs)} pairs of the child's heterozygous SNVs within 10,000 bases: {dict(tally)}")

if __name__ == "__main__":
    main()
