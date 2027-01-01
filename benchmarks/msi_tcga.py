"""The MSI estimate from variant calls, measured on TCGA exomes.

    python benchmarks/msi_tcga.py MAF_DIR MAF_MANIFEST.json AUX_DIR GENEMODELS.parquet GENOME.fa [--out results.json]

MAF_DIR: open-access "Masked Somatic Mutation" files of the GDC (GRCh38) for
TCGA-COAD, TCGA-READ, TCGA-UCEC and TCGA-STAD. AUX_DIR: the four
nationwidechildrens.org_auxiliary_*.txt clinical files of the GDC, which hold
TCGA's own laboratory result for each patient (PCR over a panel of
mononucleotide and dinucleotide markers: MSI-H, MSI-L or MSS). MSI-H is
"unstable"; MSI-L and MSS are "stable", as is usual. The cut-offs are
chosen on colon and rectum only, then frozen and applied to endometrium and
stomach, which the choice never saw.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from varanno.reference import Genome  # noqa: E402
from varanno.somatic import burden, msi  # noqa: E402
from varanno.somatic.engine import load_rules  # noqa: E402

TRAIN, TEST = ("TCGA-COAD", "TCGA-READ"), ("TCGA-UCEC", "TCGA-STAD")


def maf_rows(path, base):
    """Indels of a MAF as the pipeline's rows (VCF style: the base before the change is shared)."""
    col = None
    for line in gzip.open(path, "rt"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if col is None:
            col = {n: i for i, n in enumerate(f)}
            continue
        kind = f[col["Variant_Type"]]
        chrom, start = f[col["Chromosome"]].replace("chr", ""), int(f[col["Start_Position"]])
        ref, alt = f[col["Reference_Allele"]], f[col["Tumor_Seq_Allele2"]]
        depth, n_alt = f[col["t_depth"]], f[col["t_alt_count"]]
        vaf = int(n_alt) / int(depth) if depth.isdigit() and n_alt.isdigit() and int(depth) else None
        if kind == "SNP":
            yield {"chrom": chrom, "pos": start, "ref": ref, "alt": alt, "origin": "somatic", "tumour_vaf": vaf, "tumour_dp": int(depth) if depth.isdigit() else None}
        if kind not in ("INS", "DEL"):
            continue
        pos = start - 1 if kind == "DEL" else start
        anchor = base(chrom, pos)
        if not anchor:
            continue
        depth, n_alt = f[col["t_depth"]], f[col["t_alt_count"]]
        vaf = int(n_alt) / int(depth) if depth.isdigit() and n_alt.isdigit() and int(depth) else None
        yield {"chrom": chrom, "pos": pos, "ref": anchor + (ref if kind == "DEL" else ""), "alt": anchor + (alt if kind == "INS" else ""),
               "origin": "somatic", "tumour_vaf": vaf, "tumour_dp": int(depth) if depth.isdigit() else None}


def confusion(samples, high_at, stable_below):
    out = {"MSI": {"MSI-high": 0, "indeterminate": 0, "stable": 0, "not assessed": 0}, "MSS": {"MSI-high": 0, "indeterminate": 0, "stable": 0, "not assessed": 0}}
    for s in samples:
        call = s["status"]
        out[s["label"]][call] += 1
    m, s = out["MSI"], out["MSS"]
    n_m, n_s = sum(m.values()), sum(s.values())
    return out | {"unstable_tumours": n_m, "stable_tumours": n_s,
                  "unstable_called_unstable": round(m["MSI-high"] / n_m, 4) if n_m else None,
                  "stable_called_stable": round(s["stable"] / n_s, 4) if n_s else None,
                  "opposite_calls": m["stable"] + s["MSI-high"], "no_call": m["indeterminate"] + s["indeterminate"] + m["not assessed"] + s["not assessed"]}


def main():
    ap = argparse.ArgumentParser()
    for a in ("maf_dir", "manifest", "labels", "genemodels", "genome"):
        ap.add_argument(a)
    ap.add_argument("--out")
    args = ap.parse_args()
    rules = load_rules()
    territory = burden.coding_territory(args.genemodels)
    base = Genome(args.genome).base
    label = {}
    for aux in Path(args.labels).glob("*auxiliary*.txt"):
        lines = [l.rstrip("\n").split("\t") for l in open(aux)]
        i = lines[0].index("mononucleotide_and_dinucleotide_marker_panel_analysis_status")
        for f in lines[2:]:
            if len(f) > i and f[i] in ("MSI-H", "MSI-L", "MSS"):
                label[f[0]] = ("MSI" if f[i] == "MSI-H" else "MSS", f[i])
    files = {p.name: p for p in Path(args.maf_dir).rglob("*.maf.gz")}
    samples, seen = [], set()
    for h in json.load(open(args.manifest)):
        case = h["cases"][0]
        tumour = [s["submitter_id"][:15] for s in case["samples"] if s["sample_type"] == "Primary Tumor"]
        if not tumour or tumour[0] in seen or tumour[0][:12] not in label or h["file_name"] not in files:
            continue
        seen.add(tumour[0])
        e = msi.estimate(maf_rows(files[h["file_name"]], base), rules, territory, base, has_normal=True)
        samples.append({"sample": tumour[0], "project": case["project"]["project_id"], "label": label[tumour[0][:12]][0], "pcr": label[tumour[0][:12]][1],
                        "rate": e["per_megabase"], "status": e["status"], "share": e["share_of_coding_mutations"], "snvs": e["coding_substitutions"], "n": e["microsatellite_indels"], "indels": e["coding_indels"]})
    train = [s for s in samples if s["project"] in TRAIN]
    test = [s for s in samples if s["project"] in TEST]
    # cut-offs from the training tumours: the highest rate of a stable tumour and the lowest of an unstable one bound the two calls,
    # after leaving out the most extreme half percent of each group so that one mislabelled tumour does not set them
    q = lambda xs, p: sorted(xs)[min(len(xs) - 1, max(0, int(round(p * (len(xs) - 1)))))]
    mss, msih = [s["rate"] for s in train if s["label"] == "MSS"], [s["rate"] for s in train if s["label"] == "MSI"]
    res = {"labels": "TCGA's PCR marker panel result (MSI-H = unstable; MSI-L and MSS = stable)", "territory_megabases": round(burden.size(territory) / 1e6, 2),
           "train": {"projects": TRAIN, "stable_rate_quantiles": {p: q(mss, p) for p in (0.5, 0.95, 0.99, 0.995, 1.0)},
                     "unstable_rate_quantiles": {p: q(msih, p) for p in (0.0, 0.005, 0.01, 0.05, 0.5)}},
           "cutoffs_in_rules": {"high_at": rules["msi"]["high_at"], "stable_below": rules["msi"]["stable_below"]}}
    hi, lo = rules["msi"]["high_at"], rules["msi"]["stable_below"]
    res["train"]["with_cutoffs_in_rules"] = confusion(train, hi, lo)
    res["test"] = {"projects": TEST, "with_cutoffs_in_rules": confusion(test, hi, lo),
                   "by_project": {p: confusion([s for s in test if s["project"] == p], hi, lo) for p in TEST}}
    res["opposite_calls_listed"] = [s for s in samples if (s["label"] == "MSI" and s["status"] == "stable") or (s["label"] == "MSS" and s["status"] == "MSI-high")]
    res["no_call_listed"] = [s for s in samples if s["status"] in ("indeterminate", "not assessed")]
    text = json.dumps(res, indent=2)
    print(text)
    if args.out:
        Path(args.out).write_text(text + "\n")
        Path(args.out).with_suffix(".samples.tsv").write_text(
            "sample\tproject\tlabel\tpcr_result\tmicrosatellite_indels\tcoding_indels\tper_megabase\tcoding_substitutions\tshare_of_coding_mutations\tcall\n"
            + "".join(f"{s['sample']}\t{s['project']}\t{s['label']}\t{s['pcr']}\t{s['n']}\t{s['indels']}\t{s['rate']}\t{s['snvs']}\t{s['share']}\t{s['status']}\n" for s in samples))


if __name__ == "__main__":
    main()
