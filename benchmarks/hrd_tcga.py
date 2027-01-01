"""Genomic scar scores on TCGA against the scores TCGA's own DNA damage repair study published.

    python benchmarks/hrd_tcga.py ASCAT_DIR ASCAT_MANIFEST.json DDR_DIR [--out results.json]

ASCAT_DIR: open-access allele-specific segment files of the GDC (data type
"Allele-specific Copy Number Segment", workflow ASCAT3, GRCh38), any projects.
ASCAT_MANIFEST.json: the GDC files query that lists them, with
cases.samples.submitter_id and sample_type. DDR_DIR: the unpacked
TCGA_DDR_Data_Resources.zip of Knijnenburg 2018 (doi:10.1016/j.celrep.2018.03.076,
gdc.cancer.gov/about-data/publications/PanCan-DDR-2018), whose HRD scores were
made from SNP arrays with another copy number method (ABSOLUTE, GRCh37).
So this compares two independent routes to the same three counts.
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from varanno.somatic import hrd  # noqa: E402
from varanno.somatic.engine import load_rules  # noqa: E402


def rank(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sa = sum((x - ma) ** 2 for x in a) ** 0.5
    sb = sum((y - mb) ** 2 for y in b) ** 0.5
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb) if sa and sb else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ascat_dir"); ap.add_argument("manifest"); ap.add_argument("ddr_dir"); ap.add_argument("--out")
    args = ap.parse_args()
    rules = load_rules()
    ddr = Path(args.ddr_dir)
    names = ddr.joinpath("Scores.tsv").read_text().split()
    col = {n: names.index(n) for n in ("HRD_TAI", "HRD_LST", "HRD_LOH", "HRD_Score")}
    published = {}
    for s, row in zip(ddr.joinpath("Samples.tsv").read_text().splitlines(), ddr.joinpath("DDRscores.tsv").read_text().splitlines()):
        f = row.split("\t")
        vals = {k: f[i] for k, i in col.items()}
        if all(v not in ("NaN", "NA", "") for v in vals.values()):
            published[s.split("\t")[0]] = {k: float(v) for k, v in vals.items()}
    files = {p.name: p for p in Path(args.ascat_dir).rglob("*.seg.txt")}
    pairs, seen = {}, set()
    for h in json.load(open(args.manifest)):
        case = h["cases"][0]
        tumour = [s["submitter_id"] for s in case["samples"] if s["sample_type"] == "Primary Tumor"]
        if not tumour or h["file_name"] not in files:
            continue
        key = tumour[0][:15]                               # TCGA-XX-XXXX-01
        if key in seen or key not in published:
            continue
        seen.add(key)
        _, segs, _ = hrd.read_allelic_segments(files[h["file_name"]])
        pairs.setdefault(case["project"]["project_id"], []).append((hrd.scar_scores(segs, rules), published[key]))
    res = {"definition": "varanno scar scores on GDC ASCAT3 segments (GRCh38) against Knijnenburg 2018 (ABSOLUTE on SNP arrays)", "projects": {}}
    for project, ps in sorted(pairs.items()) + [("all", [p for v in pairs.values() for p in v])]:
        out = {"tumours": len(ps)}
        for ours, theirs in (("loh", "HRD_LOH"), ("tai", "HRD_TAI"), ("lst", "HRD_LST"), ("sum", "HRD_Score")):
            a, b = [p[0][ours] for p in ps], [p[1][theirs] for p in ps]
            d = sorted(abs(x - y) for x, y in zip(a, b))
            out[ours] = {"spearman": round(pearson(rank(a), rank(b)), 3), "pearson": round(pearson(a, b), 3),
                         "median_ours": sorted(a)[len(a) // 2], "median_published": sorted(b)[len(b) // 2], "median_absolute_difference": d[len(d) // 2]}
        cut = rules["hrd"]["sum_high_at"]
        hi_o, hi_p = [p[0]["sum"] >= cut for p in ps], [p[1]["HRD_Score"] >= cut for p in ps]
        both = sum(x and y for x, y in zip(hi_o, hi_p))
        out[f"at_{cut}"] = {"high_in_both": both, "high_only_ours": sum(hi_o) - both, "high_only_published": sum(hi_p) - both,
                            "high_in_neither": sum(not x and not y for x, y in zip(hi_o, hi_p)),
                            "agreement": round(sum(x == y for x, y in zip(hi_o, hi_p)) / len(ps), 3)}
        res["projects"][project] = out
    text = json.dumps(res, indent=2)
    print(text)
    if args.out:
        Path(args.out).write_text(text + "\n")


if __name__ == "__main__":
    main()
