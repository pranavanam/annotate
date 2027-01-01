"""Findings the engine lists in healthy reference people, judged against their benchmarks.

Usage: python benchmarks/giab_findings.py BUNDLES REF_DIR OUT_DIR [people] [callers]

REF_DIR holds, per Genome in a Bottle person (HG001 to HG005), the exome
call files HG00N.<caller>.vcf.gz (DeepVariant, GATK4, Octopus, Strelka2;
Google Brain genomics public bucket, 100x Agilent exomes) and the v4.2.1
benchmark as HG00N.truth.vcf.gz with its confident regions HG00N.bed (NIST
FTP site). README, "Checked on public reference samples", has the addresses.

Each file is run as a laboratory would (`varanno run`, `varanno report`)
and every pathogenic or likely pathogenic variant the report lists is looked
up in the person's benchmark:
  real      in the benchmark
  false     not in the benchmark although the position is inside the
            confident regions, so the person does not carry it
  unjudged  outside the confident regions, or on X or Y (the benchmark
            covers chromosomes 1 to 22)
Counted per section of the report: the findings section, and the section of
calls to confirm by a second method first. A variant called by several
callers in one person counts once per person in the "people" totals.

VARANNO sets the command to run (default: varanno), so the same script
measures another checkout of the code on the same data.
"""
import bisect
import gzip
import json
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

bundles, ref, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
people = sys.argv[4].split(",") if len(sys.argv) > 4 else ["HG001", "HG002", "HG003", "HG004", "HG005"]
callers = sys.argv[5].split(",") if len(sys.argv) > 5 else ["deepvariant-v1.0", "gatk4", "octopus", "strelka2"]
V = os.environ.get("VARANNO", "varanno").split()
out.mkdir(parents=True, exist_ok=True)
MAIN, CONFIRM = "Pathogenic and likely pathogenic variants", "Pathogenic or likely pathogenic calls to confirm"


def trim(pos, ref_, alt):
    """Smallest way to write the change, so two spellings of one indel compare equal."""
    while len(ref_) > 1 and len(alt) > 1 and ref_[-1] == alt[-1]:
        ref_, alt = ref_[:-1], alt[:-1]
    while len(ref_) > 1 and len(alt) > 1 and ref_[0] == alt[0]:
        ref_, alt, pos = ref_[1:], alt[1:], pos + 1
    return pos, ref_, alt


def listed(report_json):
    rep = json.loads(Path(report_json).read_text())
    got = []
    for s in rep["sections"]:
        where = "findings" if s["title"] == MAIN else "confirm first" if s["title"].startswith(CONFIRM) else None
        for v in s["variants"] if where else []:
            m = re.match(r"chr(\S+):(\d+) (\S+)>(\S+)", v["genomic"])
            got.append((where, m[1], int(m[2]), m[3], m[4], v.get("gene"), v.get("name") or "", v.get("class"), v.get("computed_class")))
    return got


per_report, per_person, lines = [], Counter(), []
for person in people:
    found = {}
    for caller in callers:
        vcf, pq_, html = ref / f"{person}.{caller}.vcf.gz", out / f"{person}.{caller}.parquet", out / f"{person}.{caller}.html"
        if not html.with_suffix(".json").exists():
            subprocess.run(V + ["run", str(vcf), "--out", str(pq_), "--bundles", bundles], check=True, stdout=subprocess.DEVNULL)
            subprocess.run(V + ["report", str(pq_), "--out", str(html)], check=True, stdout=subprocess.DEVNULL)
        found[caller] = listed(html.with_suffix(".json"))
    want = defaultdict(set)
    for vs in found.values():
        for _, c, p, r, a, *_ in vs:
            want[c].add(p)
    # confident regions and the benchmark's own calls near each listed position
    bed = defaultdict(lambda: ([], []))
    for line in open(ref / f"{person}.bed"):
        c, s, e = line.split()[:3]
        c = c.removeprefix("chr")
        if c in want:
            bed[c][0].append(int(s)); bed[c][1].append(int(e))
    truth = set()
    near = {c: sorted(ps) for c, ps in want.items()}
    with gzip.open(ref / f"{person}.truth.vcf.gz", "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 10)
            c = f[0].removeprefix("chr")
            if c not in near:
                continue
            p = int(f[1]); i = bisect.bisect_left(near[c], p - 300)
            if i < len(near[c]) and near[c][i] <= p + 300 and not f[9].startswith(("0/0", "0|0", "./.")):
                for alt in f[4].split(","):
                    truth.add((c,) + trim(p, f[3], alt))

    def judge(c, p, r, a):
        if c not in [str(i) for i in range(1, 23)]:
            return "unjudged"
        if (c,) + trim(p, r, a) in truth:
            return "real"
        st, en = bed[c]
        i = bisect.bisect_right(st, p - 1) - 1
        return "false" if i >= 0 and en[i] >= p else "unjudged"

    seen = {}
    for caller, vs in found.items():
        n = Counter()
        for where, c, p, r, a, gene, name, cls, comp in vs:
            j = judge(c, p, r, a)
            n[(where, j)] += 1
            k = (c, p, r, a)
            # across callers a person's variant counts once; "findings" wins over "confirm first"
            if k not in seen or where == "findings":
                seen[k] = (where, j, gene, name, cls, comp, seen.get(k, (0, 0, 0, 0, 0, 0, []))[6] + [caller])
            else:
                seen[k][6].append(caller)
        per_report.append({"person": person, "caller": caller} | {f"{w}: {j}": n[(w, j)] for w in ("findings", "confirm first") for j in ("real", "false", "unjudged")})
    for (c, p, r, a), (where, j, gene, name, cls, comp, cs) in sorted(seen.items(), key=lambda kv: (kv[1][0], kv[1][1])):
        per_person[(where, j)] += 1
        lines.append(f"{person} {where:13} {j:8} {c}:{p} {r}>{a} {name or gene} | reported {cls}, computed {comp} | {len(cs)} caller(s)")

tot = {f"{w}: {j}": per_person[(w, j)] for w in ("findings", "confirm first") for j in ("real", "false", "unjudged")}
reports = len(per_report)
summary = {"people": people, "callers": callers, "reports": reports, "variants_per_person_counted_once": tot,
           "listed_findings_per_report": round(sum(r["findings: real"] + r["findings: false"] + r["findings: unjudged"] for r in per_report) / reports, 2) if reports else None,
           "per_report": per_report}
print(json.dumps(summary, indent=2))
print("\n".join(lines))
