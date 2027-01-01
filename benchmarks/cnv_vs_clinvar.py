"""Inherited copy number classification against ClinVar's reviewed copy number variants.

Reads a ClinVar VCV XML release, keeps copy number losses and gains (and
deletions and duplications of 1,000 bases or more) with a GRCh38 position and
a germline classification of one star or more, and compares the class computed
from position alone with ClinVar's.

  python benchmarks/cnv_vs_clinvar.py clinvar_vcv.xml.gz BUNDLES out.json
"""
import gzip
import json
import re
import sys
from collections import Counter

from varanno.bundle import find_bundles
from varanno.germline import cnv as C

STARS = {"criteria provided, single submitter": 1, "criteria provided, multiple submitters, no conflicts": 2,
         "reviewed by expert panel": 3, "practice guideline": 4}
TYPE = {"copy number loss": "loss", "Deletion": "loss", "copy number gain": "gain", "Duplication": "gain"}


def records(path):
    buf, inside = [], False
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if "<VariationArchive " in line:
                inside, buf = True, []
            if inside:
                buf.append(line)
            if "</VariationArchive>" in line and inside:
                inside = False
                yield "".join(buf)


def parse(rec):
    m = re.search(r'<VariationArchive [^>]*VariationType="([^"]+)"', rec)
    if not m or m.group(1) not in TYPE:
        return None
    acc = re.search(r'Accession="(VCV\d+)"', rec).group(1)
    # the variant's own position: the gene list carries the positions of whole genes
    rec = re.sub(r"<GeneList>.*?</GeneList>", "", rec, flags=re.S)
    loc = re.search(r'<SequenceLocation [^>]*Assembly="GRCh38"[^>]*>', rec)
    if not loc:
        return None
    at = dict(re.findall(r'(\w+)="([^"]*)"', loc.group(0)))
    start = at.get("start") or at.get("innerStart") or at.get("outerStart")
    stop = at.get("stop") or at.get("innerStop") or at.get("outerStop")
    if not start or not stop or at.get("Chr") in (None, "MT", "Un"):
        return None
    start, stop = int(start), int(stop)
    if stop - start + 1 < 1000:
        return None
    g = re.search(r"<GermlineClassification>.*?</GermlineClassification>", rec, re.S)
    if not g:
        return None
    status = re.search(r"<ReviewStatus>([^<]+)</ReviewStatus>", g.group(0))
    desc = re.search(r"<Description[^>]*>([^<]+)</Description>", g.group(0))
    stars = STARS.get(status.group(1) if status else "", 0)
    if stars < 1 or not desc:
        return None
    return {"vcv": acc, "chrom": at["Chr"], "start": start, "end": stop, "type": TYPE[m.group(1)], "clinvar": desc.group(1), "stars": stars}


def side(c):
    c = c.lower()
    if c.startswith(("pathogenic", "likely pathogenic")):
        return "P"
    if c.startswith(("benign", "likely benign")):
        return "B"
    return "U" if c.startswith("uncertain") else None


def main(xml, bundles, out):
    b = find_bundles(bundles)
    p = {x["source"]: x["path"] for x in b}
    d = C.Dosage.load(next(x["path"] for x in b if "/genemodels/" in x["path"]), p.get("clingen"), p.get("clingen_regions"), p.get("clinvar"))
    rows = []
    for rec in records(xml):
        if 'VariationType="copy number' not in rec and 'VariationType="Deletion"' not in rec and 'VariationType="Duplication"' not in rec:
            continue
        v = parse(rec)
        if v and side(v["clinvar"]):
            r = C.classify(v["chrom"], v["start"], v["end"], v["type"], d)
            rows.append(v | {"ours": r["class"], "points": r["points"], "genes": r["genes"], "codes": [e["code"] for e in r["evidence"] if e["points"]]})
    res = {"records": len(rows)}
    for kind in ("loss", "gain"):
        t = Counter((side(r["clinvar"]), side(r["ours"])) for r in rows if r["type"] == kind)
        n = lambda a: sum(v for (x, _), v in t.items() if x == a)
        res[kind] = {"clinvar_pathogenic": n("P"), "called_pathogenic": t[("P", "P")], "called_uncertain": t[("P", "U")], "called_benign": t[("P", "B")],
                     "clinvar_benign": n("B"), "benign_called_benign": t[("B", "B")], "benign_called_uncertain": t[("B", "U")], "benign_called_pathogenic": t[("B", "P")],
                     "clinvar_uncertain": n("U"), "uncertain_called_pathogenic": t[("U", "P")], "uncertain_called_benign": t[("U", "B")]}
    res["opposite_examples"] = [r for r in rows if {side(r["clinvar"]), side(r["ours"])} == {"P", "B"}][:20]
    res["benign_called_pathogenic_examples"] = [r for r in rows if side(r["clinvar"]) == "B" and side(r["ours"]) == "P"][:30]
    json.dump(res, open(out, "w"), indent=1)
    json.dump(rows, open(out.replace(".json", "_rows.json"), "w"))
    print(json.dumps({k: v for k, v in res.items() if "examples" not in k}, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
