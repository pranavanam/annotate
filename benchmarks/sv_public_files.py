"""Run the structural variant reader on files the callers and a truth set publish.

    python benchmarks/sv_public_files.py WORKDIR [--out results.json]

Downloads (into WORKDIR) example VCFs from Manta, GRIDSS and Delly as kept in
the StructuralVariantAnnotation package, the COLO829 somatic truth set
(Valle-Inclan 2022) and a GRIDSS/PURPLE call set of the same tumour. All are on
GRCh37, so this also checks that each is refused as the wrong build, and genes
are placed with Ensembl's GRCh37 gene set for this measurement only. The files
are not copied into the repository (GPL-3 or no stated licence).
"""
import argparse
import collections
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from varanno.germline.cnv import Dosage, Gene  # noqa: E402
from varanno.somatic import sv_vcf  # noqa: E402
from varanno.somatic.engine import load_rules  # noqa: E402

SVA = "https://raw.githubusercontent.com/PapenfussLab/StructuralVariantAnnotation/master/inst/extdata/"
FILES = {"manta-0.29.6.vcf": SVA, "gridss.vcf": SVA, "delly-0.6.8.vcf": SVA, "COLO829T.purple.sv.ann.vcf.gz": SVA,
         "truthset_somaticSVs_COLO829.vcf": "https://raw.githubusercontent.com/UMCUGenetics/COLO829_somaticSV/master/"}
GFF37 = "https://ftp.ensembl.org/pub/grch37/current/gff3/homo_sapiens/Homo_sapiens.GRCh37.87.chr.gff3.gz"
SAMPLES = {"COLO829T.purple.sv.ann.vcf.gz": ("COLO829T.realigned.bam", "COLO829R.realigned.bam")}


def fetch(url: str, to: Path):
    if not to.exists():
        subprocess.run(["curl", "-sfL", "-o", str(to), url], check=True)


def grch37_genes(gff: Path) -> Dosage:
    """Protein-coding genes of GRCh37, each on its transcript with the longest coding sequence."""
    genes, tx = {}, {}
    for line in gzip.open(gff, "rt"):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(f) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        if f[2] == "gene" and a.get("biotype") == "protein_coding":
            genes[a["ID"]] = Gene(a.get("Name"), f[0], f[6], int(f[3]), int(f[4]), [], [])
        elif f[2] == "mRNA" and a.get("Parent") in genes:
            tx[a["ID"]] = [a["Parent"], [], []]
        elif f[2] in ("exon", "CDS") and a.get("Parent") in tx:
            tx[a["Parent"]][1 if f[2] == "exon" else 2].append((int(f[3]), int(f[4])))
    for parent, exons, cds in tx.values():
        g = genes[parent]
        if not g.exons or sum(e - s + 1 for s, e in cds) > g.coding_length:
            order = (lambda x: x) if g.strand == "+" else (lambda x: x[::-1])
            g.exons, g.cds = order(sorted(exons)), order(sorted(cds))
    d = Dosage()
    for g in genes.values():
        d.genes.setdefault(g.chrom, []).append(g)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("--out")
    args = ap.parse_args()
    work = Path(args.workdir)
    work.mkdir(parents=True, exist_ok=True)
    for name, base in FILES.items():
        fetch(base + name, work / name)
    fetch(GFF37, work / "grch37.gff3.gz")
    genes, rules, res = grch37_genes(work / "grch37.gff3.gz"), load_rules(), {"files": {}}
    for name in FILES:
        t, n = SAMPLES.get(name, (None, None))
        try:
            sv_vcf.read_sv_vcf(work / name, t, n)
            refused = False
        except sv_vcf.WrongBuild:
            refused = True
        r = sv_vcf.read_sv_vcf(work / name, t, n, expect_build=None)
        lines = sum(1 for x in (gzip.open if name.endswith(".gz") else open)(work / name, "rt") if x.strip() and not x.startswith("#"))
        ev, left = sv_vcf.events_from_junctions(r, genes, rules)
        res["files"][name] = {
            "caller_recognised": r["caller"], "build_in_header": r["build"], "refused_as_not_grch38": refused, "records": lines,
            "junctions": len(r["junctions"]), "not_read": r["not_read"], "with_read_counts": sum(j["reads"] is not None for j in r["junctions"]),
            "events": dict(collections.Counter(e["type"] for e in ev)), "left_out": left,
            "fusions": [f"{e['gene5']}::{e['gene3']}" + {True: " (predicted in frame)", False: " (predicted out of frame)", None: ""}[e["predicted_in_frame"]]
                        for e in ev if e["type"] == "fusion"],
            "PTEN": [e["what"] for e in ev if e.get("gene") == "PTEN"]}
    # gene placement against the genes the truth set itself names, per event (its two breakend lines together)
    by: dict = collections.defaultdict(lambda: [set(), set()])
    for line in open(work / "truthset_somaticSVs_COLO829.vcf"):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in f[7].split(";"))
        k = re.sub(r"_\d$", "", f[2])
        by[k][0] |= {x for x in info.get("GENE", ".").split(",") if x != "."}
        by[k][1] |= {g.gene for g in genes.overlapping(f[0], int(f[1]), int(f[1]))}
    res["colo829_truth_gene_placement"] = {
        "events": len(by), "same_genes": sum(t == m for t, m in by.values()),
        "truth_gene_not_found": sorted({g for t, m in by.values() for g in t - m}),
        "found_but_not_named_by_truth": sorted({g for t, m in by.values() for g in m - t})}
    text = json.dumps(res, indent=2)
    print(text)
    if args.out:
        Path(args.out).write_text(text + "\n")


if __name__ == "__main__":
    main()
