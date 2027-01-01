"""Mitochondrial variants: computed class and consequence against ClinVar.

Takes every chrM variant in the ClinVar bundle with one review star or more,
runs it through the engine (gene, protein change, frequency from gnomAD's
mitochondrial data, the mitochondrial rules) and compares. The computed
class never reads ClinVar, so this is a fair check of the rules alone.

    python benchmarks/mito_vs_clinvar.py BUNDLES [OUT.json]
"""
import collections
import json
import sys
import tempfile
from pathlib import Path

import duckdb
import pyarrow.parquet as pq

from varanno.annotate import annotate
from varanno.bundle import find_bundles
from varanno.germline.run import classify_file

GROUP = {"Pathogenic": "P/LP", "Likely_pathogenic": "P/LP", "Pathogenic/Likely_pathogenic": "P/LP",
         "Benign": "B/LB", "Likely_benign": "B/LB", "Benign/Likely_benign": "B/LB", "Uncertain_significance": "VUS"}
CALL = {"pathogenic": "P/LP", "likely_pathogenic": "P/LP", "benign": "B/LB", "likely_benign": "B/LB"}


def main(root: str, out: str | None = None) -> dict:
    cv = next(b for b in find_bundles(root) if b["source"] == "clinvar")
    rows = duckdb.sql(f"SELECT pos, ref, alt, clnsig, stars, consequence FROM read_parquet('{cv['path']}') "
                      "WHERE chrom = 'MT' AND stars >= 1 ORDER BY pos, ref, alt").fetchall()
    with tempfile.TemporaryDirectory() as tmp:
        vcf = Path(tmp) / "mt.vcf"
        vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                       + "".join(f"chrM\t{p}\t.\t{r}\t{a}\t.\t.\t.\n" for p, r, a, *_ in rows))
        annotate(vcf, root, Path(tmp) / "a.parquet")
        classify_file(Path(tmp) / "a.parquet", Path(tmp) / "c.parquet", bundle_root=root)
        got = {(r["pos"], r["ref"], r["alt"]): r for r in pq.read_table(Path(tmp) / "c.parquet").to_pylist()}
    table, csq, panel = collections.Counter(), collections.Counter(), collections.Counter()
    wrong = []
    for p, r, a, sig, stars, cons in rows:
        g = got.get((p, r, a))
        truth = GROUP.get(sig)
        if g is None or truth is None:
            continue
        call = CALL.get(g["germline_class"], "VUS")
        table[f"{truth} -> {call}"] += 1
        if stars >= 3:
            panel[f"{truth} -> {call}"] += 1
        if truth != "VUS" and call != "VUS" and truth != call:
            wrong.append({"variant": g.get("csq_hgvs_c"), "gene": g.get("csq_gene"), "clinvar": sig, "stars": stars,
                          "computed": g["germline_class"], "evidence": g.get("germline_codes")})
        if cons and g.get("csq_consequence") in ("missense", "synonymous", "stop_gained", "frameshift"):
            same = {"missense": "missense_variant", "synonymous": "synonymous_variant", "stop_gained": "nonsense",
                    "frameshift": "frameshift_variant"}[g["csq_consequence"]] in cons
            csq["same" if same else "different"] += 1
    res = {"clinvar_version": cv["version"], "variants": sum(table.values()), "clinvar_class -> computed": dict(sorted(table.items())),
           "expert_panel_only (3 stars)": dict(sorted(panel.items())), "consequence_vs_clinvar": dict(csq), "opposite_calls": wrong}
    if out:
        Path(out).write_text(json.dumps(res, indent=2) + "\n")
    return res


if __name__ == "__main__":
    r = main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
    print(json.dumps({k: v for k, v in r.items() if k != "opposite_calls"}, indent=2))
    for w in r["opposite_calls"]:
        print(w)
