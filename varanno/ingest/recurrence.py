"""Ingest per-gene somatic recurrence counts from a tumour cohort.

Input is JSON lines, one gene per line:
  {"gene": "BRAF", "changes": [["V600E", "Missense_Mutation", 600, 804], ...]}
where each change is protein change, mutation type, protein position and the
number of tumour samples carrying it. Only counts are stored, never samples.

Used for the hotspot criteria of the oncogenicity standard. Cohort numbering
follows the cohort's own transcript choice, which for a few genes differs
from MANE Select.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..registry import load_registry

SCHEMA = pa.schema([("gene", pa.string()), ("protein_pos", pa.int32()), ("aa_change", pa.string()),
                    ("mutation_type", pa.string()), ("samples", pa.int32())])
KEEP = ("Missense_Mutation", "In_Frame_Del", "In_Frame_Ins")


def ingest(jsonl_path, bundle_root, source: str, version: str, cohort_samples: int) -> dict:
    rows, genes = [], 0
    with open(jsonl_path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            g = json.loads(line)
            genes += bool(g.get("changes"))
            for change, mtype, ppos, n in g.get("changes", []):
                if mtype not in KEEP or ppos is None or ppos < 1:
                    continue
                rows.append({"gene": g["gene"], "protein_pos": int(ppos), "aa_change": re.sub(r"^p\.", "", change),
                             "mutation_type": mtype, "samples": int(n)})
    folder = Path(bundle_root) / source / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()[source], version, jsonl_path, len(rows),
                          {"key": "knowledge", "content": "recurrence", "cohort_samples": cohort_samples, "genes_with_mutations": genes})


_TYPE = {"missense": "Missense_Mutation", "inframe_deletion": "In_Frame_Del", "inframe_insertion": "In_Frame_Ins",
         "stop_gained": "Nonsense_Mutation", "splice_donor": "Splice_Site", "splice_acceptor": "Splice_Site",
         "synonymous": "Silent", "start_lost": "Translation_Start_Site", "stop_lost": "Nonstop_Mutation"}


def from_occurrences(tsv_path, genemodels_parquet, out_jsonl) -> dict:
    """Turn per-tumour mutation calls into the per-gene counts read by ingest().

    Input: tab-separated chrom, pos, ref, alt, case id (GRCh38; '-' for an
    empty allele, as GDC writes indels). Each variant is put through
    varanno's own consequence step, so protein numbering is MANE Select and
    matches what a patient variant will be compared with. A case counts once
    per protein change. Only counts leave this function.
    """
    from ..consequence import GeneModels
    gm = GeneModels.load(genemodels_parquet)
    cases: dict[tuple, set] = {}
    all_cases, cache = set(), {}
    with open(tsv_path, encoding="utf-8") as fh:
        for line in fh:
            chrom, pos, ref, alt, case = line.rstrip("\n").split("\t")
            all_cases.add(case)
            key = (chrom, pos, ref, alt)
            c = cache.get(key)
            if c is None:
                c = cache[key] = gm.annotate(chrom.removeprefix("chr"), int(pos), "" if ref == "-" else ref, "" if alt == "-" else alt)
            if not c.gene:
                continue
            kind = _TYPE.get(c.consequence)
            if c.consequence == "frameshift":
                kind = "Frame_Shift_Del" if len(ref.strip("-")) > len(alt.strip("-")) else "Frame_Shift_Ins"
            if kind is None:
                continue
            label = c.aa_change or f"{c.protein_pos}_{c.consequence}"
            cases.setdefault((c.gene, label, kind, c.protein_pos), set()).add(case)
    genes: dict[str, list] = {}
    for (gene, label, kind, ppos), who in cases.items():
        genes.setdefault(gene, []).append([label, kind, ppos, len(who)])
    with open(out_jsonl, "w", encoding="utf-8") as out:
        for gene in sorted(genes):
            out.write(json.dumps({"gene": gene, "changes": sorted(genes[gene], key=lambda c: -c[3])}) + "\n")
    return {"genes": len(genes), "protein_changes": len(cases), "cases_with_a_mutation": len(all_cases)}


TRUNCATING = ("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site")


def derive_roles(jsonl_path, bundle_root, version: str, source: str = "cohort_roles", min_fraction: float = 0.20, min_truncating: int = 20,
                 recurrent_position: int = 10) -> dict:
    """Gene roles by the 20/20 rule of Vogelstein et al. 2013 (Science 339:1546).

    Tumour suppressor: at least 20% of the gene's mutations are truncating.
    Oncogene: at least 20% are missense changes at recurrently hit residues,
    and the gene is not a tumour suppressor by the first test.
    """
    rows = []
    with open(jsonl_path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            g = json.loads(line)
            ch = g.get("changes") or []
            total = sum(c[3] for c in ch)
            if not total:
                continue
            trunc = sum(c[3] for c in ch if c[1] in TRUNCATING)
            per_pos: dict[int, int] = {}
            for c in ch:
                if c[1] == "Missense_Mutation" and c[2]:
                    per_pos[c[2]] = per_pos.get(c[2], 0) + c[3]
            recurrent = sum(n for n in per_pos.values() if n >= recurrent_position)
            tsg = trunc >= min_truncating and trunc / total >= min_fraction
            onc = not tsg and recurrent >= min_truncating and recurrent / total >= min_fraction
            if tsg or onc:
                rows.append({"gene": g["gene"], "tsg": tsg, "oncogene": onc, "mutations": total,
                             "truncating_fraction": round(trunc / total, 3), "recurrent_missense_fraction": round(recurrent / total, 3)})
    rows.sort(key=lambda r: r["gene"])
    folder = Path(bundle_root) / source / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=pa.schema(
        [("gene", pa.string()), ("tsg", pa.bool_()), ("oncogene", pa.bool_()), ("mutations", pa.int32()),
         ("truncating_fraction", pa.float32()), ("recurrent_missense_fraction", pa.float32())])), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()[source], version, jsonl_path, len(rows),
                          {"key": "gene", "rule": "20/20 (Vogelstein 2013)", "tsg": sum(r["tsg"] for r in rows), "oncogene": sum(r["oncogene"] for r in rows)})
