"""Ingest CIViC evidence items and assertions into a knowledge bundle.

Input is JSON lines, one record per line, with the field names CIViC's
GraphQL API uses (evidence items and assertions may be mixed in one file or
given as two files). Each record is tagged with how its molecular profile
can be matched to a small variant:

  aa_sub         BRAF V600E            exact protein change
  codon          DNMT3A R882           any change at that residue
  codons         KRAS G12/G13          any change at one of the residues
  frameshift     NPM1 W288FS           frameshift starting at that residue
  exon           KIT EXON 11 MUTATION  protein-altering change in that exon
  exon_deletion  EGFR EXON 19 DELETION in-frame deletion in that exon
  exon_insertion ERBB2 EXON 20 INSERTION
  gene           KRAS MUTATION         any protein-altering change
  lof            PTEN LOSS-OF-FUNCTION truncating or splice-site change
  other          fusions, copy number, expression, multi-variant profiles:
                 kept for the record but not matched to small variants
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..registry import load_registry

SCHEMA = pa.schema([
    ("record", pa.string()), ("kind", pa.string()), ("gene", pa.string()), ("profile", pa.string()),
    ("match_type", pa.string()), ("aa_change", pa.string()), ("codons", pa.list_(pa.int32())), ("exon", pa.int32()),
    ("evidence_type", pa.string()), ("level", pa.string()), ("direction", pa.string()), ("significance", pa.string()),
    ("rating", pa.int8()), ("origin", pa.string()), ("disease", pa.string()), ("doid", pa.string()),
    ("therapies", pa.string()), ("amp_level", pa.string()), ("citation", pa.string()), ("link", pa.string()),
])

_LOF_WORDS = ("LOSS-OF-FUNCTION", "LOSS OF FUNCTION", "DELETERIOUS MUTATION", "TRUNCATING MUTATION", "FRAMESHIFT MUTATION",
              "FRAMESHIFT TRUNCATION", "INACTIVATING MUTATION", "TRUNCATION")


def parse_profile(name: str) -> dict:
    """Split 'GENE VARIANT' and decide how the variant part can be matched."""
    out = {"gene": None, "match_type": "other", "aa_change": None, "codons": None, "exon": None}
    if re.search(r"\s(AND|OR|NOT)\s", name) or "::" in name:
        return out
    gene, _, var = name.strip().partition(" ")
    out["gene"] = gene
    var = re.sub(r"\s*\(.*\)\s*$", "", var).strip().upper()
    if not var:
        return out
    if m := re.fullmatch(r"([A-Z])(\d+)([A-Z*]|X)", var):
        out.update(match_type="aa_sub", aa_change=f"{m[1]}{m[2]}{'*' if m[3] == 'X' else m[3]}", codons=[int(m[2])])
    elif m := re.fullmatch(r"[A-Z](\d+)", var):
        out.update(match_type="codon", codons=[int(m[1])])
    elif re.fullmatch(r"[A-Z]\d+(/[A-Z]\d+)+", var):
        out.update(match_type="codons", codons=[int(x[1:]) for x in var.split("/")])
    elif m := re.fullmatch(r"[A-Z](\d+)[A-Z]?FS.*", var):
        out.update(match_type="frameshift", codons=[int(m[1])])
    elif m := re.fullmatch(r"EXON (\d+) (MUTATION|DELETION|INSERTION)S?", var):
        kind = {"MUTATION": "exon", "DELETION": "exon_deletion", "INSERTION": "exon_insertion"}[m[2]]
        out.update(match_type=kind, exon=int(m[1]))
    elif var in ("MUTATION", "MUTATIONS"):
        out["match_type"] = "gene"
    elif var in _LOF_WORDS:
        out["match_type"] = "lof"
    return out


def _row(r: dict) -> dict:
    is_assertion = "assertionType" in r
    p = parse_profile(r["molecularProfile"]["name"])
    d = r.get("disease") or {}
    return {
        "record": r["name"], "kind": "assertion" if is_assertion else "evidence",
        "gene": p["gene"], "profile": r["molecularProfile"]["name"], "match_type": p["match_type"],
        "aa_change": p["aa_change"], "codons": p["codons"], "exon": p["exon"],
        "evidence_type": r.get("assertionType") or r.get("evidenceType"),
        "level": r.get("evidenceLevel"),
        "direction": r.get("assertionDirection") or r.get("evidenceDirection"),
        "significance": r.get("significance"), "rating": r.get("evidenceRating"),
        "origin": r.get("variantOrigin"), "disease": d.get("name"), "doid": d.get("doid"),
        "therapies": "|".join(sorted(t["name"] for t in r.get("therapies") or [])) or None,
        "amp_level": r.get("ampLevel") if r.get("ampLevel") not in (None, "NA") else None,
        "citation": (r.get("source") or {}).get("citation"), "link": r.get("link"),
    }


def ingest(paths, bundle_root, version: str) -> dict:
    """paths: one JSON-lines file or a list of them. Only ACCEPTED records are kept."""
    if isinstance(paths, (str, Path)):
        paths = [paths]
    rows, skipped = [], 0
    for path in paths:
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                r = json.loads(line)
                if r.get("status") != "ACCEPTED":
                    skipped += 1
                    continue
                rows.append(_row(r))
    folder = Path(bundle_root) / "civic" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), folder / "data.parquet", compression="zstd")
    matchable = sum(r["match_type"] != "other" for r in rows)
    return write_manifest(folder, load_registry()["civic"], version, paths[0], len(rows),
                          {"key": "profile", "input_files": [Path(p).name for p in paths], "not_accepted_skipped": skipped,
                           "matchable_to_small_variants": matchable})
