"""Gene to phenotype knowledge for matching a patient's HPO terms to genes.

Four bundles are written:

hpo            the ontology itself: every term, its name, parents, old ids
pheno_orphanet gene, disease, HPO term, frequency, from Orphanet's annotations
pheno_omim     the same from the OMIM-numbered annotations
pheno_cases    gene, HPO term, frequency, counted over published cases in
               Phenopacket Store (Danis et al. 2025; BSD-3-Clause), see
               ingest_cases

Which gene causes which disease comes from GenCC (CC0), which includes
ClinGen's and Orphanet's gene-disease curation. Which phenotypes a disease
has comes from the HPO annotation file (phenotype.hpoa). That file holds two
kinds of row. Rows for ORPHA diseases are Orphanet's annotations (CC BY 4.0).
Rows for OMIM diseases were derived from OMIM, and the HPO project asks users
to contact OMIM before reusing them in a product, so they go into a separate
bundle that the commercial profile leaves out. MONDO (CC BY 4.0) is used only
as a cross-reference between disease identifiers.

The HPO licence asks that the ontology is cited, that its version is shown
wherever it is displayed, and that its content is not altered. The bundle
keeps the terms exactly as released and records the release in the manifest.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..registry import load_registry

csv.field_size_limit(1 << 30)

# GenCC classifications that count as a gene-disease link
LINK_LEVELS = ("Definitive", "Strong", "Moderate", "Supportive")

# HPO frequency terms, as the middle of the range each one stands for
FREQUENCY_TERMS = {
    "HP:0040280": 1.0,     # obligate, 100%
    "HP:0040281": 0.90,    # very frequent, 80 to 99%
    "HP:0040282": 0.545,   # frequent, 30 to 79%
    "HP:0040283": 0.17,    # occasional, 5 to 29%
    "HP:0040284": 0.025,   # very rare, 1 to 4%
    "HP:0040285": 0.0,     # excluded, 0%
}
DEFAULT_FREQUENCY = 0.5    # an annotation that gives no frequency
# A gene whose own disease entry carries no phenotype annotation borrows the
# annotation of the nearest broader MONDO disease, this many levels up at most.
BROADER_STEPS = 1

TERM_SCHEMA = pa.schema([("id", pa.string()), ("name", pa.string()), ("parents", pa.string()),
                         ("alt_ids", pa.string()), ("replaced_by", pa.string()), ("obsolete", pa.bool_())])
LINK_SCHEMA = pa.schema([("gene", pa.string()), ("disease_id", pa.string()), ("disease_name", pa.string()),
                         ("moi", pa.string()), ("validity", pa.string()), ("link", pa.string()), ("hpo_id", pa.string()),
                         ("frequency", pa.float32())])


def read_obo_terms(path) -> tuple[list[dict], str]:
    """Terms of an OBO file and its data-version."""
    terms, cur, version = [], None, ""
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip().split("/")[-1]
            if line == "[Term]":
                cur = {"id": None, "name": None, "parents": [], "alt_ids": [], "replaced_by": None, "obsolete": False, "xrefs": []}
                terms.append(cur)
                continue
            if line.startswith("["):
                cur = None
                continue
            if cur is None or ": " not in line:
                continue
            k, v = line.split(": ", 1)
            if k == "id":
                cur["id"] = v.strip()
            elif k == "name":
                cur["name"] = v.strip()
            elif k == "is_a":
                cur["parents"].append(v.split("!")[0].split("{")[0].strip())
            elif k == "alt_id":
                cur["alt_ids"].append(v.strip())
            elif k == "replaced_by":
                cur["replaced_by"] = v.strip()
            elif k == "is_obsolete":
                cur["obsolete"] = v.strip() == "true"
            elif k == "xref":
                cur["xrefs"].append(v.split("{")[0].split()[0].strip())
    return [t for t in terms if t["id"]], version


def parse_frequency(value: str) -> float | None:
    """Frequency column of phenotype.hpoa: n/m, a percentage, an HPO
    frequency term or empty. Counts are smoothed so 1/1 is not certainty."""
    v = (value or "").strip()
    if not v:
        return None
    if v in FREQUENCY_TERMS:
        return FREQUENCY_TERMS[v]
    m = re.fullmatch(r"(\d+)/(\d+)", v)
    if m:
        n, d = int(m.group(1)), int(m.group(2))
        return (n + 0.5) / (d + 1) if d else None
    m = re.fullmatch(r"([\d.]+)\s*%", v)
    if m:
        return min(1.0, float(m.group(1)) / 100)
    return None


def read_hpoa(path) -> tuple[dict[str, dict], str]:
    """disease id -> {"name", "terms": {hpo_id: frequency}}; phenotype rows only."""
    out: dict[str, dict] = {}
    version, header = "", None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#version:"):
                    version = line.split(":", 1)[1].strip()
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = f
                continue
            r = dict(zip(header, f))
            if r.get("aspect") != "P":
                continue
            freq = 0.0 if (r.get("qualifier") or "").upper() == "NOT" else parse_frequency(r.get("frequency", ""))
            d = out.setdefault(r["database_id"], {"name": r["disease_name"], "terms": {}})
            old = d["terms"].get(r["hpo_id"])
            f_ = DEFAULT_FREQUENCY if freq is None else freq
            d["terms"][r["hpo_id"]] = f_ if old is None else max(old, f_)
    return out, version


def _norm_curie(c: str) -> str | None:
    c = (c or "").strip()
    if c.startswith("Orphanet:"):
        return "ORPHA:" + c.split(":", 1)[1]
    if c.startswith(("OMIM:", "ORPHA:", "MONDO:")):
        return c
    return None


def read_mondo(path) -> tuple[dict[str, set[str]], dict[str, list[str]]]:
    """MONDO id -> the OMIM and ORPHA ids MONDO marks as the same disease,
    and MONDO id -> its parent diseases."""
    terms, _ = read_obo_terms(path)
    same: dict[str, set[str]] = {}
    parents: dict[str, list[str]] = {}
    cur = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("id: "):
                cur = line[4:].strip() if line.startswith("id: MONDO:") else None
            elif line.startswith("["):
                cur = None
            elif cur and line.startswith("xref: ") and "equivalentTo" in line:
                x = _norm_curie(line[6:].split()[0])
                if x and not x.startswith("MONDO:"):
                    same.setdefault(cur, set()).add(x)
    for t in terms:
        if t["id"].startswith("MONDO:") and not t["obsolete"]:
            parents[t["id"]] = [p for p in t["parents"] if p.startswith("MONDO:")]
    return same, parents


def broader_annotated(mondo_id: str, same: dict, parents: dict, annotated: set[str], prefix: str, max_steps: int) -> set[str]:
    """Annotated disease ids of the nearest broader MONDO diseases, at most
    max_steps levels up. Used when a gene's own disease entry (often a
    numbered subtype) has no phenotype annotation but its parent entry has."""
    level = {mondo_id}
    for _ in range(max_steps):
        level = {p for m in level for p in parents.get(m, [])}
        hits = {x for m in level for x in same.get(m, ()) if x.startswith(prefix) and x in annotated}
        if hits or not level:
            return hits
    return set()


def gencc_links(path, same: dict[str, set[str]], parents: dict[str, list[str]] | None = None, annotated: set[str] | None = None,
                broader_steps: int = 0) -> dict[tuple[str, str], dict]:
    """(gene, annotated disease id) -> strongest validity, the inheritance
    modes asserted and whether the link goes through a broader disease entry,
    for GenCC submissions at LINK_LEVELS."""
    links: dict[tuple[str, str], dict] = {}
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gene, level = r.get("gene_symbol"), r.get("classification_title")
            if not gene or level not in LINK_LEVELS:
                continue
            ids: dict[str, bool] = {}
            orig, mondo = _norm_curie(r.get("disease_original_curie", "")), _norm_curie(r.get("disease_curie", ""))
            if orig and not orig.startswith("MONDO:"):
                ids[orig] = False
            mondos = [m for m in (orig, mondo) if m and m.startswith("MONDO:")]
            for m in mondos:
                for x in same.get(m, ()):
                    ids[x] = False
            if broader_steps and parents and annotated is not None:
                for prefix in ("ORPHA:", "OMIM:"):
                    if not any(d.startswith(prefix) and d in annotated for d in ids):
                        for m in mondos:
                            for x in broader_annotated(m, same, parents, annotated, prefix, broader_steps):
                                ids.setdefault(x, True)
            for d, broader in ids.items():
                k = links.setdefault((gene, d), {"rank": 99, "moi": set(), "broader": True})
                k["rank"] = min(k["rank"], LINK_LEVELS.index(level))
                k["broader"] = k["broader"] and broader
                if r.get("moi_title") and r["moi_title"] != "Unknown":
                    k["moi"].add(r["moi_title"])
    return links


def ingest(hpoa_path, obo_path, gencc_path, mondo_path, bundle_root, version: str | None = None, broader_steps: int = BROADER_STEPS) -> dict:
    reg = load_registry()
    terms, obo_version = read_obo_terms(obo_path)
    diseases, hpoa_version = read_hpoa(hpoa_path)
    version = version or hpoa_version or obo_version
    if not version:
        raise ValueError("no version found in the HPO files; pass version=")
    same, parents = read_mondo(mondo_path) if mondo_path else ({}, {})
    links = gencc_links(gencc_path, same, parents, set(diseases), broader_steps)

    folder = Path(bundle_root) / "hpo" / version
    folder.mkdir(parents=True, exist_ok=True)
    trows = [{"id": t["id"], "name": t["name"], "parents": "|".join(t["parents"]) or None, "alt_ids": "|".join(t["alt_ids"]) or None,
              "replaced_by": t["replaced_by"], "obsolete": t["obsolete"]} for t in terms]
    pq.write_table(pa.Table.from_pylist(trows, schema=TERM_SCHEMA), folder / "data.parquet", compression="zstd")
    out = {"hpo": write_manifest(folder, reg["hpo"], version, obo_path, len(trows), {"key": "ontology", "ontology_version": obo_version})}

    for source, prefix in (("pheno_orphanet", "ORPHA:"), ("pheno_omim", "OMIM:")):
        rows = []
        for (gene, did), k in sorted(links.items()):
            d = diseases.get(did)
            if d is None or not did.startswith(prefix):
                continue
            for hpo_id, freq in sorted(d["terms"].items()):
                rows.append({"gene": gene, "disease_id": did, "disease_name": d["name"], "moi": "|".join(sorted(k["moi"])) or None,
                             "validity": LINK_LEVELS[k["rank"]], "link": "broader disease entry" if k["broader"] else "same disease",
                             "hpo_id": hpo_id, "frequency": freq})
        folder = Path(bundle_root) / source / version
        folder.mkdir(parents=True, exist_ok=True)
        pq.write_table(pa.Table.from_pylist(rows, schema=LINK_SCHEMA), folder / "data.parquet", compression="zstd")
        out[source] = write_manifest(folder, reg[source], version, hpoa_path, len(rows),
                                     {"key": "phenotype", "genes": len({r["gene"] for r in rows}),
                                      "genes_only_through_a_broader_disease_entry": len({r["gene"] for r in rows}
                                                                                       - {r["gene"] for r in rows if r["link"] == "same disease"}),
                                      "diseases": len({r["disease_id"] for r in rows}), "hpo_version": obo_version})
    return out


# ---- published cases (Phenopacket Store) ----

def read_phenopackets(zip_path) -> tuple[list[dict], str]:
    """Cases with exactly one causal gene from the Phenopacket Store archive,
    and the release named by its top folder."""
    import json
    import zipfile
    cases, version = [], ""
    with zipfile.ZipFile(zip_path) as z:
        for n in z.namelist():
            if not n.endswith(".json"):
                continue
            version = version or n.split("/")[0]
            p = json.load(z.open(n))
            genes, variants = set(), []
            for i in p.get("interpretations", []):
                for gi in i.get("diagnosis", {}).get("genomicInterpretations", []):
                    vd = gi.get("variantInterpretation", {}).get("variationDescriptor", {})
                    g = vd.get("geneContext", {}).get("symbol")
                    if g:
                        genes.add(g)
                    v = vd.get("vcfRecord")
                    if v and g:
                        variants.append({"gene": g, "chrom": v["chrom"], "pos": int(v["pos"]), "ref": v["ref"], "alt": v["alt"],
                                         "state": vd.get("allelicState", {}).get("label")})
            if len(genes) != 1:
                continue
            feats = p.get("phenotypicFeatures", [])
            m = re.match(r"(PMID_\d+)", p["id"])
            cases.append({"id": p["id"], "publication": m.group(1) if m else p["id"], "gene": genes.pop(), "variants": variants,
                          "sex": (p.get("subject") or {}).get("sex"),
                          "observed": [f["type"]["id"] for f in feats if not f.get("excluded")],
                          "excluded": [f["type"]["id"] for f in feats if f.get("excluded")]})
    return cases, version


def case_link_rows(cases: list[dict], min_cases: int = 1) -> list[dict]:
    """One phenotype profile per gene from its published cases. A finding's
    frequency is the cases showing it over the cases in which it was looked
    for (present or explicitly absent), but never over fewer than half of
    the gene's cases, and smoothed so that one case is not certainty."""
    by_gene: dict[str, list[dict]] = {}
    for c in cases:
        by_gene.setdefault(c["gene"], []).append(c)
    rows = []
    for gene, cs in sorted(by_gene.items()):
        if len(cs) < min_cases:
            continue
        seen: dict[str, int] = {}
        absent: dict[str, int] = {}
        for c in cs:
            for t in set(c["observed"]):
                seen[t] = seen.get(t, 0) + 1
            for t in set(c["excluded"]):
                absent[t] = absent.get(t, 0) + 1
        for t, n in sorted(seen.items()):
            den = max(n + absent.get(t, 0), 0.5 * len(cs))
            rows.append({"gene": gene, "disease_id": f"CASES:{gene}", "disease_name": f"published cases with {gene} variants ({len(cs)})",
                         "moi": None, "validity": None, "link": "published cases", "hpo_id": t, "frequency": (n + 0.5) / (den + 1)})
    return rows


def ingest_cases(zip_path, bundle_root, version: str | None = None) -> dict:
    cases, release = read_phenopackets(zip_path)
    version = version or release
    rows = case_link_rows(cases)
    folder = Path(bundle_root) / "pheno_cases" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=LINK_SCHEMA), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["pheno_cases"], version, zip_path, len(rows),
                          {"key": "phenotype", "genes": len({r["gene"] for r in rows}), "cases": len(cases)})
