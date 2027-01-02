"""Derived somatic knowledge bundles.

generoles   gene -> tumour suppressor and/or oncogene, with the reason
oncogenic   protein changes already classified oncogenic, from ClinVar's
            oncogenicity field and accepted CIViC oncogenic evidence

Both are rebuilt from the other bundles, so they carry no data of their own
and stay inside the licence profile of their inputs.

The gene-role rules are provisional. They stand in for a curated cancer gene
list (COSMIC's census is not free for commercial use) and should be reviewed
or replaced by a curated open list before clinical use.
"""
from __future__ import annotations

import re
from pathlib import Path

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import find_bundles, write_manifest
from ..consequence import GeneModels
from ..registry import load_registry

CANCER_WORDS = re.compile(
    r"cancer|tumou?r|carcinoma|neoplas|polyposis|li-fraumeni|lynch|sarcoma|leukemia|lymphoma|blastoma|melanoma|"
    r"paraganglioma|pheochromocytoma|schwannomatosis|neurofibromatosis|tuberous sclerosis|cowden|hamartoma|"
    r"von hippel|peutz|gorlin|glioma|rhabdoid|birt-hogg|leiomyomatosis|exostos|dicer1", re.I)


def _paths(bundle_root) -> dict[str, str]:
    return {b["source"]: b["path"] for b in find_bundles(bundle_root)}


def build(bundle_root, version: str) -> dict:
    p = _paths(bundle_root)
    need = [s for s in ("civic", "clinvar", "genemodels") if s not in p and not (s == "genemodels" and "ensembl" in p)]
    if need:
        raise RuntimeError(f"missing bundles: {need}")
    models = p.get("ensembl") or p["genemodels"]
    con = duckdb.connect()
    roles: dict[str, dict] = {}

    def add(gene, role, why):
        r = roles.setdefault(gene, {"gene": gene, "tsg": False, "oncogene": False, "reasons": []})
        r[role] = True
        if why not in r["reasons"]:
            r["reasons"].append(why)

    civic = p["civic"]
    for gene, in con.execute(
            f"SELECT DISTINCT gene FROM read_parquet('{civic}') WHERE gene IS NOT NULL AND (match_type='lof' "
            "OR upper(profile) LIKE '% LOSS' OR significance='LOSS_OF_FUNCTION')").fetchall():
        add(gene, "tsg", "CIViC loss-of-function profile or evidence")
    for gene, in con.execute(
            f"SELECT DISTINCT gene FROM read_parquet('{civic}') WHERE gene IS NOT NULL AND "
            "(upper(profile) LIKE '% AMPLIFICATION' OR significance='GAIN_OF_FUNCTION')").fetchall():
        add(gene, "oncogene", "CIViC amplification profile or gain-of-function evidence")
    if "clingen" in p and "gencc" in p:
        for gene, diseases in con.execute(
                f"SELECT c.gene, g.diseases FROM read_parquet('{p['clingen']}') c JOIN read_parquet('{p['gencc']}') g USING (gene) "
                "WHERE c.hi_score = 3 AND g.best_classification IN ('Definitive','Strong')").fetchall():
            if diseases and CANCER_WORDS.search(diseases):
                add(gene, "tsg", "ClinGen haploinsufficiency established and a hereditary cancer syndrome in GenCC")
    role_rows = [{"gene": r["gene"], "tsg": r["tsg"], "oncogene": r["oncogene"], "reasons": "; ".join(r["reasons"])}
                 for r in sorted(roles.values(), key=lambda r: r["gene"])]
    reg = load_registry()
    f1 = Path(bundle_root) / "generoles" / version
    f1.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(role_rows, schema=pa.schema(
        [("gene", pa.string()), ("tsg", pa.bool_()), ("oncogene", pa.bool_()), ("reasons", pa.string())])),
        f1 / "data.parquet", compression="zstd")
    m1 = write_manifest(f1, reg["generoles"], version, civic, len(role_rows), {"key": "gene", "status": "provisional rules"})

    # --- known oncogenic protein changes -------------------------------------
    gm = GeneModels.load(models)
    known = []
    for chrom, pos, ref, alt, onc, vid in con.execute(
            f"SELECT chrom,pos,ref,alt,oncogenicity,variation_id FROM read_parquet('{p['clinvar']}') "
            "WHERE oncogenicity IN ('Oncogenic','Likely_oncogenic','Oncogenic/Likely_oncogenic')").fetchall():
        c = gm.annotate(chrom, pos, ref, alt)
        if c.gene and c.aa_change:
            known.append({"gene": c.gene, "protein_pos": c.protein_pos, "aa_change": c.aa_change, "consequence": c.consequence,
                          "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "source": "clinvar", "record": f"VCV{vid}",
                          "strength": "oncogenic" if onc == "Oncogenic" else "likely_oncogenic"})
    for gene, aa, rec, lvl, sig in con.execute(
            f"SELECT gene, aa_change, record, level, significance FROM read_parquet('{civic}') WHERE match_type='aa_sub' "
            "AND evidence_type='ONCOGENIC' AND direction='SUPPORTS' "
            # evidence items say ONCOGENICITY; assertions carry the class itself
            "AND significance IN ('ONCOGENICITY','ONCOGENIC','LIKELY_ONCOGENIC')").fetchall():
        m = re.fullmatch(r"[A-Z](\d+)(.)", aa)
        known.append({"gene": gene, "protein_pos": int(m[1]), "aa_change": aa,
                      "consequence": "stop_gained" if aa.endswith("*") else "missense",
                      "chrom": None, "pos": None, "ref": None, "alt": None, "source": "civic", "record": rec,
                      # an accepted assertion is CIViC's own classification; a single evidence item is weaker
                      "strength": "oncogenic" if rec.startswith("AID") and sig != "LIKELY_ONCOGENIC" else "likely_oncogenic"})
    f2 = Path(bundle_root) / "oncogenic" / version
    f2.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(known, schema=pa.schema(
        [("gene", pa.string()), ("protein_pos", pa.int32()), ("aa_change", pa.string()), ("consequence", pa.string()),
         ("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()),
         ("source", pa.string()), ("record", pa.string()), ("strength", pa.string())])),
        f2 / "data.parquet", compression="zstd")
    m2 = write_manifest(f2, reg["oncogenic"], version, p["clinvar"], len(known), {"key": "knowledge"})
    m3 = build_pathogenic_aa(bundle_root, version, gm=gm)
    m4 = build_lof_counts(bundle_root, version, gm=gm)
    return {"pathogenic_aa": {"rows": m3["rows"]}, "lofcounts": {"rows": m4["rows"]}, "generoles": {"rows": m1["rows"], "tsg": sum(r["tsg"] for r in role_rows), "oncogene": sum(r["oncogene"] for r in role_rows)},
            "oncogenic": {"rows": m2["rows"]}}


def build_pathogenic_aa(bundle_root, version: str, gm: GeneModels | None = None, clinvar_parquet=None, min_stars: int = 1) -> dict:
    """Protein changes of ClinVar pathogenic and likely pathogenic missense
    variants, for the germline PS1 and PM5 criteria. clinvar_parquet lets a
    benchmark build this from an older release than the one in the bundles."""
    from ..benchmark.temporal import CLASS_SQL
    p = _paths(bundle_root)
    gm = gm or GeneModels.load(p.get("ensembl") or p["genemodels"])
    src = str(clinvar_parquet or p["clinvar"])
    rows, benign = [], set()
    for chrom, pos, ref, alt, sig, stars, vid, cls in duckdb.sql(
            f"SELECT chrom,pos,ref,alt,clnsig,stars,variation_id,{CLASS_SQL.format(c='clnsig')} FROM read_parquet('{src}') "
            f"WHERE stars >= {int(min_stars)} AND length(ref) <= 3 AND length(alt) <= 3 AND {CLASS_SQL.format(c='clnsig')} IN ('P','B')").fetchall():
        c = gm.annotate(chrom, pos, ref, alt)
        if cls == "B":
            # residues with a benign missense change, for the PM1 hotspot test
            if c.consequence == "missense" and c.protein_pos:
                benign.add((c.gene, c.protein_pos))
            continue
        if c.consequence == "missense" and c.aa_change:
            rows.append({"gene": c.gene, "protein_pos": c.protein_pos, "aa_change": c.aa_change, "chrom": chrom, "pos": pos,
                         "ref": ref, "alt": alt, "record": f"VCV{vid}", "stars": stars,
                         "strength": "pathogenic" if sig.startswith("Pathogenic") and "Likely" not in sig else "likely_pathogenic"})
    folder = Path(bundle_root) / "pathogenic_aa" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=pa.schema(
        [("gene", pa.string()), ("protein_pos", pa.int32()), ("aa_change", pa.string()), ("chrom", pa.string()), ("pos", pa.int32()),
         ("ref", pa.string()), ("alt", pa.string()), ("record", pa.string()), ("stars", pa.int8()), ("strength", pa.string())])),
        folder / "data.parquet", compression="zstd")
    pq.write_table(pa.Table.from_pylist([{"gene": g, "protein_pos": n} for g, n in sorted(benign)], schema=pa.schema(
        [("gene", pa.string()), ("protein_pos", pa.int32())])), folder / "benign_residues.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["pathogenic_aa"], version, src, len(rows),
                          {"key": "knowledge", "min_stars": min_stars, "benign_missense_residues": len(benign), "clinvar_input": Path(src).parent.name})


def build_lof_counts(bundle_root, version: str, gm: GeneModels | None = None, clinvar_parquet=None, min_stars: int = 1) -> dict:
    """Per gene, how many loss-of-function variants ClinVar already holds as
    disease-causing, for the test of Abou Tayoun et al. 2018 (Table 1) of
    whether loss of function is a disease mechanism of the gene.

    pathogenic_lof   classified Pathogenic (not only Likely pathogenic) at
                     min_stars or more. The paper asks for variants that are
                     pathogenic "without PVS1"; ClinVar does not record which
                     criteria a submitter used, and Pathogenic is the stand-in,
                     because loss of function with rarity alone reaches only
                     Likely pathogenic.
    reported_lof     Pathogenic or Likely pathogenic.
    pathogenic_all   all the gene's Pathogenic or Likely pathogenic variants.
    lof_locations    distinct exons (and splice sites) the loss-of-function
                     variants lie in: the paper wants more than one.
    single_exon      the whole coding sequence lies in one exon (the paper's
                     exception to that).
    clinvar_parquet lets a benchmark count from an older release."""
    from ..benchmark.temporal import CLASS_SQL
    p = _paths(bundle_root)
    gm = gm or GeneModels.load(p.get("ensembl") or p["genemodels"])
    src = str(clinvar_parquet or p["clinvar"])
    genes: dict[str, dict] = {}
    for chrom, pos, ref, alt, sig in duckdb.sql(
            f"SELECT chrom,pos,ref,alt,clnsig FROM read_parquet('{src}') "
            f"WHERE stars >= {int(min_stars)} AND length(ref) <= 300 AND length(alt) <= 300 AND {CLASS_SQL.format(c='clnsig')} = 'P'").fetchall():
        c = gm.annotate(chrom, pos, ref, alt)
        if not c.gene:
            continue
        g = genes.setdefault(c.gene, {"gene": c.gene, "pathogenic_lof": 0, "reported_lof": 0, "pathogenic_all": 0, "where": set()})
        g["pathogenic_all"] += 1
        if c.lof_type and c.lof_type not in ("start_loss",):
            g["reported_lof"] += 1
            g["pathogenic_lof"] += sig.startswith("Pathogenic")      # Pathogenic, or Pathogenic/Likely_pathogenic across submitters
            g["where"].add(c.exon if c.exon and c.intron_offset is None else f"splice site near {pos // 20}")
    rows = []
    # one exon holding all of the coding sequence (GJB2 has two exons and codes in one): the paper's single-exon exception
    one_exon = {t.gene: len(getattr(t, "cds", None) or t.exons) == 1 for ts in gm.by_chrom.values() for t in ts}
    for g in sorted(genes.values(), key=lambda g: g["gene"]):
        t = one_exon.get(g["gene"])
        rows.append({"gene": g["gene"], "pathogenic_lof": int(g["pathogenic_lof"]), "reported_lof": g["reported_lof"],
                     "pathogenic_all": g["pathogenic_all"], "lof_locations": len(g["where"]),
                     "single_exon": bool(t)})
    folder = Path(bundle_root) / "lofcounts" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=pa.schema(
        [("gene", pa.string()), ("pathogenic_lof", pa.int32()), ("reported_lof", pa.int32()), ("pathogenic_all", pa.int32()),
         ("lof_locations", pa.int32()), ("single_exon", pa.bool_())])), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["lofcounts"], version, src, len(rows),
                          {"key": "gene", "min_stars": min_stars, "clinvar_input": Path(src).parent.name})
