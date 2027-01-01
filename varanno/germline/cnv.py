"""Inherited (constitutional) copy number variants, classified by the ACMG/ClinGen standard.

Riggs et al., Genet Med 2020;22:245 (doi:10.1038/s41436-019-0686-8). The part
of the standard that follows from the variant's position is scored: genomic
content (section 1), overlap with ClinGen's established dosage-sensitive and
dosage-insensitive genes and regions (section 2) and the number of genes
(section 3). Published cases, population frequency (section 4) and
inheritance and phenotype (section 5) are not scored, and every result says so.
"""
from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Optional

import pyarrow.parquet as pq
import yaml

_RULES = Path(__file__).with_name("cnv_rules.yaml")
NOT_SCORED = ("Scored from the variant's position only (sections 1 to 3 of the ACMG/ClinGen standard). Published cases and "
              "population frequency (section 4) and inheritance and the patient's phenotype (section 5) are not scored and can move the class.")


@lru_cache(maxsize=4)
def load_rules(path=None) -> dict:
    return yaml.safe_load(Path(path or _RULES).read_text(encoding="utf-8"))


def _chrom(c: str) -> str:
    c = str(c)
    c = c[3:] if c.lower().startswith("chr") else c
    return "MT" if c == "M" else c


# ---- reference data ----------------------------------------------------------

@dataclass
class Gene:
    gene: str
    chrom: str
    strand: str
    start: int
    end: int
    exons: list            # (start, end) in transcript order
    cds: list              # coding part of each coding exon, transcript order
    hi: Optional[int] = None
    ts: Optional[int] = None

    @property
    def coding_length(self) -> int:
        return sum(e - s + 1 for s, e in self.cds)


@dataclass
class Region:
    id: str
    name: str
    chrom: str
    start: int
    end: int
    hi: Optional[int]
    ts: Optional[int]


@dataclass
class Dosage:
    """Gene models with ClinGen dosage scores, ClinGen's curated regions, and known pathogenic positions."""
    genes: dict = field(default_factory=dict)            # chrom -> [Gene] sorted by start
    regions: dict = field(default_factory=dict)          # chrom -> [Region]
    pathogenic: dict = field(default_factory=dict)       # chrom -> sorted positions of ClinVar pathogenic small variants
    regions_loaded: bool = False

    @classmethod
    def load(cls, genemodels_parquet, clingen_parquet=None, regions_parquet=None, clinvar_parquet=None) -> "Dosage":
        scores = {}
        if clingen_parquet:
            scores = {r["gene"]: (r["hi_score"], r["ts_score"]) for r in pq.read_table(clingen_parquet).to_pylist()}
        d = cls()
        cols = ["gene", "chrom", "strand", "tx_start", "tx_end", "exon_starts", "exon_ends", "cds_starts", "cds_ends"]
        for r in pq.read_table(genemodels_parquet, columns=cols).to_pylist():
            order = (lambda x: x) if r["strand"] == "+" else (lambda x: list(reversed(x)))
            hi, ts = scores.get(r["gene"], (None, None))
            g = Gene(r["gene"], _chrom(r["chrom"]), r["strand"], r["tx_start"], r["tx_end"],
                     order(sorted(zip(r["exon_starts"], r["exon_ends"]))), order(sorted(zip(r["cds_starts"] or [], r["cds_ends"] or []))), hi, ts)
            d.genes.setdefault(g.chrom, []).append(g)
        for gs in d.genes.values():
            gs.sort(key=lambda g: g.start)
        if regions_parquet:
            d.regions_loaded = True
            for r in pq.read_table(regions_parquet).to_pylist():
                d.regions.setdefault(r["chrom"], []).append(Region(r["region"], r["name"], r["chrom"], r["start"], r["end"], r["hi_score"], r["ts_score"]))
        if clinvar_parquet:
            t = pq.read_table(clinvar_parquet, columns=["chrom", "pos", "clnsig", "stars"]).to_pylist()
            for r in t:
                if (r["clnsig"] or "").lower().replace(" ", "_") in ("pathogenic", "likely_pathogenic", "pathogenic/likely_pathogenic") and (r["stars"] or 0) >= 1:
                    d.pathogenic.setdefault(_chrom(r["chrom"]), []).append(r["pos"])
            for v in d.pathogenic.values():
                v.sort()
        return d

    def overlapping(self, chrom: str, a: int, b: int) -> list:
        return [g for g in self.genes.get(chrom, []) if g.start <= b and g.end >= a]

    def known_pathogenic_in(self, chrom: str, a: int, b: int) -> int:
        from bisect import bisect_left, bisect_right
        v = self.pathogenic.get(chrom, [])
        return bisect_right(v, b) - bisect_left(v, a)


# ---- the variant against one gene ----------------------------------------------

def _overlap(segments, a: int, b: int) -> list:
    return [(max(s, a), min(e, b)) for s, e in segments if s <= b and e >= a]


def gene_part(g: Gene, a: int, b: int) -> dict:
    """How the interval a..b sits on the gene: whole, its 5' end, its 3' end, or inside it."""
    five = a <= g.start if g.strand == "+" else b >= g.end
    three = b >= g.end if g.strand == "+" else a <= g.start
    coding = _overlap(g.cds, a, b)
    hit_exons = [i for i, (s, e) in enumerate(g.exons) if s <= b and e >= a]
    hit_cds = [i for i, (s, e) in enumerate(g.cds) if s <= b and e >= a]
    return {"where": "whole" if five and three else "five_prime" if five else "three_prime" if three else "inside",
            "coding_bases": sum(e - s + 1 for s, e in coding), "exons": hit_exons, "coding_exons": hit_cds,
            "only_last_coding_exon": bool(hit_cds) and hit_cds == [len(g.cds) - 1],
            "first_coding_exon": 0 in hit_cds,
            "whole_exons_only": all(a <= g.exons[i][0] and b >= g.exons[i][1] for i in hit_exons)}


@dataclass
class Evidence:
    code: str
    points: float
    detail: str


def _loss_gene(g: Gene, a: int, b: int, d: Dosage, r: dict) -> Optional[Evidence]:
    """Section 2 evidence from one established haploinsufficient gene."""
    p, L = gene_part(g, a, b), r["loss"]
    if p["where"] == "whole":
        return Evidence("2A", L["2A_complete_overlap"], f"whole of {g.gene}, an established haploinsufficient gene, is deleted")
    if p["where"] == "five_prime":
        if p["coding_bases"]:
            return Evidence("2C-1", L["2C1_five_prime_coding"], f"the 5' end of {g.gene} with coding sequence is deleted (established haploinsufficient gene)")
        return Evidence("2C-2", L["2C2_five_prime_utr_only"], f"only the 5' untranslated part of {g.gene} is deleted")
    if p["where"] == "three_prime":
        if not p["coding_bases"]:
            return Evidence("2D-1", L["2D1_three_prime_utr_only"], f"only the 3' untranslated part of {g.gene} is deleted")
        if p["only_last_coding_exon"]:
            s, e = g.cds[-1]
            n = d.known_pathogenic_in(g.chrom, min(s, e), max(s, e))
            if n:
                return Evidence("2D-2", L["2D2_last_exon_with_known_pathogenic"], f"only the last coding exon of {g.gene} is deleted; ClinVar has {n} pathogenic variants in that exon")
            return Evidence("2D-3", L["2D3_last_exon_without_known_pathogenic"], f"only the last coding exon of {g.gene} is deleted; no pathogenic variant is known in that exon")
        return Evidence("2D-4", L["2D4_three_prime_more_exons"], f"the 3' end of {g.gene} including exons before the last is deleted")
    # both breakpoints inside the gene
    E = L["2E_intragenic"]
    if not p["coding_bases"]:
        return Evidence("2E", 0.0, f"the deletion lies inside {g.gene} but removes no coding sequence")
    frac = p["coding_bases"] / max(1, g.coding_length)
    if p["first_coding_exon"]:
        return Evidence("2E", E["removes_start"], f"deletion inside {g.gene} removes the first coding exon (start of translation); another start may be used: review")
    if p["coding_bases"] % 3 and not p["only_last_coding_exon"] and p["whole_exons_only"]:
        return Evidence("2E", E["frameshift_nmd"], f"deletion inside {g.gene} removes {len(p['coding_exons'])} coding exon(s) out of frame; decay of the transcript is expected")
    pts = E["large_without_nmd"] if frac > E["small_fraction"] else E["small_without_nmd"]
    why = "in frame" if p["coding_bases"] % 3 == 0 else "out of frame in the last coding exon or with a breakpoint inside an exon"
    return Evidence("2E", pts, f"deletion inside {g.gene} removes {frac:.0%} of the coding sequence, {why}; no decay is assumed")


def _gain_gene(g: Gene, a: int, b: int, r: dict) -> Optional[Evidence]:
    """Section 2 evidence for a gain from one established haploinsufficient gene with a breakpoint inside it."""
    p = gene_part(g, a, b)
    if p["where"] == "whole":
        return Evidence("2H", 0.0, f"{g.gene} (haploinsufficient) is wholly inside the gain: no evidence by itself")
    if p["where"] == "inside":
        if p["coding_bases"] and p["coding_bases"] % 3 and p["whole_exons_only"] and not p["only_last_coding_exon"] and not p["first_coding_exon"]:
            return Evidence("2I", r["gain"]["2I_intragenic_presumed_tandem_frameshift"],
                            f"duplication inside {g.gene} of {len(p['coding_exons'])} coding exon(s), out of frame if in tandem (tandem position presumed, not shown)")
        return Evidence("2I", 0.0, f"duplication inside {g.gene} (haploinsufficient): in frame or of unclear effect")
    return Evidence("2J", 0.0, f"one breakpoint of the gain is inside {g.gene} (haploinsufficient); counts only with a matching, specific phenotype (2K)")


# ---- classification ----------------------------------------------------------------

def _class(points: float, r: dict) -> str:
    c = r["classes"]
    if points >= c["pathogenic"]:
        return "Pathogenic"
    if points >= c["likely_pathogenic"]:
        return "Likely pathogenic"
    if points <= c["benign"]:
        return "Benign"
    if points <= c["likely_benign"]:
        return "Likely benign"
    return "Uncertain significance"


def classify(chrom: str, start: int, end: int, kind: str, d: Dosage, rules: Optional[dict] = None) -> dict:
    """kind is 'loss' or 'gain'; start and end are 1-based and inclusive, GRCh38."""
    r = rules or load_rules()
    chrom = _chrom(chrom)
    if kind not in ("loss", "gain"):
        raise ValueError(f"kind must be loss or gain, got {kind!r}")
    R, est, unlikely = r[kind], r["established_score"], r["unlikely_score"]
    score = (lambda x: x.hi) if kind == "loss" else (lambda x: x.ts)
    genes = d.overlapping(chrom, start, end)
    ev: list[Evidence] = []
    notes: list[str] = []
    in_known_region = any(score(x) == est and x.start <= end and x.end >= start for x in d.regions.get(chrom, []))
    if genes:
        ev.append(Evidence("1A", 0.0, f"{len(genes)} protein-coding gene(s) overlap"))
    elif in_known_region:
        ev.append(Evidence("1A", 0.0, "no protein-coding gene overlaps, but an established dosage-sensitive region does (a known functional element)"))
    else:
        ev.append(Evidence("1B", R["1B_no_genes"], "no protein-coding gene (MANE Select) overlaps; other functional elements are not checked"))
    # section 2: established dosage-sensitive genes and regions; the strongest single finding counts
    found: list[Evidence] = []
    for reg in d.regions.get(chrom, []):
        if reg.start > end or reg.end < start:
            continue
        inside_cnv = start <= reg.start and end >= reg.end
        if score(reg) == est:
            word = "haploinsufficient" if kind == "loss" else "triplosensitive"
            if inside_cnv:
                found.append(Evidence("2A", R["2A_complete_overlap"], f"whole of the established {word} region {reg.name} ({reg.id}) is included"))
            else:
                share = (min(end, reg.end) - max(start, reg.start) + 1) / (reg.end - reg.start + 1)
                found.append(Evidence("2B", 0.0, f"overlaps {share:.0%} of the established {word} region {reg.name} ({reg.id}); whether the critical gene or part is included needs review"))
        elif score(reg) == unlikely:
            if reg.start <= start and reg.end >= end:
                broken = [g.gene for g in genes if not (start <= g.start and end >= g.end)]
                if kind == "loss":
                    found.append(Evidence("2F", R["2F_within_benign_region"], f"lies wholly inside {reg.name} ({reg.id}), where ClinGen finds dosage sensitivity unlikely"))
                elif not broken:
                    found.append(Evidence("2D", R["2D_within_benign_region_no_gene_interrupted"], f"lies wholly inside {reg.name} ({reg.id}), where ClinGen finds dosage sensitivity unlikely, and interrupts no gene"))
                else:
                    found.append(Evidence("2E", 0.0, f"lies inside the benign region {reg.name} ({reg.id}) but a breakpoint may interrupt {', '.join(broken[:3])}"))
            else:
                found.append(Evidence("2G", 0.0, f"overlaps the benign region {reg.name} ({reg.id}) but includes more"))
    for g in genes:
        if kind == "loss" and g.hi == est:
            found.append(_loss_gene(g, start, end, d, r))
        elif kind == "gain":
            if g.ts == est and start <= g.start and end >= g.end:
                found.append(Evidence("2A", R["2A_complete_overlap"], f"whole of {g.gene}, an established triplosensitive gene, is included"))
            elif g.hi == est:
                found.append(_gain_gene(g, start, end, r))
        if kind == "loss" and g.hi == r["recessive_score"]:
            notes.append(f"{g.gene}: ClinGen lists an autosomal recessive condition; a heterozygous deletion is carrier status.")
    best_pos = max((e for e in found if e.points > 0), key=lambda e: e.points, default=None)
    best_neg = min((e for e in found if e.points < 0), key=lambda e: e.points, default=None)
    if best_pos and best_neg:
        notes.append("Conflict: the variant lies in a region ClinGen finds dosage-insensitive yet affects an established dosage-sensitive gene. Review by hand.")
    for e in found:
        if e is best_pos or e is best_neg:
            ev.append(e)
        else:
            ev.append(Evidence(e.code, 0.0, e.detail + (" (not added: only the strongest finding of section 2 counts)" if e.points else "")))
    n = len(genes)
    pts = next((p for least, p in R["gene_number"] if n >= least), 0.0)
    ev.append(Evidence("3", pts, f"{n} protein-coding gene(s) wholly or partly included"))
    if not d.regions_loaded:
        notes.append("ClinGen's curated regions were not loaded: recurrent deletion and duplication regions and benign regions were not checked.")
    if chrom in ("X", "Y"):
        notes.append("On a sex chromosome: the effect depends on the patient's sex, which is not used here.")
    total = round(sum(e.points for e in ev), 2)
    limit = r.get("genes_listed", 30)
    return {"chrom": chrom, "start": start, "end": end, "size": end - start + 1, "type": kind, "points": total, "class": _class(total, r),
            "genes": len(genes), "gene_names": [g.gene for g in genes[:limit]] + ([f"and {n - limit} more"] if n > limit else []),
            "dosage_genes": sorted(g.gene for g in genes if score(g) == est or (kind == "gain" and g.hi == est)),
            "dosage_regions": [x.name for x in d.regions.get(chrom, []) if score(x) == est and x.start <= end and x.end >= start],
            "evidence": [{"code": e.code, "points": e.points, "detail": e.detail} for e in ev], "notes": notes}


# ---- input -----------------------------------------------------------------------------

_LOSS, _GAIN = {"DEL", "LOSS", "DELETION"}, {"DUP", "GAIN", "DUPLICATION", "AMP"}


class SampleNotFound(ValueError):
    pass


def read_cnvs(path, sample: Optional[str] = None) -> tuple[list[dict], dict]:
    """(variants, counts). Reads a structural variant VCF (<DEL>, <DUP>, <CNV> with a copy number;
    plain or gzipped) or a table of chrom, start, end, type (BED-style: start counted from 0)."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    out, skipped = [], {}
    with opener(path, "rt", encoding="utf-8") as fh:
        lines = [l.rstrip("\r\n") for l in fh if l.strip()]
    if any(l.startswith("##fileformat=VCF") for l in lines[:5]):
        col = None
        for l in lines:
            if l.startswith("##"):
                continue
            f = l.split("\t")
            if l.startswith("#CHROM"):
                names = f[9:]
                if sample and sample not in names:
                    raise SampleNotFound(f"sample {sample!r} is not in {path.name} (samples: {', '.join(names)})")
                col = 9 + (names.index(sample) if sample else 0) if names else None
                continue
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in f[7].split(";"))
            alt = f[4].strip("<>").upper()
            svtype = (info.get("SVTYPE") or alt).upper()
            fmt = dict(zip(f[8].split(":"), f[col].split(":"))) if col is not None and len(f) > col else {}
            gt = fmt.get("GT", "")
            if gt and set(re.split(r"[/|]", gt)) <= {"0", "."}:
                skipped["not carried by the sample"] = skipped.get("not carried by the sample", 0) + 1
                continue
            cn = fmt.get("CN") or info.get("CN")
            kind = "loss" if svtype in _LOSS or alt.startswith("DEL") else "gain" if svtype in _GAIN or alt.startswith("DUP") else None
            if kind is None and svtype == "CNV" and cn and cn.isdigit():
                kind = "loss" if int(cn) < 2 else "gain" if int(cn) > 2 else None
            if kind is None:
                skipped[f"type {svtype} not read"] = skipped.get(f"type {svtype} not read", 0) + 1
                continue
            start = int(f[1]) + 1          # the VCF position is the base before the event
            end = int(info["END"]) if info.get("END") else start + abs(int(info.get("SVLEN", "0").split(",")[0])) - 1
            if end < start:
                skipped["no end position"] = skipped.get("no end position", 0) + 1
                continue
            out.append({"id": f[2] if f[2] != "." else f"{f[0]}:{start}-{end}", "chrom": f[0], "start": start, "end": end, "type": kind,
                        "copies": int(cn) if cn and cn.isdigit() else None, "genotype": gt or None, "filter": f[6]})
    else:
        for l in lines:
            if l.startswith(("#", "track", "browser")):
                continue
            f = re.split(r"[\t ]+", l)
            if len(f) < 4 or not f[1].isdigit():
                continue                    # a header row
            word = f[3].strip("<>").upper()
            kind = "loss" if word in _LOSS else "gain" if word in _GAIN else None
            if kind is None:
                skipped[f"type {f[3]} not read"] = skipped.get(f"type {f[3]} not read", 0) + 1
                continue
            out.append({"id": f"{f[0]}:{int(f[1]) + 1}-{f[2]}", "chrom": f[0], "start": int(f[1]) + 1, "end": int(f[2]), "type": kind,
                        "copies": None, "genotype": None, "filter": None})
    return out, skipped


_ORDER = ["Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign"]


def classify_file(path, bundle_root, sample: Optional[str] = None, rules_path=None) -> dict:
    from ..bundle import find_bundles
    b = find_bundles(bundle_root)
    p = {x["source"]: x["path"] for x in b}
    models = next((x["path"] for x in b if "/genemodels/" in x["path"]), None)
    if not models:
        raise ValueError("copy number variants need the gene models bundle")
    d = Dosage.load(models, p.get("clingen"), p.get("clingen_regions"), p.get("clinvar"))
    rules = load_rules(rules_path)
    cnvs, skipped = read_cnvs(path, sample)
    rows = [v | classify(v["chrom"], v["start"], v["end"], v["type"], d, rules) | {"chrom": _chrom(v["chrom"])} for v in cnvs]
    rows.sort(key=lambda r: (_ORDER.index(r["class"]), -r["size"]))
    counts: dict = {}
    for r in rows:
        counts[r["class"]] = counts.get(r["class"], 0) + 1
    return {"file": Path(path).name, "rules_version": str(rules["version"]), "variants": len(rows), "classes": counts, "not_read": skipped,
            "clingen_dosage_loaded": "clingen" in p, "clingen_regions_loaded": "clingen_regions" in p,
            "note": NOT_SCORED, "cnvs": rows}
