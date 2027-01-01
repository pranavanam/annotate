"""Copy number changes and gene fusions: read the caller's file, match CIViC, tier.

Readers are thin: each turns one caller's table into the same plain events,
so another caller is one more reader. Copy number: CNVkit (.cns, .call.cns)
and GATK ModelSegments (.called.seg, .modelFinal.seg). Fusions: Arriba
(fusions.tsv) and STAR-Fusion (star-fusion.fusion_predictions*.tsv).
Thresholds are in rules.yaml under `copy_number` and `fusions`.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Iterable, Optional

import pyarrow.parquet as pq

from .engine import _AMP, _ORDER, Knowledge, TierResult, tumour_match


def _chrom(c: str) -> str:
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


def _table(path) -> tuple[list[str], list[list[str]]]:
    """Header and rows of a tab-separated file; '@' lines (GATK) and '##' lines are skipped."""
    header, rows = None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith(("@", "##")):
                continue
            f = line.split("\t")
            if header is None:
                header = [h.lstrip("#").strip() for h in f]
            else:
                rows.append(f)
    if header is None:
        raise ValueError(f"{path} is empty")
    return header, rows


def _num(x: Optional[str]) -> Optional[float]:
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ---- copy number -----------------------------------------------------------

def read_segments(path) -> tuple[str, list[dict]]:
    """(caller, segments). A segment: chrom, start, end, log2, and cn where the caller gives absolute copies."""
    h, rows = _table(path)
    low = [x.lower() for x in h]
    col = lambda *names: next((low.index(n) for n in names if n in low), None)
    if "contig" in low and col("mean_log2_copy_ratio", "log2_copy_ratio_posterior_50") is not None:
        caller, c, s, e, l2, cn = "GATK ModelSegments", col("contig"), col("start"), col("end"), col("mean_log2_copy_ratio", "log2_copy_ratio_posterior_50"), None
        named = None
    elif "chromosome" in low and "log2" in low:
        caller, c, s, e, l2, cn = "CNVkit", col("chromosome"), col("start"), col("end"), col("log2"), col("cn")
        named = col("gene")
    else:
        raise ValueError(f"{Path(path).name}: not a CNVkit or GATK segment file (columns: {', '.join(h[:8])})")
    out = []
    for f in rows:
        v = _num(f[l2])
        if v is None:
            continue
        copies = _num(f[cn]) if cn is not None and cn < len(f) else None
        out.append({"chrom": _chrom(f[c]), "start": int(float(f[s])), "end": int(float(f[e])), "log2": v,
                    "cn": int(copies) if copies is not None else None,
                    # the genes the caller itself places in the segment, used to check the genome build
                    "genes": [g for g in f[named].split(",") if g and g != "-"] if named is not None and named < len(f) else []})
    return caller, out


def build_check(segments: list[dict], spans: dict) -> tuple[int, int]:
    """(genes checked, genes that agree). The first and the last gene the caller
    names in each segment are compared with where this genome build (GRCh38)
    puts them. Genes in the middle of a long segment agree on any build, so only
    the ones at the edges are telling: on the right build they all touch the
    segment, on another build (GRCh37) many have moved out of it."""
    checked = agree = 0
    for s in segments:
        known = [spans[g] for g in s.get("genes") or [] if g in spans and spans[g][0] == s["chrom"]]
        for span in (known[:1] + known[-1:] if len(known) > 1 else known):
            checked += 1
            agree += span[1] <= s["end"] and span[2] >= s["start"]
    return checked, agree


def _same_build(segments: list[dict], spans: dict, name: str, rules: dict) -> Optional[str]:
    """None if the file cannot be checked, otherwise a sentence for the notes. Raises when the file is on another build."""
    cfg = rules["copy_number"].get("build_check", {})
    checked, agree = build_check(segments, spans)
    if checked < cfg.get("min_genes", 20):
        return None
    if agree / checked < cfg.get("min_agreement", 0.95):
        raise ValueError(f"{name}: only {agree} of {checked} genes named in the file lie where GRCh38 puts them, so the file "
                         "looks to be on another genome build (GRCh37/hg19?). Copy number is read by position: re-run the caller on GRCh38.")
    return f"Genome build check: {agree} of {checked} genes named by the caller lie where GRCh38 puts them."


def gene_spans(genemodels_parquet) -> dict[str, tuple[str, int, int]]:
    t = pq.read_table(genemodels_parquet, columns=["gene", "chrom", "tx_start", "tx_end"]).to_pylist()
    return {r["gene"]: (_chrom(r["chrom"]), r["tx_start"], r["tx_end"]) for r in t}


def tumour_copies(log2: float, purity: float, ploidy: float = 2.0) -> float:
    """Copies in the tumour cells behind a measured log2 ratio, for a sample
    that is `purity` tumour and the rest normal diploid cells. The ratio is
    taken against a diploid reference, as CNVkit and GATK centre it, with the
    tumour's average ploidy moving that centre."""
    mix = purity * ploidy + (1 - purity) * 2
    return max(0.0, (2 ** log2 * mix - (1 - purity) * 2) / purity)


def apply_purity(segments: list[dict], purity: float, ploidy: float = 2.0) -> list[dict]:
    """Give each segment the tumour's own copies where the caller gave none."""
    if not 0.1 <= purity <= 1:
        raise ValueError("purity must be between 0.1 and 1")
    return [s if s["cn"] is not None else s | {"cn": int(round(tumour_copies(s["log2"], purity, ploidy))), "cn_from_purity": True} for s in segments]


def copy_number_events(segments: list[dict], spans: dict, rules: dict) -> list[dict]:
    """Gene-level amplifications and deep deletions. A gene is amplified when
    amplified segments cover at least the set fraction of it, and deleted when
    a deep-deletion segment touches it at all (a partial deletion breaks it)."""
    cfg = rules["copy_number"]
    by: dict[str, list[dict]] = {}
    for s in segments:
        amp = s["cn"] >= cfg["amplification_min_copies"] if s["cn"] is not None else s["log2"] >= cfg["amplification_min_log2"]
        dele = s["cn"] == 0 if s["cn"] is not None else s["log2"] <= cfg["deep_deletion_max_log2"]
        if dele and s["chrom"] in ("X", "Y") and (s["cn"] is None or s.get("cn_from_purity")):
            # One X and one Y are normal in a male, and no Y in a female: a low
            # ratio there says nothing about a deletion unless the caller, who
            # knows the sex, gives the copies itself.
            dele = False
        if amp or dele:
            by.setdefault(s["chrom"], []).append(s | {"kind": "amplification" if amp else "deletion"})
    events = []
    for gene, (c, a, b) in spans.items():
        hits = [s for s in by.get(c, []) if s["start"] <= b and s["end"] >= a]
        for kind in ("amplification", "deletion"):
            hs = [s for s in hits if s["kind"] == kind]
            if not hs:
                continue
            covered = sum(min(b, s["end"]) - max(a, s["start"]) + 1 for s in hs) / (b - a + 1)
            if kind == "amplification" and covered < cfg["amplification_min_gene_fraction"]:
                continue
            best = max(hs, key=lambda s: s["log2"]) if kind == "amplification" else min(hs, key=lambda s: s["log2"])
            events.append({"type": kind, "gene": gene, "log2": round(best["log2"], 3), "copies": best["cn"],
                           "gene_fraction": round(min(1.0, covered), 2), "where": f"chr{c}:{best['start']}-{best['end']}"})
    return events


# ---- fusions ---------------------------------------------------------------

def _gene(x: str) -> str:
    return x.split("^")[0].strip()


def read_fusions(path) -> tuple[str, list[dict]]:
    """(caller, fusions). A fusion: gene5, gene3, breakpoints, supporting reads, in_frame (None if the caller does not say)."""
    h, rows = _table(path)
    low = [x.lower() for x in h]
    g = lambda f, name: f[low.index(name)] if name in low and low.index(name) < len(f) else None
    out = []
    if "gene1" in low and "breakpoint1" in low:
        caller = "Arriba"
        for f in rows:
            reads = sum(int(_num(g(f, k)) or 0) for k in ("split_reads1", "split_reads2", "discordant_mates"))
            frame = (g(f, "reading_frame") or ".").lower()
            out.append({"gene5": g(f, "gene1"), "gene3": g(f, "gene2"), "breakpoint5": g(f, "breakpoint1"), "breakpoint3": g(f, "breakpoint2"),
                        "reads": reads, "confidence": g(f, "confidence"),
                        "in_frame": True if frame == "in-frame" else False if frame in ("out-of-frame", "stop-codon") else None})
    elif "fusionname" in low and "leftgene" in low:
        caller = "STAR-Fusion"
        for f in rows:
            reads = int(_num(g(f, "junctionreadcount")) or 0) + int(_num(g(f, "spanningfragcount")) or 0)
            frame = (g(f, "prot_fusion_type") or ".").upper()
            out.append({"gene5": _gene(g(f, "leftgene")), "gene3": _gene(g(f, "rightgene")), "breakpoint5": g(f, "leftbreakpoint"),
                        "breakpoint3": g(f, "rightbreakpoint"), "reads": reads, "confidence": None,
                        "in_frame": True if frame == "INFRAME" else False if frame == "FRAMESHIFT" else None})
    else:
        raise ValueError(f"{Path(path).name}: not an Arriba or STAR-Fusion file (columns: {', '.join(h[:8])})")
    return caller, out


def fusion_events(fusions: list[dict], rules: dict) -> tuple[list[dict], int]:
    """Fusions that pass the support settings, and how many were left out."""
    cfg = rules["fusions"]
    keep, dropped = [], 0
    for f in fusions:
        named = all(x and not re.search(r"[(),]", x) for x in (f["gene5"], f["gene3"]))     # Arriba writes 'GENE(123),GENE2(456)' for intergenic ends
        if not named or f["reads"] < cfg["min_supporting_reads"] or (f["confidence"] or "").lower() in cfg["drop_confidence"]:
            dropped += 1
            continue
        keep.append({"type": "fusion"} | f)
    return keep, dropped


# ---- CIViC -----------------------------------------------------------------

_PAIR = re.compile(r"^([A-Za-z0-9\-]+)::([A-Za-z0-9\-]+)(?: Fusion)?$")


def parse_structural_profile(name: str, named: Optional[dict] = None) -> Optional[dict]:
    """How a CIViC profile names a copy number change or a fusion; None for anything else,
    and for combined profiles ('BCR::ABL1 Fusion AND ABL1 T315I'), which need both parts.
    named: profile names (lower case) of rearrangements inside one gene that the rules know, such as 'egfr viii'."""
    name = name.strip()
    if named and name.lower() in named:
        return {"type": "rearrangement", "name": named[name.lower()]}
    if re.search(r"\s(AND|OR|NOT)\s", name):
        return None
    if m := _PAIR.match(name):
        a, b = m[1], m[2]
        return {"type": "fusion", "gene5": None if a == "v" else a, "gene3": None if b == "v" else b}
    gene, _, what = name.partition(" ")
    what = what.strip().lower()
    if what in ("fusion", "fusions", "rearrangement"):
        return {"type": "fusion", "either": gene}
    if what == "amplification":
        return {"type": "amplification", "gene": gene}
    if what in ("deletion", "loss", "homozygous deletion", "copy number loss"):
        return {"type": "deletion", "gene": gene, "loose": what == "loss"}
    return None


def named_rearrangements(rules: dict) -> dict:
    """CIViC profile name (lower case) -> the name the rules give the rearrangement."""
    return {p.lower(): n["name"] for n in rules.get("structural_variants", {}).get("named", []) for p in n["profiles"]}


def name_rearrangement(event: dict, rules: dict) -> Optional[str]:
    """The known name of a rearrangement inside one gene (EGFR vIII, MET exon 14 skipping), if the rules list it."""
    for n in rules.get("structural_variants", {}).get("named", []):
        if event.get("gene") == n["gene"] and event.get("kind") == n["kind"] and event.get("exons_hit") == list(range(n["exons"][0], n["exons"][1] + 1)):
            return n["name"]
    return None


def load_structural_evidence(civic_parquet, rules: Optional[dict] = None) -> list[dict]:
    out = []
    named = named_rearrangements(rules) if rules else None
    for r in pq.read_table(civic_parquet).to_pylist():
        # a named rearrangement can also be reached by small variants (MET exon 14 skipping), so CIViC files it elsewhere
        if r.get("match_type") != "other" and not (named and (r["profile"] or "").strip().lower() in named):
            continue
        p = parse_structural_profile(r["profile"] or "", named)
        if p:
            out.append(r | {"sv": p})
    return out


def _matches(event: dict, p: dict) -> Optional[str]:
    if event["type"] != p["type"]:
        return None
    if p["type"] == "rearrangement":
        return "exact" if event.get("named") and event["named"] == p["name"] else None
    if p["type"] != "fusion":
        if p["gene"] != event["gene"]:
            return None
        return "loss" if p.get("loose") else "exact"
    if "either" in p:
        return "gene" if p["either"] in (event["gene5"], event["gene3"]) else None
    if p["gene5"] and p["gene3"]:
        return "exact" if (p["gene5"], p["gene3"]) == (event["gene5"], event["gene3"]) else None
    if p["gene3"]:
        return "partner" if p["gene3"] == event["gene3"] else None
    return "partner" if p["gene5"] == event["gene5"] else None


def tier_event(event: dict, evidence: Iterable[dict], kb: Knowledge, rules: dict, tumour_type: Optional[str]) -> TierResult:
    cfg = rules["tiers"]
    patient = kb.diseases.resolve(tumour_type) if kb.diseases is not None else None
    if event["type"] == "fusion" and event.get("in_frame") is False and not rules["fusions"]["out_of_frame_counts"]:
        return TierResult("III", "the caller reads this fusion as out of frame: evidence for the fusion is not applied")
    scored = []
    for r in evidence:
        how = _matches(event, r["sv"])
        if how is None or r["evidence_type"] not in cfg["evidence_types"] or r["direction"] != "SUPPORTS":
            continue
        same, how_same = (True, None) if tumour_type is None else tumour_match(kb, tumour_type, patient, r, cfg)
        if r["kind"] == "assertion" and r["amp_level"] in _AMP:
            t = _AMP[r["amp_level"]]
            if not same and t.startswith("I-"):
                t = "II-C"
        else:
            t = (cfg["same_tumour"] if same else cfg["other_tumour"]).get(r["level"])
        if t is None:
            continue
        scored.append((_ORDER.index(t), 0 if how == "exact" else 1, -(r["rating"] or 0),
                       {"record": r["record"], "tier": t, "match": how, "profile": r["profile"], "type": r["evidence_type"],
                        "significance": r["significance"], "disease": r["disease"], "therapies": r["therapies"], "level": r["level"],
                        "same_tumour": same if tumour_type else None, "tumour_match": how_same, "link": r["link"]}))
    if not scored:
        if event["type"] == "rearrangement" and not event.get("named"):
            return TierResult("III", "a rearrangement of the gene that is not a known fusion or a named rearrangement: evidence for fusions of the gene is not applied")
        return TierResult("III", "no matched clinical evidence")
    scored.sort(key=lambda s: s[:3])
    best = scored[0][3]
    basis = f"{best['record']}: {best['profile']}, {best['significance']}" + (f" to {best['therapies']}" if best["therapies"] else "") + f" in {best['disease']}"
    if tumour_type is None:
        basis += " (best tier in any tumour type; no tumour type given)"
    if event.get("from") == "DNA" and event["type"] == "fusion":
        basis += {True: " (found in DNA; predicted in frame)", False: " (found in DNA; PREDICTED OUT OF FRAME from the exons either side: confirm by RNA before acting on it)",
                  None: " (found in DNA; reading frame not predictable: confirm by RNA)"}[event.get("predicted_in_frame")]
    if best["match"] == "loss":
        basis += " (CIViC says 'loss', which can mean lost expression rather than a deleted gene: confirm)"
    return TierResult(best["tier"], basis, [s[3] for s in scored[:25]])


def breakpoints_off_gene(fusions: list[dict], spans: dict, slack: int = 100000) -> tuple[int, int]:
    """(breakpoints checked, breakpoints outside their gene). A breakpoint is
    checked when its gene is known and on the same chromosome; slack allows for
    breaks a little way up or downstream of the gene."""
    checked = off = 0
    for f in fusions:
        for gene, bp in ((f["gene5"], f.get("breakpoint5")), (f["gene3"], f.get("breakpoint3"))):
            span = spans.get(gene)
            try:
                chrom, pos = str(bp).split(":")[:2]
                pos = int(pos)
            except (ValueError, AttributeError):
                continue
            if span is None or _chrom(chrom) != span[0]:
                continue
            checked += 1
            off += not (span[1] - slack <= pos <= span[2] + slack)
    return checked, off


def annotate_events(kb: Knowledge, civic_parquet, rules: dict, tumour_type: Optional[str], genemodels_parquet=None,
                    cnv_path=None, fusion_path=None, roles: Optional[dict] = None,
                    purity: Optional[float] = None, ploidy: float = 2.0,
                    sv_path=None, tumour: Optional[str] = None, normal: Optional[str] = None) -> dict:
    """Events worth a reviewer's eye: every fusion that passes, copy number
    changes of genes that have evidence or a matching cancer role, and
    rearrangements of such genes found in DNA."""
    evidence = load_structural_evidence(civic_parquet, rules) if civic_parquet else []
    roles = roles or {}
    out: dict = {"events": [], "notes": []}
    if cnv_path:
        caller, segs = read_segments(cnv_path)
        if purity is not None:
            segs = apply_purity(segs, purity, ploidy)
        spans = gene_spans(genemodels_parquet)
        build_note = _same_build(segs, spans, Path(cnv_path).name, rules)
        out["notes"].append(build_note or "Genome build check: the copy number file names no genes, so it could not be checked that it is on GRCh38.")
        events = copy_number_events(segs, spans, rules)
        kept = 0
        for e in events:
            t = tier_event(e, evidence, kb, rules, tumour_type)
            role = roles.get(e["gene"], {})
            fits = (e["type"] == "amplification" and role.get("oncogene")) or (e["type"] == "deletion" and role.get("tsg"))
            if t.records or fits:
                e |= {"tier": t.tier, "tier_basis": t.basis, "records": t.records,
                      "role_note": ("amplified oncogene" if e["type"] == "amplification" else "deleted tumour suppressor") if fits else None}
                out["events"].append(e)
                kept += 1
        out["copy_number"] = {"caller": caller, "file": Path(cnv_path).name, "segments": len(segs), "genes_amplified_or_deleted": len(events), "listed": kept}
        out["copy_number"] |= {"purity": purity, "ploidy": ploidy if purity is not None else None}
        out["notes"].append((f"Copy number: copies were worked out for a tumour fraction of {purity} and ploidy {ploidy} where the caller gave none. "
                             if purity is not None else
                             "Copy number: no tumour purity was given, so the thresholds apply to the caller's values as written and a true "
                             "amplification or deletion in an impure sample can be missed. ")
                            + "Only genes with curated evidence or a matching cancer role are listed. Deletions on chromosomes X and Y "
                              "are listed only when the caller itself gives the copies, because the expected number depends on the patient's sex.")
    if fusion_path:
        caller, fus = read_fusions(fusion_path)
        events, dropped = fusion_events(fus, rules)
        for e in events:
            t = tier_event(e, evidence, kb, rules, tumour_type)
            e |= {"tier": t.tier, "tier_basis": t.basis, "records": t.records}
            out["events"].append(e)
        out["fusions"] = {"caller": caller, "file": Path(fusion_path).name, "called": len(fus), "left_out_low_support": dropped, "listed": len(events)}
        off = breakpoints_off_gene(fus, gene_spans(genemodels_parquet)) if genemodels_parquet else (0, 0)
        if off[1]:
            out["fusions"]["breakpoints_outside_their_gene_on_GRCh38"] = f"{off[1]} of {off[0]}"
            out["notes"].append(f"Fusions: {off[1]} of {off[0]} breakpoints do not lie in their gene on GRCh38, so the file may be on another "
                                "genome build (GRCh37/hg19?). Fusions are matched by gene name, so the evidence is unaffected, but the positions shown are the file's.")
    if sv_path:
        from ..germline.cnv import Dosage
        from . import sv_vcf
        read = sv_vcf.read_sv_vcf(sv_path, tumour, normal)
        events, left = sv_vcf.events_from_junctions(read, Dosage.load(genemodels_parquet), rules)
        rna = {(e["gene5"], e["gene3"]) for e in out["events"] if e["type"] == "fusion"}
        with_evidence = {x for r in evidence if r["sv"]["type"] == "fusion" for x in (r["sv"].get("either"), r["sv"].get("gene5"), r["sv"].get("gene3")) if x}
        listed = n_fusions = 0
        for e in events:
            if e["type"] == "fusion":
                n_fusions += 1
                if (e["gene5"], e["gene3"]) in rna:                      # the RNA caller saw it too: mark that one, do not list twice
                    for o in out["events"]:
                        if o["type"] == "fusion" and (o["gene5"], o["gene3"]) == (e["gene5"], e["gene3"]):
                            o["also_in_dna"] = f"{e['breakpoint5']} and {e['breakpoint3']}, {e['reads']} reads"
                    continue
            else:
                e["named"] = name_rearrangement(e, rules)
                role = roles.get(e["gene"], {})
                e["role_note"] = "tumour suppressor interrupted" if role.get("tsg") else None
                if not (e["named"] or role.get("tsg") or role.get("oncogene") or e["gene"] in with_evidence):
                    continue
            t = tier_event(e, evidence, kb, rules, tumour_type)
            e |= {"tier": t.tier, "tier_basis": t.basis, "records": t.records}
            out["events"].append(e)
            listed += 1
        out["structural_variants"] = {"caller": read["caller"], "file": read["file"], "tumour_sample": read["tumour_sample"], "normal_sample": read["normal_sample"],
                                      "junctions": len(read["junctions"]), "not_read": read["not_read"], "left_out": left,
                                      "gene_fusions": n_fusions, "listed": listed, "genome_build": read["build"]}
        out["notes"].append(
            (f"Structural variants: the chromosome lengths in the file's header are those of {read['build']}. " if read["build"] else
             "Structural variants: the file's header gives no chromosome lengths, so it could not be checked that it is on GRCh38. ")
            + "A fusion is listed when the 5' gene keeps its start and the 3' gene its end; its reading frame is a prediction from the exons "
              "either side and needs RNA to confirm. Breakpoints outside genes (promoter and enhancer rearrangements) are not interpreted. "
              "Rearrangements of a single gene are listed only for genes with curated fusion evidence or a cancer role."
            + (" The caller gives no read counts per sample, so the support threshold used the counts for all samples together."
               if any(j["reads_all_samples"] for j in read["junctions"]) else ""))
    order = {t: i for i, t in enumerate(_ORDER + ["III"])}
    out["events"].sort(key=lambda e: (order.get(e["tier"], 9), e["type"], e.get("gene") or e.get("gene5")))
    return out
