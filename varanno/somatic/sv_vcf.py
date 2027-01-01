"""Structural variant VCFs from DNA: read the caller's junctions, place them on genes.

One reader for the callers that follow the VCF breakend notation: Manta,
GRIDSS (and PURPLE/GRIPSS output), Delly, Lumpy/Smoove, SvABA. A junction is
two breakpoints, each with the side of the chromosome that stays attached
(`L`: the sequence up to the position, `R`: the sequence from it on). From
that and the strand of the genes at the two ends follows whether a fusion
transcript can arise: the 5' gene must keep its start and the 3' gene its end.

What comes out: gene fusions (tiered like fusions from RNA), rearrangements
inside one gene (exons deleted, duplicated or inverted) and breakpoints in a
gene whose other end makes no fusion. The reading frame is worked out from the
exons on either side and shown as a prediction: only RNA shows what is made.
Settings are in rules.yaml under `structural_variants`.
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Optional

from ..germline.cnv import Dosage, Gene, SampleNotFound

# Lengths that tell the genome builds apart (chromosome: GRCh38, GRCh37).
_LENGTHS = {"1": (248956422, 249250621), "2": (242193529, 243199373), "3": (198295559, 198022430), "4": (190214555, 191154276),
            "5": (181538259, 180915260), "6": (170805979, 171115067), "7": (159345973, 159138663), "8": (145138636, 146364022),
            "9": (138394717, 141213431), "10": (133797422, 135534747), "11": (135086622, 135006516), "12": (133275309, 133851895),
            "13": (114364328, 115169878), "14": (107043718, 107349540), "15": (101991189, 102531392), "16": (90338345, 90354753),
            "17": (83257441, 81195210), "18": (80373285, 78077248), "19": (58617616, 59128983), "20": (64444167, 63025520),
            "21": (46709983, 48129895), "22": (50818468, 51304566), "X": (156040895, 155270560), "Y": (57227415, 59373566)}

_BND = re.compile(r"^(?P<pre>[^\[\]]*)(?P<br>[\[\]])(?P<where>[^\[\]]+)[\[\]](?P<post>[^\[\]]*)$")
_CT = {"3to3": ("L", "L"), "5to5": ("R", "R"), "3to5": ("L", "R"), "5to3": ("R", "L")}      # Delly's connection type


class WrongBuild(ValueError):
    pass


def _chrom(c: str) -> str:
    c = str(c)
    c = c[3:] if c.lower().startswith("chr") else c
    return "MT" if c == "M" else c


def _int(x) -> Optional[int]:
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


def build_of(contigs: dict) -> tuple[Optional[str], int]:
    """(build, chromosomes compared) from the lengths in the VCF header; None when the header gives none."""
    n38 = n37 = 0
    for c, length in contigs.items():
        pair = _LENGTHS.get(_chrom(c))
        if pair:
            n38 += length == pair[0]
            n37 += length == pair[1]
    if not (n38 or n37):
        return None, 0
    return ("GRCh38" if n38 >= n37 else "GRCh37"), max(n38, n37)


def _caller(header: list[str], fmt_keys: set, info_keys: set) -> str:
    text = "\n".join(h for h in header if h.startswith(("##source", "##gridss", "##cmdline", "##SVMETHOD", "##INFO=<ID=SVMETHOD", "##svaba")) or "Version" in h[:40]).lower()
    if "generatesvcandidates" in text or "manta" in text:
        return "Manta"
    if "gridss" in text or {"VF", "BVF"} <= fmt_keys or "BEID" in info_keys or {"ASRP", "ASSR"} <= info_keys:
        return "GRIDSS"
    if "delly" in text or {"DV", "RV"} <= fmt_keys:
        return "Delly"
    if "svaba" in text:
        return "SvABA"
    if "lumpy" in text or "smoove" in text or "SU" in fmt_keys:
        return "Lumpy"
    return "structural variant caller (not recognised)"


def _support(fmt: dict, info: dict) -> Optional[int]:
    """Reads or fragments that show the junction, from the fields each caller writes; None when it writes none."""
    second = lambda v: _int(v.split(",")[1]) if v and "," in v else None
    if "PR" in fmt or "SR" in fmt:                       # Manta: ref,alt for spanning pairs and for split reads
        got = [second(fmt.get(k, "")) for k in ("PR", "SR")]
        if any(g is not None for g in got):
            return sum(g or 0 for g in got)
    if "VF" in fmt:                                      # GRIDSS: fragments supporting the junction
        return _int(fmt["VF"])
    if "DV" in fmt or "RV" in fmt:                       # Delly: pairs and junction reads
        return (_int(fmt.get("DV")) or 0) + (_int(fmt.get("RV")) or 0)
    if "SU" in fmt:                                      # Lumpy
        return _int(fmt["SU"])
    if "AD" in fmt:                                      # SvABA: reads supporting the variant
        return second(fmt["AD"]) if "," in fmt["AD"] else _int(fmt["AD"])
    return None


def _info_support(info: dict) -> Optional[int]:
    if "SU" in info:
        return _int(info["SU"])
    if "VF" in info:
        return _int(info["VF"])
    if "PE" in info or "SR" in info or "RP" in info:      # pairs (PE, or RP in GRIDSS) and split reads
        return (_int(info.get("PE")) or 0) + (_int(info.get("RP")) or 0) + (_int(info.get("SR")) or 0)
    return None


def _junctions(chrom: str, pos: int, alt: str, info: dict, ref: str = "N") -> tuple[list[tuple], Optional[str]]:
    """The junctions one VCF line describes, as ((chrom, pos, side), (chrom, pos, side)); or the reason it is not read."""
    svtype = (info.get("SVTYPE") or alt.strip("<>").split(":")[0]).upper()
    if "SVTYPE" not in info and re.fullmatch(r"[ACGTNacgtn]+", alt):      # written out in bases, with no type
        if len(ref) > len(alt):
            svtype, info = "DEL", info | {"END": str(pos + len(ref) - 1)}
        else:
            return [], "insertion" if len(alt) > len(ref) else "not a structural variant"
    m = _BND.match(alt)
    if m:
        where, _, p = m["where"].rpartition(":")
        if not where or not p.isdigit():
            return [], "breakend not understood"
        # t[p[ and t]p]: the sequence before this position stays; ]p]t and [p[t: the sequence after it.
        # [p[: the partner's sequence from p on is joined; ]p]: the partner's sequence up to p.
        return [((chrom, pos, "L" if m["pre"] else "R"), (_chrom(where), int(p), "R" if m["br"] == "[" else "L"))], None
    if alt.startswith(".") or alt.endswith("."):
        return [], "single breakend (partner not found by the caller)"
    end = _int(info.get("END"))
    if svtype in ("BND", "TRA"):                         # Delly and Lumpy without bracket notation
        chr2, pos2 = info.get("CHR2"), _int(info.get("POS2")) or end
        sides = _CT.get(info.get("CT", ""))
        if chr2 and pos2 and sides:
            return [((chrom, pos, sides[0]), (_chrom(chr2), pos2, sides[1]))], None
        return [], "breakend without a partner position"
    if end is None and info.get("SVLEN"):
        end = pos + abs(_int(info["SVLEN"].split(",")[0]) or 0)
    if svtype == "INS":
        return [], "insertion"
    if end is None or end <= pos:
        return [], f"type {svtype} without an end position"
    if svtype == "DEL":
        return [((chrom, pos, "L"), (chrom, end + 1, "R"))], None
    if svtype == "DUP":
        return [((chrom, pos + 1, "R"), (chrom, end, "L"))], None
    if svtype == "INV":
        strands = info.get("STRANDS", "")                # Lumpy: ++ and/or --
        ll = "INV3" in info or info.get("CT") == "3to3" or "++" in strands
        rr = "INV5" in info or info.get("CT") == "5to5" or "--" in strands
        both = not (ll or rr)                            # no orientation given: an inversion has both junctions
        out = []
        if ll or both:
            out.append(((chrom, pos, "L"), (chrom, end, "L")))
        if rr or both:
            out.append(((chrom, pos + 1, "R"), (chrom, end + 1, "R")))
        return out, None
    return [], f"type {svtype} not read"


def read_sv_vcf(path, tumour: Optional[str] = None, normal: Optional[str] = None, expect_build: Optional[str] = "GRCh38") -> dict:
    """Junctions of a structural variant VCF, with the reads behind each in the tumour and the normal sample.

    The genome build is read from the chromosome lengths in the header. A file
    on another build than `expect_build` is refused, because junctions are
    placed on genes by position. expect_build=None skips the check."""
    path = Path(path)
    opener = gzip.open if path.suffix in (".gz", ".bgz") else open
    header, contigs, names, out, skipped = [], {}, [], [], {}
    seen: set = set()
    t_col = n_col = None
    fmt_keys: set = set()
    info_keys: set = set()
    skip = lambda why: skipped.__setitem__(why, skipped.get(why, 0) + 1)
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##"):
                header.append(line)
                if m := re.match(r"##contig=<.*?ID=([^,>]+).*?length=(\d+)", line):
                    contigs[m[1]] = int(m[2])
                continue
            if line.startswith("#CHROM"):
                names = line.split("\t")[9:]
                build, compared = build_of(contigs)
                if expect_build and build and build != expect_build:
                    raise WrongBuild(f"{path.name}: the chromosome lengths in the header are those of {build}, not {expect_build}. "
                                     f"Junctions are placed on genes by position: re-run the caller on {expect_build}.")
                low = [n.lower() for n in names]
                pick = lambda want, usual: (names.index(want) if want in names else
                                            next((i for i, n in enumerate(low) if n in usual), None))
                t_col = pick(tumour, ("tumor", "tumour"))
                n_col = pick(normal, ("normal",))
                if t_col is None and len(names) == 1:
                    t_col = 0
                if t_col is None and names:
                    raise SampleNotFound(f"{path.name}: tumour sample {tumour!r} is not among the samples ({', '.join(names)})")
                if n_col == t_col:
                    n_col = None
                continue
            if not line:
                continue
            f = line.split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in f[7].split(";")) if len(f) > 7 else {}
            info_keys |= info.keys()
            sample = lambda col: dict(zip(f[8].split(":"), f[9 + col].split(":"))) if col is not None and len(f) > 9 + col else {}
            tf, nf = sample(t_col), sample(n_col)
            fmt_keys |= tf.keys()
            js, why = _junctions(_chrom(f[0]), int(f[1]), f[4].split(",")[0], info, f[3])
            if why:
                skip(why)
                continue
            reads = _support(tf, info)
            from_info = reads is None
            if from_info:
                reads = _info_support(info)
            for a, b in js:
                key = frozenset((a, b))
                if key in seen:                           # the partner line of a breakend pair
                    continue
                seen.add(key)
                if (b[0], b[1]) < (a[0], a[1]) and a[0] == b[0]:
                    a, b = b, a
                out.append({"id": f[2], "svtype": (info.get("SVTYPE") or f[4].strip("<>")).upper(), "a": a, "b": b, "filter": f[6],
                            "reads": reads, "reads_all_samples": from_info and reads is not None,
                            "normal_reads": _support(nf, info) if nf else None})
    build, compared = build_of(contigs)
    return {"caller": _caller(header, fmt_keys, info_keys), "file": path.name, "build": build, "build_chromosomes_compared": compared,
            "tumour_sample": names[t_col] if t_col is not None and names else None,
            "normal_sample": names[n_col] if n_col is not None and names else None,
            "junctions": out, "not_read": skipped}


# ---- junctions on genes ------------------------------------------------------

def _keeps_start(g: Gene, side: str) -> bool:
    """Does the part of the gene that stays attached include its 5' end?"""
    return (g.strand == "+") == (side == "L")


def _in_exon(g: Gene, pos: int, segments=None) -> bool:
    return any(s <= pos <= e for s, e in (segments if segments is not None else g.exons))


def _kept_coding(g: Gene, pos: int, side: str) -> int:
    """Coding bases on the side of the breakpoint that stays."""
    return sum(max(0, min(e, pos) - s + 1) if side == "L" else max(0, e - max(s, pos) + 1) for s, e in g.cds)


def _exon_at_edge(g: Gene, pos: int, side: str, first: bool) -> Optional[int]:
    """Number (transcript order) of the first or last whole exon on the side that stays."""
    kept = [i + 1 for i, (s, e) in enumerate(g.exons) if (e <= pos if side == "L" else s >= pos)]
    return (kept[0] if first else kept[-1]) if kept else None


def predicted_frame(g5: Gene, bp5: tuple, g3: Gene, bp3: tuple) -> tuple[Optional[bool], str]:
    """(in frame, why). A prediction from the exons either side of the junction, assuming they are spliced together."""
    if not g5.cds or not g3.cds:
        return None, "one of the genes has no coding sequence in the gene models"
    if _in_exon(g5, bp5[1]) or _in_exon(g3, bp3[1]):
        return None, "a breakpoint lies inside an exon, so the transcript cannot be predicted"
    kept5 = _kept_coding(g5, bp5[1], bp5[2])
    kept3 = _kept_coding(g3, bp3[1], bp3[2])
    if kept5 == 0:
        return None, f"the break in {g5.gene} is before its coding sequence: {g5.gene} gives its promoter only"
    if kept3 == g3.coding_length:
        return None, f"the whole coding sequence of {g3.gene} is kept"
    if kept3 == 0:
        return None, f"no coding sequence of {g3.gene} is kept"
    if kept5 == g5.coding_length:
        return None, f"the whole coding sequence of {g5.gene} is kept, stop codon included"
    lost3 = g3.coding_length - kept3
    return (kept5 - lost3) % 3 == 0, "from the coding bases either side of the junction"


def _where(bp: tuple) -> str:
    return f"{bp[0]}:{bp[1]}"


def _exons_between(g: Gene, a: int, b: int) -> list[int]:
    return [i + 1 for i, (s, e) in enumerate(g.exons) if s <= b and e >= a]


def _span(nums: list[int]) -> str:
    return f"exon {nums[0]}" if len(nums) == 1 else f"exons {min(nums)} to {max(nums)}"


def events_from_junctions(read: dict, genes: Dosage, rules: dict) -> tuple[list[dict], dict]:
    """Fusions and single-gene rearrangements that pass the support settings, and counts of what was left out."""
    cfg = rules["structural_variants"]
    left = {"filtered by the caller": 0, "low support": 0, "also in the normal sample": 0, "no gene at either end": 0,
            "inside one intron": 0}
    fusions: dict = {}
    singles: list[dict] = []
    for j in read["junctions"]:
        if cfg["pass_only"] and j["filter"] not in ("PASS", ".", ""):
            left["filtered by the caller"] += 1
            continue
        if j["reads"] is not None and j["reads"] < cfg["min_supporting_reads"]:
            left["low support"] += 1
            continue
        if j["normal_reads"] is not None and j["normal_reads"] > cfg["max_normal_reads"]:
            left["also in the normal sample"] += 1
            continue
        a, b = j["a"], j["b"]
        ga, gb = genes.overlapping(a[0], a[1], a[1]), genes.overlapping(b[0], b[1], b[1])
        if not ga and not gb:
            left["no gene at either end"] += 1
            continue
        base = {"reads": j["reads"], "confidence": None, "sv_id": j["id"], "svtype": j["svtype"], "from": "DNA"}
        made = False
        for x in ga:
            for y in gb:
                if x.gene == y.gene:
                    continue
                for g5, p5, g3, p3 in ((x, a, y, b), (y, b, x, a)):
                    if _keeps_start(g5, p5[2]) and not _keeps_start(g3, p3[2]):
                        frame, why = predicted_frame(g5, p5, g3, p3)
                        e5, e3 = _exon_at_edge(g5, p5[1], p5[2], first=False), _exon_at_edge(g3, p3[1], p3[2], first=True)
                        ev = base | {"type": "fusion", "gene5": g5.gene, "gene3": g3.gene, "breakpoint5": _where(p5), "breakpoint3": _where(p3),
                                     "in_frame": None, "predicted_in_frame": frame, "frame_note": why,
                                     "exons": (f"{g5.gene} exon {e5} joined to {g3.gene} exon {e3}" if e5 and e3 and frame is not None else None),
                                     "junctions": 1}
                        k = (g5.gene, g3.gene)
                        if k in fusions:
                            best = max(fusions[k], ev, key=lambda e: (e["predicted_in_frame"] is True, e["reads"] or 0))
                            best["junctions"] = fusions[k]["junctions"] + 1
                            fusions[k] = best
                        else:
                            fusions[k] = ev
                        made = True
        if made:
            continue
        same = [x for x in ga if any(x.gene == y.gene for y in gb)]
        for g in same:                                   # both ends in one gene
            lo, hi = sorted((a[1], b[1]))
            kind = {"DEL": "deletion", "DUP": "duplication", "INV": "inversion"}.get(j["svtype"]) or \
                   ("deletion" if (a[2], b[2]) == ("L", "R") else "duplication" if (a[2], b[2]) == ("R", "L") else "inversion")
            hit = _exons_between(g, lo + (kind != "duplication"), hi - (kind != "duplication"))
            if not hit:
                left["inside one intron"] += 1
                continue
            coding = sum(max(0, min(e, hi - 1) - max(s, lo + 1) + 1) for s, e in g.cds) if kind != "duplication" else \
                     sum(max(0, min(e, hi) - max(s, lo) + 1) for s, e in g.cds)
            whole = all(lo < s and e < hi for s, e in (g.exons[i - 1] for i in hit)) if kind != "duplication" else \
                    all(lo <= s and e <= hi for s, e in (g.exons[i - 1] for i in hit))
            frame = None if (kind == "inversion" or not whole or coding == 0) else coding % 3 == 0
            singles.append(base | {"type": "rearrangement", "gene": g.gene, "what": f"{kind} of {_span(hit)} of {len(g.exons)}",
                                   "kind": kind, "exons_hit": hit, "predicted_in_frame": frame,
                                   "where": f"chr{a[0]}:{lo}-{hi}", "partner": None})
        if same:
            continue
        for g, here, there, others in [(x, a, b, gb) for x in ga] + [(y, b, a, ga) for y in gb]:
            part = "keeps its start" if _keeps_start(g, here[2]) else "keeps its end"
            partner = (", ".join(o.gene for o in others) + " in an orientation that cannot give a fusion transcript") if others else "no gene"
            singles.append(base | {"type": "rearrangement", "gene": g.gene, "kind": "breakpoint",
                                   "what": f"breakpoint in the gene ({g.gene} {part}); the other end, chr{_where(there)}, has {partner}",
                                   "exons_hit": [], "predicted_in_frame": None, "where": f"chr{_where(here)}", "partner": _where(there)})
    return list(fusions.values()) + singles, {k: v for k, v in left.items() if v}
