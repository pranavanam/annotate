"""Genomic scars of homologous recombination deficiency, from allele-specific copy number.

Three published counts over the tumour's allele-specific segments, and their sum:

- LOH: regions of lost heterozygosity longer than 15 Mb that are not a whole
  chromosome (Abkevich 2012, doi:10.1038/bjc.2012.451).
- TAI: regions of allelic imbalance that reach a telomere without crossing the
  centromere (Birkbak 2012, doi:10.1158/2159-8290.CD-11-0206).
- LST: breaks between neighbouring regions of at least 10 Mb each
  (Popova 2012, doi:10.1158/0008-5472.CAN-12-1470).

The arithmetic follows the open implementation scarHRD (Sztupinszki 2018,
doi:10.1038/s41523-018-0066-6; MIT licence), step for step, so the numbers can
be compared with it. Also given: the share of the genome under LOH, leaving
out arms that are almost wholly lost, as genomic LOH scores do.

What this is not: a validated companion diagnostic. The sum's cut-off of 42
was set for one commercial assay (Telli 2016, doi:10.1158/1078-0432.CCR-15-2477)
and a laboratory must validate its own. Settings are in rules.yaml under `hrd`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

# Centromeres of GRCh38 (start, end), from the `acen` bands of UCSC's cytoBand table for hg38.
CENTROMERES = {"1": (121700000, 125100000), "2": (91800000, 96000000), "3": (87800000, 94000000), "4": (48200000, 51800000),
               "5": (46100000, 51400000), "6": (58500000, 62600000), "7": (58100000, 62100000), "8": (43200000, 47200000),
               "9": (42200000, 45500000), "10": (38000000, 41600000), "11": (51000000, 55800000), "12": (33200000, 37800000),
               "13": (16500000, 18900000), "14": (16100000, 18200000), "15": (17500000, 20500000), "16": (35300000, 38400000),
               "17": (22700000, 27400000), "18": (15400000, 21500000), "19": (24200000, 28100000), "20": (25700000, 30400000),
               "21": (10900000, 13000000), "22": (13700000, 17400000)}


def _chrom(c: str) -> str:
    c = str(c).strip().strip('"')
    return c[3:] if c.lower().startswith("chr") else c


def _num(x) -> Optional[float]:
    try:
        v = float(x)
        return None if v != v else v
    except (TypeError, ValueError):
        return None


# column names (lower case) each caller uses: chromosome, start, end, then either (major, minor) or (total, minor)
_FORMATS = [
    ("ASCAT", ("chr", "startpos", "endpos"), {"major": "nmajor", "minor": "nminor"}),
    ("ASCAT (GDC)", ("chromosome", "start", "end"), {"major": "major_copy_number", "minor": "minor_copy_number"}),
    ("PURPLE", ("chromosome", "start", "end"), {"major": "majorallelecopynumber", "minor": "minorallelecopynumber"}),
    ("Sequenza", ("chromosome", "start.pos", "end.pos"), {"major": "a", "minor": "b"}),
    ("FACETS", ("chrom", "start", "end"), {"total": "tcn.em", "minor": "lcn.em"}),
    ("FACETS", ("chrom", "loc.start", "loc.end"), {"total": "tcn.em", "minor": "lcn.em"}),
    ("CNVkit", ("chromosome", "start", "end"), {"major": "cn1", "minor": "cn2"}),
    ("scarHRD table", ("chromosome", "start_position", "end_position"), {"major": "a_cn", "minor": "b_cn"}),
]


def read_allelic_segments(path) -> tuple[str, list[dict], Optional[float]]:
    """(caller, segments, ploidy if the file states one). A segment: chrom, start, end, major, minor copies (whole numbers)."""
    rows, header = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith(("##", "@")):
                continue
            f = [x.strip().strip('"') for x in (line.split("\t") if "\t" in line else line.split(",") if "," in line else line.split())]
            if header is None:
                header = [h.lstrip("#").lower() for h in f]
            else:
                rows.append(f)
    if header is None:
        raise ValueError(f"{Path(path).name} is empty")
    for caller, pos, alleles in _FORMATS:
        if all(c in header for c in pos + tuple(alleles.values())):
            break
    else:
        raise ValueError(f"{Path(path).name}: no allele-specific copy numbers found (columns: {', '.join(header[:10])}). Read are segment files of "
                         "ASCAT, PURPLE, Sequenza, FACETS, CNVkit (`call` with a VCF, columns cn1 and cn2) and a table with A_cn and B_cn. "
                         "Total copy number alone cannot show loss of heterozygosity.")
    ix = lambda name: header.index(name)
    out, skipped = [], 0
    for f in rows:
        if len(f) < len(header) - 1:
            continue
        get = lambda name: _num(f[ix(name)]) if ix(name) < len(f) else None
        minor = get(alleles["minor"])
        major = get(alleles["major"]) if "major" in alleles else (None if get(alleles["total"]) is None or minor is None else get(alleles["total"]) - minor)
        start, end = get(pos[1]), get(pos[2])
        if minor is None or major is None or start is None or end is None:
            skipped += 1                                   # FACETS writes NA where it cannot tell the alleles apart
            continue
        a, b = int(round(max(major, 0))), int(round(max(minor, 0)))       # PURPLE gives fractions
        out.append({"chrom": _chrom(f[ix(pos[0])]), "start": int(start), "end": int(end), "major": max(a, b), "minor": min(a, b), "major_as_given": a})
    ploidy = None
    if "ploidy" in header and rows:
        ploidy = _num(rows[0][ix("ploidy")])
    return caller, out, ploidy


def _merge(segs: list[dict]) -> list[dict]:
    """Neighbouring segments with the same two allele counts become one."""
    out: list[dict] = []
    for s in segs:
        if out and (out[-1]["major"], out[-1]["minor"]) == (s["major"], s["minor"]):
            out[-1] = out[-1] | {"end": max(out[-1]["end"], s["end"])}
        else:
            out.append(dict(s))
    return out


def _by_chrom(segs: list[dict]) -> dict[str, list[dict]]:
    by: dict[str, list[dict]] = {}
    for s in segs:
        if s["chrom"] in CENTROMERES:                      # autosomes only: the sex chromosomes are left out, as in the publications
            by.setdefault(s["chrom"], []).append(s)
    return {c: _merge(sorted(v, key=lambda s: s["start"])) for c, v in by.items()}


def loh_count(by: dict, min_size: float = 15e6) -> int:
    n = 0
    for segs in by.values():
        if all(s["minor"] == 0 for s in segs):             # the whole chromosome: not a scar of repair
            continue
        flat = _merge([s | {"major": min(s["major"], 1)} for s in segs])
        n += sum(1 for s in flat if s["minor"] == 0 and s["major"] != 0 and s["end"] - s["start"] > min_size)
    return n


def tai_count(by: dict, min_size: float = 1e6, main_copies_from: str = "total") -> int:
    """main_copies_from: how the chromosome's main copy number is taken. `total` (major + minor), as scarHRD does for
    Sequenza input; `major` reproduces what scarHRD does with a plain allele table (used to check against its example)."""
    n = 0
    for chrom, segs in by.items():
        segs = _merge([s for s in segs if s["end"] - s["start"] >= min_size])
        if not segs:
            continue
        length: dict[int, int] = {}
        for s in segs:
            k = s["major"] + s["minor"] if main_copies_from == "total" else s.get("major_as_given", s["major"])
            if k:
                length[k] = length.get(k, 0) + s["end"] - s["start"]
        if not length:
            continue
        main = max(length, key=length.get)
        if main == 1 or main % 2 == 0:
            imbalanced = [s["major"] != s["minor"] for s in segs]
        else:                                              # an odd number of copies cannot be balanced: the main state counts as the baseline
            imbalanced = [not (s["major"] + s["minor"] == main and s["minor"] != 0) for s in segs]
        if len(segs) == 1:
            continue                                       # one state over the whole chromosome
        cen = CENTROMERES[chrom]
        n += imbalanced[0] and segs[0]["end"] < cen[0]
        n += imbalanced[-1] and segs[-1]["start"] > cen[1]
    return n


def _drop_short(arm: list[dict], short: float) -> list[dict]:
    while True:
        i = next((k for k, s in enumerate(arm) if s["end"] - s["start"] < short), None)
        if i is None:
            return arm
        arm = _merge(arm[:i] + arm[i + 1:])


def lst_count(by: dict, long: float = 10e6, short: float = 3e6) -> int:
    n = 0
    for chrom, segs in by.items():
        if len(segs) < 2:
            continue
        cen = CENTROMERES[chrom]
        p = _merge([s for s in segs if s["start"] <= cen[0]])
        q = _merge([s for s in segs if s["end"] >= cen[1]])
        if p:
            p[-1] = p[-1] | {"end": cen[0]}
        if q:
            q[0] = q[0] | {"start": cen[1]}
        for arm in (p, q):
            arm = _drop_short(arm, short)
            n += sum(1 for a, b in zip(arm, arm[1:]) if a["end"] - a["start"] >= long and b["end"] - b["start"] >= long and b["start"] - a["end"] < short)
    return n


def loh_fraction(by: dict, arm_share: float = 0.9) -> Optional[float]:
    """Share of the covered autosomal genome under LOH, leaving out chromosome arms that are LOH over at least `arm_share` of their covered length."""
    total = loh = 0
    for chrom, segs in by.items():
        cen = CENTROMERES[chrom]
        for lo, hi in ((0, cen[0]), (cen[1], 10 ** 10)):
            parts = [(max(s["start"], lo), min(s["end"], hi), s) for s in segs if s["start"] < hi and s["end"] > lo]
            covered = sum(e - a for a, e, _ in parts)
            lost = sum(e - a for a, e, s in parts if s["minor"] == 0 and s["major"] > 0)
            total += covered
            if covered and lost / covered < arm_share:
                loh += lost
    return loh / total if total else None


def scar_scores(segments: list[dict], rules: dict, main_copies_from: str = "total") -> dict:
    cfg = rules["hrd"]
    by = _by_chrom(segments)
    covered = sum(s["end"] - s["start"] for v in by.values() for s in v)
    loh = loh_count(by, cfg["loh_min_megabases"] * 1e6)
    tai = tai_count(by, cfg["tai_min_megabases"] * 1e6, main_copies_from)
    lst = lst_count(by, cfg["lst_long_megabases"] * 1e6, cfg["lst_short_megabases"] * 1e6)
    frac = loh_fraction(by, cfg["loh_percent_leave_out_arm_share"])
    enough = covered >= cfg["min_covered_megabases"] * 1e6 and len(by) >= cfg["min_chromosomes"]
    total = loh + tai + lst
    return {"loh": loh, "tai": tai, "lst": lst, "sum": total, "loh_percent": round(100 * frac, 1) if frac is not None else None,
            "covered_megabases": round(covered / 1e6), "chromosomes": len(by), "enough_genome": enough,
            "high": bool(enough and total >= cfg["sum_high_at"]), "sum_high_at": cfg["sum_high_at"],
            "loh_percent_high": bool(enough and frac is not None and 100 * frac >= cfg["loh_percent_high_at"]), "loh_percent_high_at": cfg["loh_percent_high_at"]}


NOTES = [
    "Genomic scar scores are counted from the copy number caller's allele-specific segments on GRCh38; they are only as good as that "
    "segmentation and the caller's purity and ploidy fit.",
    "The cut-offs are published ones (sum of LOH, TAI and LST at 42, Telli 2016; genomic LOH at 16%, the cut-off of an FDA-approved test in "
    "ovarian cancer, FoundationFocus CDx BRCA LOH) that were set for other assays. They are settings here, not validated thresholds: a laboratory must validate its own.",
    "A scar is a record of past deficiency: a tumour that has regained repair (reversion mutation) keeps a high score.",
]


WITHHELD = ("Genomic scar scores were not computed: counting LOH, TAI and LST regions is claimed in granted patents (for example "
            "US 10,400,287 and US 12,221,656), so in the commercial profile the scores stay off until counsel has cleared them "
            "(`hrd.scores_in_commercial_profile` in the rules). They are computed in the research profile.")


def annotate(path, rules: dict, hrr_findings: Optional[list[dict]] = None, profile: str = "research") -> dict:
    """Scores from a segment file, with the repair-gene findings of the same run beside them."""
    if profile == "commercial" and not rules["hrd"].get("scores_in_commercial_profile"):
        return {"withheld": WITHHELD, "file": Path(path).name, "repair_gene_findings": hrr_findings or [], "notes": [WITHHELD]}
    caller, segs, ploidy = read_allelic_segments(path)
    res = scar_scores(segs, rules) | {"caller": caller, "file": Path(path).name, "segments": len(segs), "ploidy_in_file": ploidy}
    notes = list(NOTES)
    if not res["enough_genome"]:
        notes.insert(0, f"The segments cover {res['covered_megabases']} Mb on {res['chromosomes']} autosomes: too little of the genome for these "
                        "counts, which need genome-wide allele-specific copy number (a genome, an exome or a SNP backbone). No call is made.")
    if hrr_findings is not None:
        res["repair_gene_findings"] = hrr_findings
    res["notes"] = notes
    return res


def repair_gene_findings(rows, rules: dict, tumour: bool) -> list[dict]:
    """Pathogenic or oncogenic variants of the run in homologous recombination repair genes (the list is in rules.yaml)."""
    genes = set(rules["hrd"]["repair_genes"])
    bad = {"pathogenic", "likely_pathogenic", "oncogenic", "likely_oncogenic"}
    out = []
    for r in rows:
        if r.get("csq_gene") in genes and r.get("reported_class") in bad:
            out.append({"gene": r["csq_gene"], "variant": r.get("hgvs_p") or r.get("hgvs_c") or f"{r.get('chrom')}:{r.get('pos')} {r.get('ref')}>{r.get('alt')}",
                        "class": r["reported_class"], "origin": r.get("report_as") if tumour else "germline", "tumour_vaf": r.get("tumour_vaf")})
    return out
