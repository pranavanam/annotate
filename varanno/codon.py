"""Two variants in one codon are one protein change, not two.

Callers write neighbouring single-base changes as separate records. Read
one at a time each gets its own amino acid change, and neither is the one
the patient has when both sit on the same copy of the gene. The textbook
case is in every exome of this kind: FCGR2A c.187C>T reads as p.Gln63Ter
and c.188A>G as p.Gln63Arg, while a person homozygous for both has
p.Gln63Trp and no stop codon at all. A Genome in a Bottle exome holds
about 190 codons with two or more variants.

What is done with a codon that holds several single-base variants:

- same copy for certain: the variants are read together, and each record
  takes the joint consequence and name. Certain means, in a germline
  sample, that the other variant is homozygous (or hemizygous), or that
  the caller phased the two onto the same copy (PS with a phased GT, or
  PGT and PID). In a tumour only the caller's phasing counts.
- opposite copies for certain (phased apart): left as they are, with a note.
- not known: left as they are, with a note that gives the joint reading.
  Nothing is guessed.

A record read together with another keeps its own position, frequency and
database records, which are about the single base change; its prediction
score is not used, because it scores an amino acid change the patient does
not have (`csq_read_with` marks these records).
"""
from __future__ import annotations

from collections import defaultdict

import pyarrow as pa
import pyarrow.compute as pc

CODING = ("missense", "synonymous", "stop_gained", "start_lost", "stop_lost")
# fields of the joint consequence that replace a record's own
TAKEN = ("consequence", "cds_pos", "protein_pos", "aa_change", "lof_type", "nmd", "frac_lost", "hgvs_c", "hgvs_p")
CARRIES_BOTH = ("hom", "hemi")


def _same_copy(a: dict, b: dict, germline: bool) -> bool | None:
    """True: every copy carrying a also carries b. False: never. None: not known."""
    if germline and b["gt"] in CARRIES_BOTH:
        return True
    pa_, pb = a.get("phase"), b.get("phase")
    if pa_ and pb and a["gt"] == "het" and b["gt"] == "het":
        sa, _, ca = pa_.rpartition("|")
        sb, _, cb = pb.rpartition("|")
        if sa == sb:
            return ca == cb
    return None


def read_together(variants: pa.Table, gm, role: str | None, ref_fetch=None, germline: bool = True) -> tuple[pa.Table, dict]:
    """variants: the table after add_consequences. role: sample or tumour
    (its <role>_gt and <role>_phase columns are read); None when the VCF had
    no samples, in which case nothing can be said and nothing is changed."""
    n = variants.num_rows
    stats = {"codons_with_several_variants": 0, "records_read_together": 0, "records_flagged_phase_unknown": 0}
    out = variants.append_column("csq_read_with", pa.nulls(n, pa.string()))
    if n == 0 or "csq_protein_pos" not in variants.column_names or role is None or f"{role}_gt" not in variants.column_names:
        return out, stats
    snv = pc.and_(pc.and_(pc.equal(pc.utf8_length(variants["ref"]), 1), pc.equal(pc.utf8_length(variants["alt"]), 1)),
                  pc.and_(pc.is_valid(variants["csq_protein_pos"]), pc.is_in(variants["csq_consequence"], pa.array(CODING))))
    snv = pc.and_(pc.fill_null(snv, False), pc.not_equal(variants["chrom"], "MT"))       # a mitochondrion has no two copies to phase
    idx = pc.indices_nonzero(snv).to_pylist()
    if len(idx) < 2:
        return out, stats
    cols = ["chrom", "pos", "ref", "alt", "csq_transcript", "csq_protein_pos", "csq_hgvs_c", "csq_hgvs_p", "csq_note", f"{role}_gt"]
    has_phase = f"{role}_phase" in variants.column_names
    sub = variants.select(cols + ([f"{role}_phase"] if has_phase else [])).take(pa.array(idx)).to_pylist()
    groups: dict[tuple, list[int]] = defaultdict(list)
    for k, r in enumerate(sub):
        r["gt"], r["phase"] = r.get(f"{role}_gt"), r.get(f"{role}_phase") if has_phase else None
        groups[(r["chrom"], r["csq_transcript"], r["csq_protein_pos"])].append(k)
    new: dict[int, dict] = {}                    # row number in `variants` -> replaced fields

    def joint(members: list[dict]):
        members = sorted(members, key=lambda r: r["pos"])
        lo, hi, chrom = members[0]["pos"], members[-1]["pos"], members[0]["chrom"]
        at = {m["pos"]: m for m in members}
        ref = alt = ""
        for p in range(lo, hi + 1):
            if p in at:
                ref, alt = ref + at[p]["ref"], alt + at[p]["alt"]
            else:
                b = (ref_fetch(chrom, p) or "").upper() if ref_fetch else ""
                if b not in ("A", "C", "G", "T"):
                    return None
                ref, alt = ref + b, alt + b
        c = gm.annotate(chrom, lo, ref, alt)
        return c if c.transcript == members[0]["csq_transcript"] else None

    for ks in groups.values():
        if len({sub[k]["pos"] for k in ks}) < 2:
            continue                             # two alternate alleles at one position are on different copies by definition
        stats["codons_with_several_variants"] += 1
        for k in ks:
            me = sub[k]
            if me["gt"] not in ("het",) + CARRIES_BOTH:
                continue
            others = [sub[j] for j in ks if j != k and sub[j]["pos"] != me["pos"] and sub[j]["gt"] in ("het",) + CARRIES_BOTH]
            notes, change = [], {}
            names = lambda rs: ", ".join(r["csq_hgvs_c"] or f"{r['pos']}{r['ref']}>{r['alt']}" for r in rs)
            # this variant is on both copies and the other on one: one copy carries both, the other this one alone
            half = [o for o in others if germline and me["gt"] in CARRIES_BOTH and o["gt"] == "het"]
            others = [o for o in others if o not in half]
            rel = [(o, _same_copy(me, o, germline)) for o in others]
            cis = [o for o, s in rel if s is True]
            if half:
                c = joint([me] + cis + half)
                if c is not None and c.hgvs_p != me["csq_hgvs_p"]:
                    notes.append(f"on one copy this is read together with {names(cis + half)} in the same codon: {c.hgvs_p}")
            elif cis:
                c = joint([me] + cis)
                if c is not None and c.hgvs_p != me["csq_hgvs_p"]:
                    change = {f: getattr(c, f) for f in TAKEN}
                    change["read_with"] = names(cis)
                    notes.append(f"read together with {names(cis)}, in the same codon on the same copy; alone this change would read {me['csq_hgvs_p']}")
                    stats["records_read_together"] += 1
            apart = [o for o, s in rel if s is False]
            if apart:
                notes.append(f"the other copy of the gene carries {names(apart)} in the same codon")
            unknown = [o for o, s in rel if s is None]
            if unknown and not change:
                c = joint([me] + unknown)
                if c is not None and c.hgvs_p != me["csq_hgvs_p"]:
                    notes.append(f"{names(unknown)} is in the same codon and the caller did not say whether it is on the same copy; "
                                 f"if it is, the protein change is {c.hgvs_p}, not {me['csq_hgvs_p']}")
                    stats["records_flagged_phase_unknown"] += 1
            if notes:
                change["note"] = "; ".join(x for x in [me.get("csq_note")] + notes if x)
                new[idx[k]] = change
    if not new:
        return out, stats
    rows = sorted(new)
    for f in TAKEN + ("note", "read_with"):
        name = "csq_consequence" if f == "consequence" else f"csq_{f}"
        hit = [r for r in rows if f in new[r]]
        if not hit:
            continue
        col = out[name].combine_chunks()
        mask = pa.array([False] * n).to_numpy(zero_copy_only=False)
        mask[hit] = True
        out = out.set_column(out.column_names.index(name), name,
                             pc.replace_with_mask(col, pa.array(mask), pa.array([new[r][f] for r in hit], type=col.type)))
    return out, stats


# Two frameshifts a few bases apart ------------------------------------------
#
# A deletion of one base and a deletion of two bases beside it are, on the
# same copy of the gene, a deletion of three: a few amino acids change and the
# reading frame goes on. Read one at a time each is a frameshift with a
# premature stop, and a healthy person gets two loss-of-function findings.
# Seen in the Genome in a Bottle exomes (CIROP c.17del with c.14_15del, which
# together are p.Leu5_Leu6delinsPro; one caller writes the pair as a single
# base change).
#
# - same copy for certain (as above): both records take the joint reading.
# - opposite copies for certain: left as they are.
# - not known: the records keep their names, but loss of function is no
#   longer assumed for either, with a note saying why. Two frameshifts this
#   close that restore the frame are far more often one event written as two
#   than two separate events, and a loss-of-function finding should not rest
#   on a guess.
MAX_GAP = 30           # bases between the two that the shifted frame may run (ten amino acids)


def frames_restored(variants: pa.Table, gm, role: str | None, ref_fetch=None, germline: bool = True) -> tuple[pa.Table, dict]:
    """variants: the table after read_together (it has csq_read_with)."""
    stats = {"frameshift_pairs_restoring_the_frame": 0, "records_read_together": 0, "records_loss_of_function_not_assumed": 0}
    n, names = variants.num_rows, variants.column_names
    if n == 0 or role is None or f"{role}_gt" not in names or "csq_lof_type" not in names or ref_fetch is None:
        return variants, stats
    fs = pc.and_(pc.fill_null(pc.equal(variants["csq_consequence"], "frameshift"), False), pc.not_equal(variants["chrom"], "MT"))
    idx = pc.indices_nonzero(fs).to_pylist()
    if len(idx) < 2:
        return variants, stats
    has_phase = f"{role}_phase" in names
    sub = variants.select(["chrom", "pos", "ref", "alt", "csq_transcript", "csq_hgvs_c", "csq_hgvs_p", "csq_note", f"{role}_gt"]
                          + ([f"{role}_phase"] if has_phase else [])).take(pa.array(idx)).to_pylist()
    for k, r in enumerate(sub):
        r["k"], r["gt"], r["phase"] = k, r.get(f"{role}_gt"), r.get(f"{role}_phase") if has_phase else None
        r["end"] = r["pos"] + len(r["ref"]) - 1
    by: dict[tuple, list[dict]] = defaultdict(list)
    for r in sub:
        if r["gt"] in ("het",) + CARRIES_BOTH:
            by[(r["chrom"], r["csq_transcript"])].append(r)
    new: dict[int, dict] = {}

    def joint(a: dict, b: dict):
        mid = ""
        for p in range(a["end"] + 1, b["pos"]):
            base = (ref_fetch(a["chrom"], p) or "").upper()
            if base not in ("A", "C", "G", "T"):
                return None
            mid += base
        c = gm.annotate(a["chrom"], a["pos"], a["ref"] + mid + b["ref"], a["alt"] + mid + b["alt"])
        return c if c.transcript == a["csq_transcript"] else None

    name = lambda r: r["csq_hgvs_c"] or f"{r['pos']}{r['ref']}>{r['alt']}"
    away = lambda a, b: "right beside it" if b["pos"] - a["end"] - 1 == 0 else f"{b['pos'] - a['end'] - 1} bases away"
    for rows in by.values():
        rows.sort(key=lambda r: (r["pos"], r["end"]))
        used: set[int] = set()
        for a, b in zip(rows, rows[1:]):
            if a["k"] in used or b["pos"] <= a["end"] or b["pos"] - a["end"] - 1 > MAX_GAP:
                continue
            if (len(a["alt"]) - len(a["ref"]) + len(b["alt"]) - len(b["ref"])) % 3:
                continue
            c = joint(a, b)
            if c is None or c.consequence == "frameshift":
                continue
            used |= {a["k"], b["k"]}
            stats["frameshift_pairs_restoring_the_frame"] += 1
            for me, o in ((a, b), (b, a)):
                same = _same_copy(me, o, germline)
                if germline and me["gt"] in CARRIES_BOTH and o["gt"] == "het":
                    same = "half"                # one copy carries both, the other this one alone: it stays a frameshift there
                if same is True:
                    change = {f: getattr(c, f) for f in TAKEN}
                    change["read_with"] = name(o)
                    note = (f"read together with {name(o)}, {away(a, b)} on the same copy: the two keep the reading frame; "
                            f"alone this change would read {me['csq_hgvs_p']}")
                    stats["records_read_together"] += 1
                elif same is None:
                    change = {"lof_type": None, "nmd": None, "frac_lost": None}
                    note = (f"{name(o)} is {away(a, b)} and the caller did not say whether it is on the same copy; if it is, "
                            f"the two keep the reading frame ({c.hgvs_p or c.hgvs_c}) and this is no frameshift, so loss of function is not assumed")
                    stats["records_loss_of_function_not_assumed"] += 1
                elif same == "half":
                    change = {}
                    note = f"on one copy this is read together with {name(o)}, which keeps the reading frame there: {c.hgvs_p or c.hgvs_c}"
                else:
                    change = {}
                    note = f"the other copy of the gene carries {name(o)}, {away(a, b)}"
                change["note"] = "; ".join(x for x in (me.get("csq_note"), note) if x)
                new[idx[me["k"]]] = change
    if not new:
        return variants, stats
    out, rows = variants, sorted(new)
    for f in TAKEN + ("note", "read_with"):
        col_name = "csq_consequence" if f == "consequence" else f"csq_{f}"
        hit = [r for r in rows if f in new[r]]
        if not hit or col_name not in out.column_names:
            continue
        col = out[col_name].combine_chunks()
        mask = pa.array([False] * n).to_numpy(zero_copy_only=False)
        mask[hit] = True
        out = out.set_column(out.column_names.index(col_name), col_name,
                             pc.replace_with_mask(col, pa.array(mask), pa.array([new[r][f] for r in hit], type=col.type)))
    return out, stats
