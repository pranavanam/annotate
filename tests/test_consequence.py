"""Consequence caller on a hand-built two-strand toy genome."""
import random

import pytest

from varanno.consequence import GeneModels, revcomp, translate

random.seed(7)
FL = 60


def _intron(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def build(strand="+"):
    """Three coding exons with canonical splice sites. Returns (models, genome, layout)."""
    # coding sequence 5'->3': 60 codons, no internal stop
    cds = "ATG" + "".join(random.choice(["GCT", "GAA", "CTG", "AAA", "CCG", "TGG", "CAG", "TAC"]) for _ in range(58)) + "TAA"
    cuts = [0, 40, 110, len(cds)]                     # exon 2 is 70 bases: skipping it shifts the frame
    ex = [cds[a:b] for a, b in zip(cuts, cuts[1:])]
    tx = "CCCCC" + ex[0] + "GT" + _intron(96) + "AG" + ex[1] + "GT" + _intron(96) + "AG" + ex[2] + "TTTTT"
    g = _intron(500) + (tx if strand == "+" else revcomp(tx)) + _intron(500)
    # genomic exon coordinates (1-based inclusive), ascending
    exons, off = [], 501
    lens = [5 + len(ex[0]), len(ex[1]), len(ex[2]) + 5]
    if strand == "-":
        lens = lens[::-1]
    for i, L in enumerate(lens):
        exons.append((off, off + L - 1))
        off += L + 100
    if strand == "+":
        cds_segs = [(exons[0][0] + 5, exons[0][1]), exons[1], (exons[2][0], exons[2][1] - 5)]
    else:
        cds_segs = [(exons[0][0] + 5, exons[0][1]), exons[1], (exons[2][0], exons[2][1] - 5)]
    row = {"transcript": "T1", "gene": "GENE1", "gene_id": "G1", "chrom": "1", "strand": strand,
           "tx_start": exons[0][0], "tx_end": exons[-1][1],
           "exon_starts": [s for s, _ in exons], "exon_ends": [e for _, e in exons],
           "cds_starts": [s for s, _ in cds_segs], "cds_ends": [e for _, e in cds_segs], "cds_seq": cds, "tag": "MANE_Select",
           "exon_window_seqs": [g[s - 1 - FL:e + FL] for s, e in exons]}
    return GeneModels([row]), g, row


def gpos(row, cds_index):
    """Genomic position of a 0-based CDS index."""
    segs = list(zip(row["cds_starts"], row["cds_ends"]))
    if row["strand"] == "-":
        segs = segs[::-1]
    for s, e in segs:
        n = e - s + 1
        if cds_index < n:
            return s + cds_index if row["strand"] == "+" else e - cds_index
        cds_index -= n
    raise IndexError


def snv(row, g, cds_index, new_base):
    p = gpos(row, cds_index)
    alt = new_base if row["strand"] == "+" else revcomp(new_base)
    return "1", p, g[p - 1], alt


@pytest.mark.parametrize("strand", ["+", "-"])
def test_models_are_self_consistent(strand):
    gm, g, row = build(strand)
    assert translate(row["cds_seq"]).endswith("*")
    # every CDS base read off the genome matches the stored coding sequence
    for i in (0, 1, 2, 39, 40, 109, 110, len(row["cds_seq"]) - 1):
        b = g[gpos(row, i) - 1]
        assert (b if strand == "+" else revcomp(b)) == row["cds_seq"][i]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_missense_synonymous_nonsense(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    # codon 5 (index 12..14): change the first base
    codon = cds[12:15]
    for new in "ACGT":
        if new == codon[0]:
            continue
        mut = new + codon[1:]
        c = gm.annotate(*snv(row, g, 12, new))
        aa_old, aa_new = translate(codon), translate(mut)
        if aa_new == "*":
            assert c.consequence == "stop_gained" and c.lof_type == "nonsense"
        elif aa_new == aa_old:
            assert c.consequence == "synonymous"
        else:
            assert c.consequence == "missense" and c.aa_change == f"{aa_old}5{aa_new}"
        assert c.gene == "GENE1" and c.protein_pos == 5


def _make_stop(cds, first, last):
    """Find a codon in [first, last) that one base change turns into a stop."""
    for k in range(first, last):
        codon = cds[3 * k:3 * k + 3]
        for i in range(3):
            for b in "ACGT":
                if b != codon[i] and translate(codon[:i] + b + codon[i + 1:]) == "*":
                    return 3 * k + i, b, k
    raise AssertionError("no codon can become a stop")


@pytest.mark.parametrize("strand", ["+", "-"])
def test_nmd_predicted_early_and_escaped_in_last_exon(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    i, b, k = _make_stop(cds, 3, 10)            # exon 1: far before the last junction
    c = gm.annotate(*snv(row, g, i, b))
    assert (c.consequence, c.nmd) == ("stop_gained", "predicted")
    assert c.aa_change.endswith("*") and c.frac_lost > 0.8
    i, b, k = _make_stop(cds, 45, 58)           # exon 3, the last exon
    c = gm.annotate(*snv(row, g, i, b))
    assert (c.consequence, c.nmd) == ("stop_gained", "escape")
    i, b, k = _make_stop(cds, 30, 36)           # within 50 bases of the last junction
    c = gm.annotate(*snv(row, g, i, b))
    assert c.nmd == "escape"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_start_lost(strand):
    gm, g, row = build(strand)
    c = gm.annotate(*snv(row, g, 1, "C"))
    assert c.consequence == "start_lost" and c.lof_type == "start_loss"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_canonical_splice_sites(strand):
    gm, g, row = build(strand)
    s2, e2 = row["exon_starts"][1], row["exon_ends"][1]
    for p, want in ((e2 + 1, "splice_donor" if strand == "+" else "splice_acceptor"),
                    (e2 + 2, "splice_donor" if strand == "+" else "splice_acceptor"),
                    (s2 - 1, "splice_acceptor" if strand == "+" else "splice_donor"),
                    (s2 - 2, "splice_acceptor" if strand == "+" else "splice_donor")):
        ref = g[p - 1]
        alt = "A" if ref != "A" else "C"
        c = gm.annotate("1", p, ref, alt)
        assert c.consequence == want
        # exon 2 is 70 bases: skipping it shifts the frame, and with only three
        # exons the new stop falls in the last one, so decay is not predicted
        assert c.lof_type == "splice" and c.nmd == "escape"
    c = gm.annotate("1", e2 + 3, g[e2 + 2], "A" if g[e2 + 2] != "A" else "C")
    assert c.consequence == "splice_region" and c.lof_type is None


@pytest.mark.parametrize("strand", ["+", "-"])
def test_frameshift_and_inframe_deletion(strand):
    gm, g, row = build(strand)
    p = gpos(row, 20)
    lo = min(p, gpos(row, 21))
    c = gm.annotate("1", lo - 1, g[lo - 2:lo], g[lo - 2])          # delete one coding base
    assert c.consequence in ("frameshift", "stop_gained") and c.lof_type in ("frameshift", "nonsense")
    lo = min(gpos(row, 18), gpos(row, 20))
    c = gm.annotate("1", lo - 1, g[lo - 2:lo + 2], g[lo - 2])      # delete three coding bases
    assert c.consequence in ("inframe_deletion", "stop_gained")


def test_intron_and_intergenic():
    gm, g, row = build("+")
    mid = row["exon_ends"][0] + 50
    assert gm.annotate("1", mid, g[mid - 1], "A" if g[mid - 1] != "A" else "C").consequence == "intron"
    assert gm.annotate("1", 10, g[9], "A" if g[9] != "A" else "C").consequence == "intergenic"
    assert gm.annotate("2", 600, "A", "C").gene is None


def test_deletion_in_a_repeat_next_to_a_splice_site_is_not_loss_of_function():
    """Deleting one copy of a repeated unit that straddles the donor site
    leaves the exon and its GT in place, however the VCF spells it."""
    gm, g, row = build("+")
    e1 = row["exon_ends"][0]
    # rebuild the genome so the intron after exon 1 starts GTAAGTAAG...: unit TAAG repeated
    g2 = g[:e1] + "GTAAGTAAGTAAG" + g[e1 + 13:]
    row2 = dict(row, exon_window_seqs=[g2[s - 1 - FL:e + FL] for s, e in zip(row["exon_starts"], row["exon_ends"])])
    gm2 = GeneModels([row2])
    # VCF spelling anchored on the last exon base: deletes G T A A (covers +1, +2)
    c = gm2.annotate("1", e1, g2[e1 - 1:e1 + 4], g2[e1 - 1])
    assert c.consequence not in ("splice_donor", "splice_acceptor") and c.lof_type is None
    # without the reference windows the same call is a splice-site loss
    gm3 = GeneModels([dict(row2, exon_window_seqs=None)])
    assert gm3.annotate("1", e1, g2[e1 - 1:e1 + 4], g2[e1 - 1]).consequence == "splice_donor"


def test_identical_alleles_change_nothing():
    gm, g, row = build("+")
    p = row["exon_ends"][0] + 1
    assert gm.annotate("1", p, g[p - 1], g[p - 1]).consequence == "intergenic"
