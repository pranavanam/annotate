"""Consequence caller fixes from the January 2027 audit."""
import pytest

from test_consequence import build, gpos


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("alt", ["<DEL>", "<NON_REF>", "*", "N", "A[2:321["])
def test_symbolic_alleles_are_never_read_as_sequence(strand, alt):
    gm, g, row = build(strand)
    p = gpos(row, 50)
    c = gm.annotate("1", p, g[p - 1], alt)
    # before the audit these came out as frameshift or missense, and a frameshift is PVS1 evidence
    assert c.consequence == "other" and c.lof_type is None and c.hgvs_c is None and c.hgvs_p is None
    assert c.gene == "GENE1" and "not interpreted" in c.note


@pytest.mark.parametrize("strand", ["+", "-"])
def test_insertion_between_exon_and_intron_is_coding(strand):
    """One base inserted exactly at an exon edge lengthens the exon: a
    frameshift. It used to be called an untranslated-region variant."""
    gm, g, row = build(strand)
    s2, e2 = row["exon_starts"][1], row["exon_ends"][1]
    # a base that cannot be absorbed by the neighbouring sequence, so no equivalent spelling exists
    for anchor, neighbour in ((e2, e2 + 1), (s2 - 1, s2)):
        base = next(b for b in "ACGT" if b not in (g[anchor - 1], g[neighbour - 1]))
        c = gm.annotate("1", anchor, g[anchor - 1], g[anchor - 1] + base)
        assert c.consequence in ("frameshift", "stop_gained") and c.lof_type in ("frameshift", "nonsense"), (anchor, c)
        assert c.hgvs_p is not None


@pytest.mark.parametrize("strand", ["+", "-"])
def test_three_bases_inserted_at_an_exon_edge_keep_the_frame(strand):
    gm, g, row = build(strand)
    e2 = row["exon_ends"][1]
    c = gm.annotate("1", e2, g[e2 - 1], g[e2 - 1] + ("CAC" if strand == "+" else "GTG"))
    assert c.consequence in ("inframe_insertion", "stop_gained", "missense", "splice_region")
    assert c.consequence != "utr"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_insertion_beside_the_start_codon_in_the_utr_stays_noncoding(strand):
    gm, g, row = build(strand)
    a = gpos(row, 0)
    anchor = a - 1 if strand == "+" else a
    c = gm.annotate("1", anchor, g[anchor - 1], g[anchor - 1] + "C")
    assert c.consequence == "utr" and c.lof_type is None
