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


def _seleno(strand="+"):
    """The toy gene with codon 30 turned into an in-frame TGA, as in a selenoprotein."""
    from varanno.consequence import GeneModels, revcomp
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    new = cds[:87] + "TGA" + cds[90:]
    row = dict(row, cds_seq=new)
    g = list(g)
    for i, b in zip(range(87, 90), "TGA"):
        p = gpos(row, i)
        g[p - 1] = b if strand == "+" else revcomp(b)
    g = "".join(g)
    row["exon_window_seqs"] = [g[s - 1 - 60:e + 60] for s, e in zip(row["exon_starts"], row["exon_ends"])]
    return GeneModels([row]), g, row


@pytest.mark.parametrize("strand", ["+", "-"])
def test_selenocysteine_codon_is_not_a_stop(strand):
    from varanno.consequence import revcomp, translate
    gm, g, row = _seleno(strand)
    t = gm.by_chrom["1"][0]
    assert translate(t.seq)[29] == "U" and translate(t.seq).count("*") == 1

    def call(i, base):
        p = gpos(row, i)
        return gm.annotate("1", p, g[p - 1], base if strand == "+" else revcomp(base))

    # a change after the Sec codon gets its protein name (it got none before)
    i = 40 * 3
    c = call(i, next(b for b in "ACGT" if b != row["cds_seq"][i]))
    assert c.hgvs_p is not None and c.hgvs_p.startswith("p.") and "41" in c.hgvs_p
    # Sec to a real stop is a nonsense change (it was called silent)
    c = call(88, "A")                                   # TGA -> TAA
    assert c.consequence == "stop_gained" and c.lof_type == "nonsense" and c.hgvs_p == "p.Sec30Ter"
    # Sec to cysteine is a missense change (it was called a stop-loss)
    c = call(89, "C")                                   # TGA -> TGC
    assert c.consequence == "missense" and c.hgvs_p == "p.Sec30Cys" and c.aa_change == "U30C"


def test_start_codon_other_than_atg():
    """37 MANE Select transcripts start at CTG, GTG or similar. A change that
    leaves that codon as it is must not be called a start loss."""
    from varanno.consequence import GeneModels
    gm, g, row = build("+")
    a = gpos(row, 0)
    g2 = g[:a - 1] + "CTG" + g[a + 2:]
    row = dict(row, cds_seq="CTG" + row["cds_seq"][3:], exon_window_seqs=[g2[s - 1 - 60:e + 60] for s, e in zip(row["exon_starts"], row["exon_ends"])])
    gm = GeneModels([row])
    assert gm.annotate("1", a + 1, "T", "C").consequence == "start_lost"          # CTG -> CCG
    # inserting TG after the C keeps CTG as the first codon: a frameshift, not a start loss
    c = gm.annotate("1", a, "C", "CTG")
    assert c.consequence in ("frameshift", "stop_gained") and c.lof_type != "start_loss"


def test_btd_exception_is_named_on_mane_select():
    from varanno.germline.engine import load_rules
    btd = next(x for x in load_rules()["frequency"]["ba1_exceptions"] if x["gene"] == "BTD")
    assert btd["hgvs_c"] == "c.1270G>C" and btd["clinvar"] == 1900


@pytest.mark.parametrize("strand", ["+", "-"])
def test_insertion_in_the_stop_codon_that_keeps_the_protein_is_not_a_truncation(strand):
    """TAA with an A inserted after the first A is still TAA: p.Ter=. It was
    called stop-gained, which counts as loss of function."""
    from varanno.consequence import GeneModels, revcomp
    gm, g, row = build(strand)
    gm = GeneModels([dict(row, exon_window_seqs=None)])        # no reference windows: no equivalent spelling to fall back on
    p2, p3 = gpos(row, len(row["cds_seq"]) - 2), gpos(row, len(row["cds_seq"]) - 1)      # the two A of TAA
    anchor = min(p2, p3)
    c = gm.annotate("1", anchor, g[anchor - 1], g[anchor - 1] + ("A" if strand == "+" else "T"))
    assert c.consequence == "synonymous" and c.lof_type is None and "unchanged" in c.note, c


@pytest.mark.parametrize("strand", ["+", "-"])
def test_edge_insertion_that_brings_its_own_splice_bases_is_uncertain(strand):
    from varanno.consequence import revcomp
    gm, g, row = build(strand)
    s2, e2 = row["exon_starts"][1], row["exon_ends"][1]
    # right edge of exon 2: donor on the plus strand (GT), acceptor on the minus strand (CT on the forward strand)
    ins = "GTCCCC" if strand == "+" else "CTCCCC"
    c = gm.annotate("1", e2, g[e2 - 1], g[e2 - 1] + ins)
    assert c.consequence == "splice_region" and c.lof_type is None and "uncertain" in c.note


@pytest.mark.parametrize("strand", ["+", "-"])
def test_variant_just_before_the_transcript_is_given_the_gene(strand):
    """Promoter hotspots (TERT) used to come out intergenic with no gene, so
    no evidence could ever attach to them."""
    gm, g, row = build(strand)
    p = row["tx_start"] - 20 if strand == "+" else row["tx_end"] + 20
    ref = g[p - 1]
    alt = "A" if ref != "A" else "C"
    c = gm.annotate("1", p, ref, alt)
    assert (c.gene, c.consequence, c.lof_type) == ("GENE1", "upstream", None)
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    # 5 untranslated bases in the toy transcript, then 20 more
    assert c.hgvs_c == (f"c.-25{ref}>{alt}" if strand == "+" else f"c.-25{comp[ref]}>{comp[alt]}")
    # the other side of the gene is not a promoter
    q = row["tx_end"] + 20 if strand == "+" else row["tx_start"] - 20
    assert gm.annotate("1", q, g[q - 1], "A" if g[q - 1] != "A" else "C").consequence == "intergenic"
    # beyond the window
    far = row["tx_start"] - 500 if strand == "+" else row["tx_end"] + 501
    assert gm.annotate("1", far - (1 if strand == "+" else 0), g[far - 2], "A" if g[far - 2] != "A" else "C").consequence in ("intergenic",)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_repeat_indel_beside_a_splice_site_is_read_in_the_exon(strand):
    """Deleting one copy of a base repeated across the intron-exon boundary can
    be written as removing the splice-site base or the exon's base. The
    sequence keeps its splice site either way, so it is a frameshift, as its
    c. name says. It used to be called a splice-site variant."""
    from varanno.consequence import GeneModels
    gm, g, row = build(strand)
    s2, e2 = row["exon_starts"][1], row["exon_ends"][1]
    # make the first base of the exon the same as the last base of the intron (left edge), on the genome
    g2 = g[:s2 - 1] + g[s2 - 2] + g[s2:]
    import test_consequence as tc
    row2 = dict(row)
    row2["exon_window_seqs"] = [g2[s - 1 - tc.FL:e + tc.FL] for s, e in zip(row["exon_starts"], row["exon_ends"])]
    # the coding sequence changes with the genome base
    base = g2[s2 - 1]
    idx = next(i for i in range(len(row["cds_seq"])) if gpos(row, i) == s2)
    cds = list(row["cds_seq"]); cds[idx] = base if strand == "+" else {"A": "T", "C": "G", "G": "C", "T": "A"}[base]
    row2["cds_seq"] = "".join(cds)
    gm2 = GeneModels([row2])
    # written as a deletion of the last intron base (the splice-site base)
    c = gm2.annotate("1", s2 - 2, g2[s2 - 3:s2 - 1], g2[s2 - 3])
    assert c.consequence in ("frameshift", "stop_gained"), c
    assert "splice site" in c.note and "del" in c.hgvs_c and "+" not in c.hgvs_c and "-" not in c.hgvs_c
