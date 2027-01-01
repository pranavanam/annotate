"""HGVS c. and p. names on the toy genome, both strands."""
import pytest

from varanno.consequence import revcomp, translate
from varanno.hgvs import AA3

from test_consequence import build, gpos, snv, _make_stop


def _tx(row, s):
    return s if row["strand"] == "+" else revcomp(s)


def _del(row, g, first, last):
    """VCF-style deletion of CDS indexes first..last (inclusive), anchored on the base before on the genome."""
    lo, hi = sorted((gpos(row, first), gpos(row, last)))
    return "1", lo - 1, g[lo - 2:hi], g[lo - 2]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_substitutions_in_the_coding_sequence(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    old = cds[12]
    for new in "ACGT":
        if new == old:
            continue
        c = gm.annotate(*snv(row, g, 12, new))
        assert c.hgvs_c == f"c.13{old}>{new}"
        a, b = translate(cds[12:15]), translate(new + cds[13:15])
        if b == "*":
            assert c.hgvs_p == f"p.{AA3[a]}5Ter"
        elif a == b:
            assert c.hgvs_p == f"p.{AA3[a]}5="
        else:
            assert c.hgvs_p == f"p.{AA3[a]}5{AA3[b]}"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_new_stop_is_named_ter_and_start_is_uncertain(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    at, base, k = _make_stop(cds, 3, 12)
    c = gm.annotate(*snv(row, g, at, base))
    assert c.hgvs_p == f"p.{AA3[translate(cds[3 * k:3 * k + 3])]}{k + 1}Ter"
    assert gm.annotate(*snv(row, g, 1, "C")).hgvs_p == "p.Met1?"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_positions_outside_the_coding_sequence(strand):
    gm, g, row = build(strand)
    step = 1 if strand == "+" else -1
    n = len(row["cds_seq"])

    def name(p):
        ref = g[p - 1]
        alt = "A" if ref != "A" else "C"
        return gm.annotate("1", p, ref, alt).hgvs_c, _tx(row, ref), _tx(row, alt)

    for p, want in [(gpos(row, 0) - step, "-1"), (gpos(row, n - 1) + step, "*1"),
                    (gpos(row, 39) + step, "40+1"), (gpos(row, 39) + 5 * step, "40+5"),
                    (gpos(row, 40) - step, "41-1"), (gpos(row, 40) - 12 * step, "41-12")]:
        got, r, a = name(p)
        assert got == f"c.{want}{r}>{a}"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_deletion_and_duplication_move_to_the_3_prime_end_of_a_repeat(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    # a run of one base inside exon 1, away from its edges
    i = next(k for k in range(6, 30) if cds[k] == cds[k + 1] and cds[k - 1] != cds[k])
    j = i
    while cds[j + 1] == cds[i]:
        j += 1
    assert gm.annotate(*_del(row, g, i, i)).hgvs_c == f"c.{j + 1}del"
    assert gm.annotate(*_del(row, g, j, j)).hgvs_c == f"c.{j + 1}del"
    # one more copy of the base, written at the genomic left of the run
    lo = min(gpos(row, i), gpos(row, j))
    c = gm.annotate("1", lo - 1, g[lo - 2], g[lo - 2] + g[lo - 1])
    assert c.hgvs_c == f"c.{j + 1}dup"
    assert c.consequence == "frameshift" and "fsTer" in c.hgvs_p


@pytest.mark.parametrize("strand", ["+", "-"])
def test_in_frame_deletion_and_insertion(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    p = translate(cds)
    # a codon whose neighbours differ, so the deletion cannot be moved along the protein
    k = next(k for k in range(3, 11) if p[k] != p[k + 1] and cds[3 * k:3 * k + 3] != cds[3 * k + 3:3 * k + 6])
    c = gm.annotate(*_del(row, g, 3 * k, 3 * k + 2))
    assert c.consequence == "inframe_deletion"
    assert c.hgvs_p.endswith("del") and c.hgvs_p.startswith("p.")
    lost = int("".join(ch for ch in c.hgvs_p.split("del")[0][5:] if ch.isdigit()))
    assert p[lost - 1] == p[k]                     # the residue named is the kind of residue removed


def test_inversion_and_delins():
    gm, g, row = build("+")
    a = gpos(row, 15)
    ref = g[a - 1:a + 1]
    if revcomp(ref) != ref:
        assert gm.annotate("1", a, ref, revcomp(ref)).hgvs_c in ("c.16_17inv", f"c.16{ref[0]}>{revcomp(ref)[0]}", f"c.17{ref[1]}>{revcomp(ref)[1]}")
    three = g[a - 1:a + 2]
    alt = "".join("A" if b != "A" else "C" for b in three)
    assert gm.annotate("1", a, three, alt).hgvs_c == f"c.16_18delins{alt}"


def test_refseq_number_is_paired_from_the_mane_list(tmp_path):
    import json
    import pyarrow as pa
    import pyarrow.parquet as pq
    from varanno.consequence import GeneModels
    from varanno.ingest.genemodels import add_refseq

    gm, g, row = build("+")
    folder = tmp_path / "genemodels" / "v1"
    folder.mkdir(parents=True)
    pq.write_table(pa.Table.from_pylist([row]), folder / "data.parquet")
    (folder / "manifest.json").write_text("{}")
    mane = tmp_path / "mane.json"
    mane.write_text(json.dumps([
        {"ens_stable_id": "T1", "ens_stable_id_version": "3", "refseq_stable_id": "NM_000001", "refseq_stable_id_version": "4", "mane_type": "MANE SELECT"},
        {"ens_stable_id": "T1", "ens_stable_id_version": "3", "refseq_stable_id": "NM_000002", "refseq_stable_id_version": "1", "mane_type": "MANE PLUS CLINICAL"},
        {"ens_stable_id": "T9", "ens_stable_id_version": "1", "refseq_stable_id": "NM_000009", "refseq_stable_id_version": "1", "mane_type": "MANE SELECT"}]))
    gff = tmp_path / "x.gff3"
    gff.write_text("1\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=transcript:T1;transcript_id=T1;version=3\n")
    assert add_refseq(tmp_path, mane, "v1", gff)["refseq_pairs"] == 1
    c = GeneModels.load(folder / "data.parquet").annotate(*snv(row, g, 12, "A" if row["cds_seq"][12] != "A" else "C"))
    assert c.refseq == "NM_000001.4" and c.transcript == "T1"
    # another version of the Ensembl transcript is not the same sequence for certain: no pairing
    gff.write_text("1\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=transcript:T1;transcript_id=T1;version=2\n")
    m = add_refseq(tmp_path, mane, "v1", gff)
    assert m["refseq_pairs"] == 0 and m["refseq_pairs_left_out_other_version"] == 1
    assert gm.annotate(*snv(row, g, 12, "A" if row["cds_seq"][12] != "A" else "C")).refseq is None
