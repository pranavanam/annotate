"""Left-alignment of insertions and deletions before look-up."""
from varanno.normalize import normalize
from varanno.reference import Genome, near_exons

from test_consequence import build

SEQ = "ACGTTTTTGCAGCAGCAGTCA"     # 1-based: T run at 4..8, CAG repeat from 10


def fetch(chrom, pos):
    return SEQ[pos - 1] if 1 <= pos <= len(SEQ) else ""


def test_indels_in_repeats_move_left():
    assert normalize("1", 8, "TG", "G", fetch) == ("1", 3, "GT", "G")          # one T of the run deleted, written at its right end
    assert normalize("1", 8, "T", "TT", fetch) == ("1", 3, "G", "GT")          # one T more
    assert normalize("1", 15, "GCAG", "G", fetch) == ("1", 8, "TGCA", "T")     # one unit of the repeat deleted
    assert normalize("1", 5, "T", "A", fetch) == ("1", 5, "T", "A")            # substitutions never move


def test_without_the_reference_the_indel_stays():
    assert normalize("1", 7, "TT", "T") == ("1", 7, "TT", "T")
    known_from = 6
    part = lambda c, p: fetch(c, p) if p >= known_from else ""
    assert normalize("1", 8, "TG", "G", part) == ("1", 6, "TT", "T")           # moves as far as the reference is known


def test_genome_reader(tmp_path):
    fa = tmp_path / "g.fa"
    lines = [SEQ[i:i + 6] for i in range(0, len(SEQ), 6)]
    fa.write_text(">chr1 test\n" + "\n".join(lines) + "\n>chr2\nGGGG\n")
    (tmp_path / "g.fa.fai").write_text(f"chr1\t{len(SEQ)}\t11\t6\t7\nchr2\t4\t{11 + len(SEQ) + len(lines) + 6}\t4\t5\n")
    g = Genome(fa)
    assert "".join(g.base("1", p) for p in range(1, len(SEQ) + 1)) == SEQ
    assert g.base("chr2", 4) == "G" and g.base("1", 0) == "" and g.base("1", 999) == "" and g.base("7", 1) == ""
    assert normalize("chr1", 8, "TG", "G", g.base) == ("1", 3, "GT", "G")


def test_gene_models_serve_the_reference_near_exons():
    gm, g, row = build("+")
    base = near_exons(gm)
    s, e = row["exon_starts"][1], row["exon_ends"][1]
    for p in (s - 60, s, e, e + 60):
        assert base("1", p) == g[p - 1]
    assert base("1", 5) == "" and base("9", s) == ""
