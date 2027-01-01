"""PP2 (constrained gene with pathogenic missense) and PM4 (protein length change)."""
import pyarrow.parquet as pq
import pytest

from varanno.consequence import translate
from varanno.germline.engine import KnownMissense, constraint_evidence, length_evidence, load_rules
from varanno.ingest import genelevel

from test_consequence import build
from test_hgvs import _del

R = load_rules()


def _known(n_path, n_benign):
    k = lambda p: {"gene": "G", "protein_pos": p, "aa_change": f"A{p}V", "chrom": "1", "pos": 100 + p, "ref": "C", "alt": "T",
                   "record": f"VCV{p}", "stars": 2, "strength": "pathogenic"}
    return KnownMissense([k(p) for p in range(1, n_path + 1)], [{"gene": "G", "protein_pos": 500 + p} for p in range(n_benign)])


def test_pp2_needs_constraint_and_pathogenic_missense_and_few_benign():
    row = {"csq_gene": "G", "csq_consequence": "missense", "gnomad_constraint_mis_z": 4.0}
    code = lambda row, known: [(e.code, e.points) for e in constraint_evidence(row, R, known)]
    assert code(row, _known(10, 0)) == [("PP2", 1)]
    assert code(row, _known(10, 1)) == [("PP2", 1)]              # 1 of 11 is under a tenth
    assert code(row, _known(10, 2)) == []                        # benign missense is not rare here
    assert code(row, _known(4, 0)) == []                         # too few pathogenic missense changes known
    assert code(row | {"gnomad_constraint_mis_z": 3.0}, _known(10, 0)) == []
    assert code(row | {"gnomad_constraint_mis_z": None}, _known(10, 0)) == []
    assert code(row | {"csq_consequence": "synonymous"}, _known(10, 0)) == []
    assert code(row, None) == []


def test_pm4_for_length_changes_outside_repeats():
    code = lambda row: [(e.code, e.points) for e in length_evidence(row, R)]
    base = {"csq_gene": "G", "gencc_best_classification": "Definitive"}
    assert code(base | {"csq_consequence": "inframe_deletion", "csq_repeat_copies": 1}) == [("PM4", 2)]
    assert code(base | {"csq_consequence": "inframe_insertion", "csq_repeat_copies": 0}) == [("PM4", 2)]
    assert code(base | {"csq_consequence": "inframe_deletion", "csq_repeat_copies": 3}) == []      # one unit of a repeat
    assert code(base | {"csq_consequence": "inframe_deletion", "csq_repeat_copies": None}) == []   # could not be checked
    assert code(base | {"csq_consequence": "stop_lost"}) == [("PM4", 2)]
    assert code(base | {"csq_consequence": "missense"}) == []
    assert code({"csq_gene": "G", "gencc_best_classification": "Limited", "csq_consequence": "stop_lost"}) == []


@pytest.mark.parametrize("strand", ["+", "-"])
def test_repeat_copies_counted_from_the_reference(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    for k in range(3, 11):
        gone = cds[:3 * k] + cds[3 * k + 3:]
        same = sum(1 for i in range(len(cds) - 3) if i != 3 * k and cds[:i] + cds[i + 3:] == gone)   # other spellings of this deletion
        c = gm.annotate(*_del(row, g, 3 * k, 3 * k + 2))
        if c.consequence == "inframe_deletion":
            assert c.repeat_copies == same // 3 + 1
    assert gm.annotate("1", 5, "A", "C").repeat_copies is None


def test_constraint_ingest(tmp_path):
    f = tmp_path / "c.tsv"
    f.write_text("gene\tgene_id\ttranscript\tcanonical\tmane_select\tlof.pLI\tlof.oe_ci.upper\tmis.z_score\n"
                 "G1\t1\tNM_1.1\ttrue\ttrue\t0.9\t0.2\t9.9\n"
                 "G1\t1\tENST01\ttrue\ttrue\t0.99\t0.25\t3.5\n"
                 "G1\t1\tENST02\tfalse\tfalse\t0.1\t0.9\t0.1\n"
                 "G2\t2\tENST03\ttrue\ttrue\tNA\tNA\tNA\n")
    m = genelevel.ingest_constraint(f, tmp_path / "b", "v4.1")
    assert (m["rows"], m["key"], m["commercial_use"]) == (2, "gene", "yes")
    rows = pq.read_table(tmp_path / "b/gnomad_constraint/v4.1/data.parquet").to_pylist()
    assert rows[0]["gene"] == "G1" and abs(rows[0]["mis_z"] - 3.5) < 1e-6 and abs(rows[0]["loeuf"] - 0.25) < 1e-6
    assert rows[1]["mis_z"] is None
