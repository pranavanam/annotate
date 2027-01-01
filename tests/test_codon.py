"""Several variants in one codon are read as one protein change when they
are certainly on the same copy, and only then (varanno/codon.py)."""
import pyarrow as pa
import pytest

from test_consequence import build, snv
from varanno.annotate import add_consequences
from varanno.codon import read_together
from varanno.consequence import translate
from varanno.germline.engine import load_rules, predictor_evidence
from varanno.vcf import _call

CODON = 7          # 0-based codon of the toy gene


def _table(gm, g, row, calls, role="sample", codon=CODON):
    """calls: (position in the codon, new base, genotype, phase)."""
    cds = row["cds_seq"]
    CODON = codon
    recs = [snv(row, g, 3 * CODON + k, b) + (gt, ph) for k, b, gt, ph in calls]
    t = pa.table({"chrom": [r[0] for r in recs], "pos": pa.array([r[1] for r in recs], pa.int32()), "ref": [r[2] for r in recs], "alt": [r[3] for r in recs],
                  f"{role}_gt": [r[4] for r in recs], f"{role}_phase": pa.array([r[5] for r in recs], pa.string())})
    return add_consequences(t, gm), cds[3 * CODON:3 * CODON + 3]


def _pair(codon, i, j):
    """New bases for positions i and j of the codon such that neither change alone nor both together make a stop,
    and the joint amino acid differs from the original and from both single readings."""
    for a in "ACGT":
        for b in "ACGT":
            if a == codon[i] or b == codon[j]:
                continue
            one, two, both = list(codon), list(codon), list(codon)
            one[i] = a; two[j] = b; both[i] = a; both[j] = b
            aa = [translate("".join(x)) for x in (one, two, both)]
            if "*" not in aa and aa[2] not in (aa[0], aa[1], translate(codon)) and translate(codon) not in aa[:2]:
                return a, b, "".join(both)
    raise AssertionError("no such pair")


def _two(codon):
    return _pair(codon, 0, 1)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_two_homozygous_variants_in_a_codon_are_one_change(strand):
    gm, g, row = build(strand)
    cds = row["cds_seq"]
    a, b, new = _two(cds[3 * CODON:3 * CODON + 3])
    t, codon = _table(gm, g, row, [(0, a, "hom", None), (1, b, "hom", None)])
    alone = t.column("csq_aa_change").to_pylist()
    out, stats = read_together(t, gm, "sample")
    assert stats == {"codons_with_several_variants": 1, "records_read_together": 2, "records_flagged_phase_unknown": 0}
    want = f"{translate(codon)}{CODON + 1}{translate(new)}"
    assert out.column("csq_aa_change").to_pylist() == [want, want] and want not in alone
    assert all(out.column("csq_read_with").to_pylist())
    assert "alone this change would read" in out.column("csq_note")[0].as_py()
    assert len(set(out.column("csq_hgvs_c").to_pylist())) == 1                    # both records carry the joint name
    # positions, and so every frequency and database look-up, stay those of the single changes
    assert out.column("pos").to_pylist() == t.column("pos").to_pylist()


def test_first_and_third_base_use_the_reference_between_them():
    gm, g, row = build("+")
    for n in range(2, 50):                       # the first codon of the toy gene that allows such a pair
        codon = row["cds_seq"][3 * n:3 * n + 3]
        try:
            a, c, _ = _pair(codon, 0, 2)
            break
        except AssertionError:
            continue
    t, _ = _table(gm, g, row, [(0, a, "hom", None), (2, c, "hom", None)], codon=n)
    fetch = lambda chrom, pos: g[pos - 1]
    out, stats = read_together(t, gm, "sample", fetch)
    assert stats["records_read_together"] == 2
    assert out.column("csq_aa_change")[0].as_py() == f"{translate(codon)}{n + 1}{translate(a + codon[1] + c)}"
    # without a reference for the base in between nothing is joined
    out, stats = read_together(t, gm, "sample", None)
    assert stats["records_read_together"] == 0 and out.column("csq_aa_change").to_pylist() == t.column("csq_aa_change").to_pylist()


def test_phase_decides_for_two_heterozygous_variants():
    gm, g, row = build("+")
    a, b, new = _two(row["cds_seq"][3 * CODON:3 * CODON + 3])
    # not phased: nothing is guessed, the joint reading is given as a possibility
    t, codon = _table(gm, g, row, [(0, a, "het", None), (1, b, "het", None)])
    out, stats = read_together(t, gm, "sample")
    assert stats["records_read_together"] == 0 and stats["records_flagged_phase_unknown"] == 2
    assert out.column("csq_aa_change").to_pylist() == t.column("csq_aa_change").to_pylist()
    assert "did not say whether it is on the same copy" in out.column("csq_note")[0].as_py()
    assert out.column("csq_read_with").to_pylist() == [None, None]
    # phased onto the same copy (Strelka2, Octopus: PS; GATK, Mutect2: PGT and PID)
    t, _ = _table(gm, g, row, [(0, a, "het", "500|1"), (1, b, "het", "500|1")])
    out, stats = read_together(t, gm, "sample")
    assert stats["records_read_together"] == 2 and out.column("csq_aa_change")[0].as_py().endswith(translate(new))
    # phased onto opposite copies: two separate changes, and the report says so
    t, _ = _table(gm, g, row, [(0, a, "het", "500|1"), (1, b, "het", "500|0")])
    out, stats = read_together(t, gm, "sample")
    assert stats["records_read_together"] == 0 and "other copy of the gene carries" in out.column("csq_note")[1].as_py()
    assert out.column("csq_aa_change").to_pylist() == t.column("csq_aa_change").to_pylist()
    # a different phase set says nothing
    t, _ = _table(gm, g, row, [(0, a, "het", "500|1"), (1, b, "het", "900|1")])
    assert read_together(t, gm, "sample")[1]["records_flagged_phase_unknown"] == 2


def test_homozygous_with_heterozygous_and_tumour():
    gm, g, row = build("+")
    a, b, new = _two(row["cds_seq"][3 * CODON:3 * CODON + 3])
    t, codon = _table(gm, g, row, [(0, a, "hom", None), (1, b, "het", None)])
    out, stats = read_together(t, gm, "sample")
    # the heterozygous one is always beside the homozygous one; the homozygous one is alone on the other copy
    assert stats["records_read_together"] == 1
    assert out.column("csq_aa_change")[1].as_py().endswith(translate(new)) and out.column("csq_aa_change")[0].as_py() == t.column("csq_aa_change")[0].as_py()
    assert "on one copy this is read together" in out.column("csq_note")[0].as_py()
    # a tumour: genotypes do not tell which cells or copies carry what, only the caller's phasing does
    t, _ = _table(gm, g, row, [(0, a, "hom", None), (1, b, "hom", None)], role="tumour")
    out, stats = read_together(t, gm, "tumour", germline=False)
    assert stats["records_read_together"] == 0 and stats["records_flagged_phase_unknown"] == 2
    t, _ = _table(gm, g, row, [(0, a, "het", "68477646_A_T|1"), (1, b, "het", "68477646_A_T|1")], role="tumour")
    assert read_together(t, gm, "tumour", germline=False)[1]["records_read_together"] == 2
    # no sample columns: nothing to go on
    out, stats = read_together(t.drop_columns(["tumour_gt", "tumour_phase"]), gm, None)
    assert stats["codons_with_several_variants"] == 0 and out.column("csq_read_with").null_count == 2


def test_phase_is_read_from_the_callers_fields():
    # Strelka2 and Octopus exomes of HG002 (chr1:219610366 and 219610367, opposite copies)
    assert _call("GT:GQ:DP:AD:PS".split(":"), "0|1:76:35:12,23:219610366", 1, phase=True)["phase"] == "219610366|1"
    assert _call("GT:GQ:DP:AD:PS".split(":"), "1|0:85:37:23,14:219610366", 1, phase=True)["phase"] == "219610366|0"
    # SEQC2 Mutect2, RAD51B chr14:68477646: unphased GT with PGT and PID
    assert _call("GT:AD:AF:PGT:PID".split(":"), "0/1:33,5:0.132:0|1:68477646_A_T", 1, phase=True)["phase"] == "68477646_A_T|1"
    assert _call(["GT", "AD"], "0/1:10,10", 1, phase=True)["phase"] is None
    assert _call(["GT", "PS"], "1|1:500", 1, phase=True)["phase"] is None        # on both copies: nothing to phase


def test_a_joined_record_gets_no_prediction_score():
    rules = load_rules()
    name, p = next(iter(rules["predictors"].items()))
    top = max(iv.get("min", 0) for iv in p["intervals"])
    row = {p["column"]: top + 0.001 if top < 1 else 0.999, "csq_consequence": "missense"}
    assert predictor_evidence(row, rules)
    assert predictor_evidence(row | {"csq_read_with": "c.188A>G"}, rules) == []
