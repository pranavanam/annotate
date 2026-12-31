import pytest
from varanno.normalize import norm_chrom, normalize, variant_key

SEQ = {"1": "GCACACAG"}
fetch = lambda chrom, pos: SEQ[chrom][pos - 1]


@pytest.mark.parametrize("raw,want", [("chr1", "1"), ("CHRX", "X"), ("chrM", "MT"), ("MT", "MT"), ("y", "Y"), ("22", "22")])
def test_norm_chrom(raw, want):
    assert norm_chrom(raw) == want


def test_snv_unchanged():
    assert normalize("chr1", 100, "g", "a") == ("1", 100, "G", "A")


def test_trim_shared_suffix_and_prefix():
    # CAGT>CT is the deletion of AG, minimal form CAG>C at the same position
    assert normalize("1", 2000, "CAGT", "CT") == ("1", 2000, "CAG", "C")
    # padded SNV
    assert normalize("1", 10, "ACG", "ATG") == ("1", 11, "C", "T")


def test_left_align_deletion_in_repeat():
    # delete CA at positions 6-7 of GCACACAG; leftmost form is pos 1 GCA>G
    assert normalize("1", 5, "ACA", "A", fetch) == ("1", 1, "GCA", "G")


def test_left_align_insertion_in_repeat():
    assert normalize("1", 7, "A", "ACA", fetch) == ("1", 1, "G", "GCA")


def test_without_reference_never_shifts():
    assert normalize("1", 5, "ACA", "A") == ("1", 5, "ACA", "A")


def test_symbolic_passthrough():
    assert normalize("1", 5, "A", "<DEL>") == ("1", 5, "A", "<DEL>")


def test_key():
    assert variant_key("chr1", 5, "a", "t") == "1-5-A-T"
