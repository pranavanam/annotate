"""Inherited copy number variants: the ACMG/ClinGen position-based scoring, the readers, and the report section."""
import gzip

import pytest

from varanno.germline import cnv as C

R = C.load_rules()


def gene(name, start, exons, cds, strand="+", hi=None, ts=None, chrom="1"):
    order = (lambda x: x) if strand == "+" else (lambda x: list(reversed(x)))
    return C.Gene(name, chrom, strand, exons[0][0], exons[-1][1], order(exons), order(cds), hi, ts)


# HI: four coding exons of 100, 50 (out of frame alone), 90 and 120 bases, forward strand
HI = gene("HIGENE", 1000, [(1000, 1199), (2000, 2049), (3000, 3089), (4000, 4300)], [(1100, 1199), (2000, 2049), (3000, 3089), (4000, 4119)], hi=3)
REV = gene("REVGENE", 20000, [(20000, 20200), (21000, 21099), (22000, 22300)], [(20100, 20200), (21000, 21099), (22000, 22100)], strand="-", hi=3)
TS = gene("TSGENE", 50000, [(50000, 50500)], [(50100, 50400)], ts=3)
REC = gene("RECGENE", 60000, [(60000, 60500)], [(60100, 60400)], hi=30)
PLAIN = [gene(f"G{i}", 0, [(100000 + i * 1000, 100000 + i * 1000 + 500)], [(100000 + i * 1000 + 100, 100000 + i * 1000 + 400)]) for i in range(60)]


def dosage(pathogenic=()):
    d = C.Dosage(regions_loaded=True)
    d.genes["1"] = sorted([HI, REV, TS, REC] + PLAIN, key=lambda g: g.start)
    d.regions["1"] = [C.Region("R1", "benign stretch", "1", 300000, 400000, 40, 40), C.Region("R2", "recurrent region", "1", 500000, 600000, 3, 3)]
    d.pathogenic["1"] = sorted(pathogenic)
    return d


def codes(r):
    return {e["code"]: e["points"] for e in r["evidence"] if e["points"]}


def test_whole_gene_and_region():
    d = dosage()
    r = C.classify("chr1", 900, 4400, "loss", d)
    assert r["class"] == "Pathogenic" and codes(r) == {"2A": 1.0} and r["dosage_genes"] == ["HIGENE"]
    assert C.classify("1", 49000, 51000, "gain", d)["class"] == "Pathogenic"
    assert C.classify("1", 49000, 51000, "loss", d)["class"] == "Uncertain significance"       # triplosensitive only
    assert C.classify("1", 499000, 601000, "loss", d)["class"] == "Pathogenic"
    part = C.classify("1", 550000, 601000, "gain", d)
    assert part["class"] == "Uncertain significance" and any(e["code"] == "2B" and "50%" in e["detail"] for e in part["evidence"])


def test_partial_overlap_of_a_haploinsufficient_gene():
    d = dosage()
    assert codes(C.classify("1", 500, 1150, "loss", d)) == {"2C-1": 0.9}                 # 5' end with coding sequence
    assert codes(C.classify("1", 500, 1050, "loss", d)) == {}                              # 5' untranslated part only
    assert codes(C.classify("1", 4200, 5000, "loss", d)) == {}                             # 3' untranslated part only
    assert codes(C.classify("1", 3900, 5000, "loss", d)) == {"2D-3": 0.3}                  # last coding exon, nothing known there
    assert codes(C.classify("1", 3900, 5000, "loss", dosage([4050]))) == {"2D-2": 0.9}
    assert codes(C.classify("1", 2900, 5000, "loss", d)) == {"2D-4": 0.9}
    # the reverse strand gene: its 5' end is at the high coordinate
    assert codes(C.classify("1", 21900, 23000, "loss", d)) == {"2C-1": 0.9}
    assert codes(C.classify("1", 19000, 20250, "loss", d)) == {"2D-3": 0.3}


def test_deletions_and_duplications_inside_a_gene():
    d = dosage()
    out = C.classify("1", 1900, 2100, "loss", d)                 # exon 2 only: 50 bases, out of frame
    assert codes(out) == {"2E": 0.9} and out["class"] == "Likely pathogenic"
    inframe = C.classify("1", 2900, 3200, "loss", d)             # exon 3 only: 90 bases, in frame, a quarter of the protein
    assert codes(inframe) == {"2E": 0.45} and "in frame" in inframe["evidence"][1]["detail"]
    assert codes(C.classify("1", 1300, 1800, "loss", d)) == {}   # intron only
    assert codes(C.classify("1", 1900, 2100, "gain", d)) == {"2I": 0.45}
    assert codes(C.classify("1", 2900, 3200, "gain", d)) == {}   # in frame duplication
    assert codes(C.classify("1", 900, 4400, "gain", d)) == {}    # whole haploinsufficient gene duplicated: no evidence


def test_benign_regions_gene_number_and_empty_stretches():
    d = dosage()
    assert C.classify("1", 310000, 320000, "loss", d)["class"] == "Benign"
    assert C.classify("1", 310000, 320000, "gain", d)["class"] == "Benign"
    more = C.classify("1", 290000, 320000, "loss", d)
    assert more["class"] == "Uncertain significance" and more["points"] == -0.6 and any(e["code"] == "2G" for e in more["evidence"])
    assert C.classify("1", 100000, 100000 + 24 * 1000, "loss", d)["points"] == 0.45       # 25 genes
    big = C.classify("1", 100000, 100000 + 34 * 1000 + 500, "loss", d)                    # 35 genes
    assert big["class"] == "Likely pathogenic" and big["gene_names"][-1] == "and 5 more"
    assert C.classify("1", 100000, 100000 + 34 * 1000 + 500, "gain", d)["points"] == 0.45  # gains need 50 for 0.90
    assert C.classify("1", 100000, 100000 + 49 * 1000 + 500, "gain", d)["class"] == "Likely pathogenic"
    assert "carrier" in C.classify("1", 59000, 61000, "loss", d)["notes"][0]
    with pytest.raises(ValueError):
        C.classify("1", 1, 2, "inversion", d)


def test_readers(tmp_path):
    vcf = tmp_path / "sv.vcf.gz"
    body = "\n".join([
        "##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
        "chr1\t899\tdel1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=4400\tGT\t0/1\t0/0",
        "chr1\t48999\tdup1\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;SVLEN=2001\tGT\t0/0\t0/1",
        "chr1\t999\tcnv1\tN\t<CNV>\t.\tPASS\tEND=2000\tGT:CN\t./.:1\t./.:2",
        "chr1\t999\tinv1\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=2000\tGT\t0/1\t0/1", ""])
    with gzip.open(vcf, "wt") as fh:
        fh.write(body)
    got, skipped = C.read_cnvs(vcf)
    assert [(v["id"], v["start"], v["end"], v["type"]) for v in got] == [("del1", 900, 4400, "loss")] and skipped["not carried by the sample"] == 2
    got, skipped = C.read_cnvs(vcf, "S2")
    assert [(v["id"], v["start"], v["end"], v["type"]) for v in got] == [("dup1", 49000, 51000, "gain")]
    with pytest.raises(C.SampleNotFound):
        C.read_cnvs(vcf, "S9")
    bed = tmp_path / "calls.bed"
    bed.write_text("chrom\tstart\tend\ttype\nchr1\t899\t4400\tDEL\nchr1\t48999\t51000\tgain\nchr1\t5\t9\tINV\n")
    got, skipped = C.read_cnvs(bed)
    assert [(v["start"], v["end"], v["type"]) for v in got] == [(900, 4400, "loss"), (49000, 51000, "gain")] and skipped == {"type INV not read": 1}


def test_report_item():
    from varanno.report import _cnv
    c = C.classify("1", 900, 4400, "loss", dosage()) | {"genotype": "0/1", "copies": None}
    item = _cnv(c)
    assert item["name"] == "chr1:900-4,400 deletion (3.5 kb)" and item["class"] == "pathogenic" and "2A +1.00" in item["tier_basis"]
