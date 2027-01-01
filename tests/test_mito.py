"""Mitochondrial variants: the genetic code, names, frequency rules and the report."""
import gzip

import pyarrow.parquet as pq
import pytest

from varanno.bundle import frequency_chromosomes
from varanno.consequence import GeneModels, revcomp
from varanno.germline.engine import classify, load_rules, mito_evidence
from varanno.ingest import gnomad_mito, mitotip
from varanno.ingest.genemodels import add_mito
from varanno.mito import Mito, genomic_name, translate_mt

# a protein gene on the forward strand ending in an incomplete stop (T, finished by the poly-A tail),
# a transfer RNA gene, and a protein gene on the reverse strand
PLUS = "ATAGCCTGAACCT"            # Met Ala Trp Thr, then T + AA = stop
MINUS = "ATGCCCAAATAA"            # Met Pro Lys stop
GENES = [
    {"gene": "MT-P", "gene_id": "G1", "transcript": "T1", "biotype": "protein_coding", "strand": "+", "start": 101, "end": 113, "cds_seq": PLUS},
    {"gene": "MT-TX", "gene_id": "G2", "transcript": "T2", "biotype": "Mt_tRNA", "strand": "+", "start": 120, "end": 130, "cds_seq": None},
    {"gene": "MT-M", "gene_id": "G3", "transcript": "T3", "biotype": "protein_coding", "strand": "-", "start": 201, "end": 212, "cds_seq": MINUS},
]


@pytest.fixture
def mito():
    return Mito([dict(g) for g in GENES])


def test_mitochondrial_code_differs_from_the_nuclear_one():
    assert translate_mt("ATATGAAGA") == "MW*"           # nuclear reading would be Ile, stop, Arg
    assert translate_mt(PLUS) == "MAWT*"                # the lone T is completed to TAA


def test_names():
    assert genomic_name(3243, "A", "G") == "m.3243A>G"
    assert genomic_name(9205, "TA", "") == "m.9205_9206del"
    assert genomic_name(3271, "", "C") == "m.3270_3271insC"


def test_tga_is_tryptophan_not_a_stop(mito):
    c = mito.annotate(109, "A", "G")                    # TGA -> TGG, both tryptophan
    assert (c.gene, c.consequence, c.hgvs_c, c.hgvs_p) == ("MT-P", "synonymous", "m.109A>G", "p.Trp3=")
    c = mito.annotate(108, "G", "A")                    # TGA -> TAA
    assert (c.consequence, c.hgvs_p, c.lof_type) == ("stop_gained", "p.Trp3Ter", "nonsense")
    assert c.frac_lost == pytest.approx(0.5)


def test_missense_and_arginine_codons_that_stop(mito):
    c = mito.annotate(104, "G", "A")                    # GCC -> ACC
    assert (c.consequence, c.hgvs_p, c.aa_change) == ("missense", "p.Ala2Thr", "A2T")
    c = mito.annotate(105, "CC", "GA")                  # GCC -> GGA, glycine; AGA would have been a stop
    assert c.hgvs_p == "p.Ala2Gly"
    c = mito.annotate(104, "GC", "AG")                  # GCC -> AGC serine, not a stop
    assert c.consequence == "missense"
    c = mito.annotate(104, "GCC", "AGA")                # AGA stops in mitochondria
    assert (c.consequence, c.hgvs_p) == ("stop_gained", "p.Ala2Ter")


def test_start_codons(mito):
    c = mito.annotate(103, "A", "G")                    # ATA -> ATG: still a start
    assert c.consequence == "synonymous" and "also starts" in c.note
    c = mito.annotate(102, "T", "C")                    # ATA -> ACA
    assert (c.consequence, c.hgvs_p, c.lof_type) == ("start_lost", "p.Met1?", "start_loss")


def test_stop_codon_and_frameshift(mito):
    assert mito.annotate(113, "T", "").consequence == "stop_lost"       # the incomplete stop is deleted
    assert mito.annotate(113, "T", "C").consequence == "stop_lost"
    c = mito.annotate(105, "C", "")
    assert (c.consequence, c.lof_type) == ("frameshift", "frameshift") and c.hgvs_p.startswith("p.Trp3")   # GC + T still reads alanine
    assert mito.annotate(104, "GCC", "").consequence == "inframe_deletion"


def test_reverse_strand_gene(mito):
    # the gene's codon 2 (CCC) is GGG at 207-209 on the forward strand
    assert revcomp(MINUS)[6:9] == "GGG"
    c = mito.annotate(208, "G", "T")                    # CCC -> CAC
    assert (c.gene, c.consequence, c.hgvs_c, c.hgvs_p) == ("MT-M", "missense", "m.208G>T", "p.Pro2His")


def test_rna_genes_and_non_coding(mito):
    c = mito.annotate(125, "A", "G")
    assert (c.gene, c.consequence) == ("MT-TX", "other") and "transfer RNA" in c.note
    c = mito.annotate(150, "T", "C")
    assert (c.gene, c.consequence, c.hgvs_c) == (None, "intergenic", "m.150T>C")
    assert "not interpreted" in mito.annotate(112, "CTAAA", "").note     # runs out of the gene


def test_gene_models_hand_chrM_to_the_mitochondrial_reader(tmp_path):
    gff = tmp_path / "x.gff3"
    gff.write_text(
        "MT\tinsdc\tgene\t101\t113\t.\t+\t.\tID=gene:G1;Name=MT-P;gene_id=G1\n"
        "MT\tinsdc\tmRNA\t101\t113\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;biotype=protein_coding;transcript_id=T1\n"
        "MT\tinsdc\tncRNA_gene\t120\t130\t.\t+\t.\tID=gene:G2;Name=MT-TX;gene_id=G2\n"
        "MT\tinsdc\ttRNA\t120\t130\t.\t+\t.\tID=transcript:T2;Parent=gene:G2;biotype=Mt_tRNA;transcript_id=T2\n")
    fa = tmp_path / "cds.fa"
    fa.write_text(f">T1.1 cds\n{PLUS}\n")
    assert add_mito(tmp_path, gff, fa, "vtest") == {"mitochondrial_genes": 2, "mitochondrial_dropped": 0}
    folder = tmp_path / "genemodels" / "vtest"
    import pyarrow as pa
    from varanno.ingest.genemodels import SCHEMA
    pq.write_table(pa.Table.from_pylist([], schema=SCHEMA), folder / "data.parquet")
    gm = GeneModels.load(folder / "data.parquet")
    c = gm.annotate("MT", 107, "TG", "TA")              # the shared first base is trimmed; TGA -> TAA
    assert (c.gene, c.hgvs_c, c.consequence) == ("MT-P", "m.108G>A", "stop_gained")
    assert gm.annotate("1", 100, "A", "G").consequence == "intergenic"


def test_frequency_rules():
    rules = load_rules(None)
    row = {"chrom": "MT", "csq_consequence": "missense", "gnomad_mito_an": 56000, "gnomad_mito_filter": "PASS"}
    codes = lambda **kw: [e.code for e in mito_evidence(row | kw, rules, True)]
    assert codes(gnomad_mito_af_hom=0.02, gnomad_mito_af_het=0.0) == ["BA1"]
    assert codes(gnomad_mito_af_hom=0.007, gnomad_mito_af_het=0.0) == ["BS1"]
    assert codes(gnomad_mito_af_hom=0.0002, gnomad_mito_af_het=0.0002) == []
    assert codes(gnomad_mito_af_hom=0.0, gnomad_mito_af_het=0.00001) == ["PM2_Supporting"]
    assert codes(gnomad_mito_af_hom=0.0, gnomad_mito_af_het=0.0, gnomad_mito_filter="npg") == ["PM2_Supporting"]
    assert codes(gnomad_mito_af_hom=0.02, gnomad_mito_af_het=0.0, gnomad_mito_filter="artifact_prone_site") == ["frequency_not_used"]
    # not in the data at all: absent when the data is loaded, nothing when it is not
    assert [e.code for e in mito_evidence({"chrom": "MT"}, rules, True)] == ["PM2_Supporting"]
    assert mito_evidence({"chrom": "MT"}, rules, False) == []


def test_classification_uses_only_the_mitochondrial_rules():
    rules = load_rules(None)
    common = {"chrom": "MT", "csq_consequence": "missense", "gnomad_mito_an": 56000, "gnomad_mito_af_hom": 0.3, "gnomad_mito_af_het": 0.0}
    assert classify(common, rules, have_frequency_data=True).classification == "benign"
    # a nuclear frequency column must not leak in, and no nuclear decay logic for a stop
    stop = {"chrom": "MT", "csq_gene": "MT-CO1", "csq_consequence": "stop_gained", "csq_lof_type": "nonsense", "csq_frac_lost": 0.6,
            "csq_nmd": "predicted", "gnomad_af": 0.4}
    r = classify(stop, rules, have_frequency_data=True)
    assert [e.code for e in r.evidence] == ["PM2_Supporting", "PVS1_Strong"] and r.classification == "uncertain"
    late = classify(stop | {"csq_frac_lost": 0.05}, rules, have_frequency_data=False)
    assert [e.code for e in late.evidence] == ["PVS1_Moderate"]
    silent = {"chrom": "MT", "csq_consequence": "synonymous", "csq_protein_pos": 40, "csq_protein_len": 300}
    assert [e.code for e in classify(silent, rules).evidence] == ["BP7"]
    # the stop codon, and a base two genes share, get no silent-change credit
    assert classify(silent | {"csq_protein_pos": 301}, rules).evidence == []
    assert classify(silent | {"csq_note": "also inside MT-ATP8"}, rules).evidence == []


def test_ingest_and_which_chromosomes_have_frequency(tmp_path):
    vcf = tmp_path / "chrM.vcf.gz"
    with gzip.open(vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chrM\t73\t.\tA\tG\t.\tPASS\tAN=56164;AC_hom=40199;AC_het=6;AF_hom=0.715743;AF_het=0.00010683;max_hl=1.0;mitotip_score=1.5;hap_faf_hom=0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.104|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0|0.0;faf_hapmax_hom=0.104\n"
                 "chrM\t5920\t.\tG\tA\t.\tnpg\tAN=56432;AC_hom=0;AC_het=0;AF_hom=0.0;AF_het=0.0;max_hl=0.0\n")
    m = gnomad_mito.ingest(vcf, tmp_path)
    assert (m["rows"], m["source"], m["commercial_use"], m["key"]) == (2, "gnomad_mito", "yes", "variant")
    rows = pq.read_table(tmp_path / "gnomad_mito" / "v3.1" / "data.parquet").to_pylist()
    assert rows[0]["chrom"] == "MT" and rows[0]["ac_hom"] == 40199 and rows[0]["af_hom"] == pytest.approx(0.715743)
    assert not any("mitotip" in k for k in rows[0])      # third-party scores are not carried
    assert rows[0]["hapmax"] == "J" and rows[0]["faf_hapmax_hom"] == pytest.approx(0.104) and rows[1]["hapmax"] is None
    assert frequency_chromosomes(tmp_path, mito=True) == {"MT"}
    assert frequency_chromosomes(tmp_path) is None        # the tumour side does not read it


def test_report_shows_heteroplasmy():
    from varanno.report import _variant, _variant_html
    r = {"chrom": "MT", "pos": 3243, "ref": "A", "alt": "G", "csq_gene": "MT-TL1", "csq_hgvs_c": "m.3243A>G", "csq_consequence": "other",
         "reported_class": "pathogenic", "germline_class": "uncertain", "germline_evidence": "[]", "sample_gt": "het", "sample_vaf": 0.35,
         "sample_dp": 4000, "gnomad_mito_an": 56383, "gnomad_mito_af_hom": 0.0, "gnomad_mito_af_het": 0.000106}
    v = _variant(r, "germline")
    assert v["name"] == "MT-TL1 m.3243A>G" and v["zygosity"] is None and v["mitochondrial"]
    html = _variant_html(v)
    assert "heteroplasmy" in html and "heterozygous" not in html and "in all copies in" in html


def test_lineage_frequency_is_off_by_default_and_strong_benign_when_on():
    rules = load_rules(None)
    row = {"chrom": "MT", "csq_consequence": "missense", "gnomad_mito_an": 56000, "gnomad_mito_filter": "PASS",
           "gnomad_mito_af_hom": 0.003, "gnomad_mito_af_het": 0.0, "gnomad_mito_faf_hapmax_hom": 0.05, "gnomad_mito_hapmax": "K"}
    assert "lineage_min_af" not in rules["mitochondrial"]                  # off unless the laboratory switches it on
    assert classify(row, rules, have_frequency_data=True).evidence == []
    on = {**rules, "mitochondrial": rules["mitochondrial"] | {"lineage_min_af": 0.01}}
    r = classify(row, on, have_frequency_data=True)
    assert [e.code for e in r.evidence] == ["BS1"] and "lineage K" in r.evidence[0].detail and r.classification == "likely_benign"
    assert classify(row | {"gnomad_mito_faf_hapmax_hom": 0.004}, on, have_frequency_data=True).evidence == []


def test_mitotip_counts_only_in_the_outer_quarters(tmp_path):
    f = tmp_path / "mitotip_scores.txt"
    f.write_text("Position\trCRS\tAlt\tMitoTIP_Score\tQuartile\tCount\tPercentage\tMitomap_Status\n"
                 "577\tG\t:\t20.38\tQ1\t0\t0.000\tAbsent\n577\tG\tA\t17.75\tQ1\t0\t0.000\tAbsent\n578\tT\tC\t5.1\tQ4\t3\t0.005\tPresent\n")
    m = mitotip.ingest(f, tmp_path, "vtest")
    assert (m["rows"], m["deletions_left_out"], m["commercial_use"], m["licence"]) == (2, 1, "yes", "CC BY 3.0")
    rows = pq.read_table(tmp_path / "mitotip" / "vtest" / "data.parquet").to_pylist()
    assert (rows[0]["chrom"], rows[0]["pos"], rows[0]["ref"], rows[0]["alt"], rows[0]["quartile"]) == ("MT", 577, "G", "A", "Q1")
    rules = load_rules(None)
    code = lambda q: [e.code for e in classify({"chrom": "MT", "csq_consequence": "other", "mitotip_quartile": q, "mitotip_score": 10.0}, rules).evidence]
    assert (code("Q1"), code("Q2"), code("Q3"), code("Q4")) == (["PP3"], [], [], ["BP4"])
    off = {**rules, "mitochondrial": rules["mitochondrial"] | {"mitotip": "off"}}
    assert classify({"chrom": "MT", "mitotip_quartile": "Q1", "mitotip_score": 19.0}, off).evidence == []


def test_registry_tags_for_mitochondrial_sources():
    from varanno.registry import load_registry
    reg = load_registry()
    assert {n: reg[n].commercial_use for n in ("gnomad_mito", "mitotip", "mitomap", "apogee", "helixmtdb", "hmtvar")} == {
        "gnomad_mito": "yes", "mitotip": "yes", "mitomap": "yes", "apogee": "no", "helixmtdb": "confirm", "hmtvar": "confirm"}
    assert not reg["apogee"].allowed("commercial") and not reg["helixmtdb"].allowed("commercial")
