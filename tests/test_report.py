"""Report draft: sections, panel filter, HTML safety."""
import json
from pathlib import Path

import pytest

from varanno.ingest import clinvar
from varanno.pipeline import run
from varanno.report import build, read_panel, to_html, write

DATA = Path(__file__).parent / "data"
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def _run(tmp_path, samples, lines, **kw):
    clinvar.ingest(DATA / "clinvar_mini.vcf", tmp_path / "bundles")
    f = tmp_path / "s.vcf"
    f.write_text(HEAD + "\t".join(samples) + "\n" + "".join("\t".join(x) + "\n" for x in lines))
    out = tmp_path / "r.parquet"
    run(f, out, tmp_path / "bundles", **kw)
    return out


def test_germline_report_lists_findings_and_records_versions(tmp_path):
    out = _run(tmp_path, ["P1"], [("chr1", "1000", ".", "G", "A", ".", ".", ".", "GT:AD:DP", "0/1:15,16:31"),
                                  ("chr2", "42", ".", "C", "G", ".", ".", ".", "GT:AD:DP", "1/1:0,30:30")], ancestry="sas")
    rep = build(out, patient_id="P-1")
    assert rep["mode"] == "germline" and rep["ancestry"] == "South Asian" and rep["variants_analysed"] == 2
    plp = rep["sections"][0]["variants"]
    assert [v["genomic"] for v in plp] == ["chr1:1000 G>A (GRCh38)"]
    v = plp[0]
    assert v["class"] == "pathogenic" and v["class_basis"].startswith("ClinVar VCV") and v["computed_class"] == "uncertain"
    assert v["zygosity"] == "heterozygous" and v["depth"] == 31
    assert rep["counts"]["uncertain_not_listed"] == 1
    assert rep["methods"]["sources"][0]["source"] == "clinvar" and rep["methods"]["germline_rules"]
    page = to_html(rep)
    assert "Draft for research use" in page and "P-1" in page and "pathogenic" in page and "clinvar" in page


def test_tumour_report_separates_somatic_from_germline(tmp_path):
    out = _run(tmp_path, ["T", "N"], [
        ("chr1", "1000", ".", "G", "A", ".", ".", ".", "GT:AD:DP", "0/1:30,28:58", "0/1:22,20:42"),
        ("chr7", "3000", ".", "A", "T", ".", ".", ".", "GT:AD:DP", "0/1:80,20:100", "0/0:50,0:50")], tumour="T", normal="N", tumour_type="melanoma")
    rep = build(out)
    titles = [s["title"] for s in rep["sections"]]
    assert rep["mode"] == "tumour" and rep["tumour_type"] == "melanoma" and len(titles) == 3
    other, germ = rep["sections"][1]["variants"], rep["sections"][2]["variants"]
    assert [v["genomic"] for v in other] == ["chr7:3000 A>T (GRCh38)"] and other[0]["class"] == "oncogenic" and other[0]["allele_fraction"] == "20%"
    assert other[0]["origin"] == "somatic" and other[0]["conditions"] is None
    assert [v["genomic"] for v in germ] == ["chr1:1000 G>A (GRCh38)"] and germ[0]["normal_allele_fraction"] == "47.6%"
    s = write(out, tmp_path / "rep.html", patient_id="X")
    assert json.loads((tmp_path / "rep.json").read_text())["patient_id"] == "X" and s["mode"] == "tumour"


def test_panel_limits_the_analysis_and_says_so(tmp_path):
    out = _run(tmp_path, ["P1"], [("chr1", "1000", ".", "G", "A", ".", ".", ".", "GT:AD:DP", "0/1:15,16:31")])
    panel = tmp_path / "panel.txt"
    panel.write_text("# my panel\nBRCA1\nbrca2  comment\n\n")
    assert read_panel(panel) == ["BRCA1", "BRCA2"]
    rep = build(out, read_panel(panel), "Breast")
    assert rep["variants_analysed"] == 0 and rep["panel"] == {"name": "Breast", "genes": 2, "variants_outside_panel": 1}
    assert "None found." in to_html(rep) and "1 variants outside it not analysed" in to_html(rep)
    (tmp_path / "empty.txt").write_text("# nothing\n")
    with pytest.raises(ValueError, match="no gene symbols"):
        read_panel(tmp_path / "empty.txt")


def test_report_escapes_text_and_refuses_other_tables(tmp_path):
    rep = {"title": "T", "status": "s", "patient_id": "<script>alert(1)</script>", "samples": None, "ancestry": None, "tumour_type": None,
           "panel": None, "variants_analysed": 0, "counts": {}, "sections": [], "limits": [], "methods": {"sources": []}}
    assert "<script>alert" not in to_html(rep) and "&lt;script&gt;" in to_html(rep)
    from varanno.annotate import annotate
    clinvar.ingest(DATA / "clinvar_mini.vcf", tmp_path / "bundles")
    annotate(DATA / "sample.vcf", tmp_path / "bundles", tmp_path / "a.parquet")
    with pytest.raises(ValueError, match="not written by"):
        build(tmp_path / "a.parquet")


def test_report_shows_variants_where_the_computed_class_is_more_severe(tmp_path):
    """ClinVar (two stars) says benign, the computed evidence says likely
    pathogenic: the variant must not vanish from the report."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    from varanno.report import CLASH_TITLE

    out = _run(tmp_path, ["P1"], [("chr1", "1000", ".", "G", "A", ".", ".", ".", "GT:AD:DP", "0/1:15,16:31"),
                                  ("chr2", "42", ".", "C", "G", ".", ".", ".", "GT:AD:DP", "1/1:0,30:30")])
    assert CLASH_TITLE not in [s["title"] for s in build(out)["sections"]]        # nothing to show: no extra section
    t = pq.read_table(out)
    rows = t.to_pylist()
    i = next(n for n, r in enumerate(rows) if r["pos"] == 42)
    rows[i] |= {"reported_class": "benign", "reported_basis": "ClinVar VCV1 (2 stars)", "germline_class": "likely_pathogenic"}
    pq.write_table(pa.Table.from_pylist(rows, schema=t.schema), out)
    rep = build(out)
    clash = next(s for s in rep["sections"] if s["title"] == CLASH_TITLE)
    assert [v["genomic"] for v in clash["variants"]] == ["chr2:42 C>G (GRCh38)"]
    assert clash["variants"][0]["class"] == "benign" and clash["variants"][0]["computed_class"] == "likely_pathogenic"
    assert CLASH_TITLE in to_html(rep)
