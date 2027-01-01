"""From a result table to the evidence file to the report sections."""
import json

import pyarrow as pa
import pyarrow.parquet as pq

from fakes import fetcher, label, medicine, paper, study
from varanno.cli import main
from varanno.evidence import collect as C
from varanno.evidence import render
from varanno.report import build, to_html

INC = "Inclusion Criteria:\n* Melanoma with a BRAF V600E mutation.\nExclusion Criteria:\n* Pregnancy."
LABEL = "TAFINLAR is indicated for unresectable or metastatic melanoma with BRAF V600E mutation as detected by an FDA-approved test. ( 1.1 )"
NEW = "NEWRAF is indicated for melanoma with a BRAF V600E mutation. ( 1.1 )"
EU = "Dabrafenib as monotherapy is indicated for:  the treatment of adult patients with unresectable or metastatic melanoma with a BRAF V600 mutation. the adjuvant treatment of melanoma."


def _table(tmp_path, mode="tumour", profile="commercial"):
    base = {"ref": "A", "alt": "T", "csq_transcript": "ENST1", "csq_consequence": "missense", "germline_evidence": "[]", "germline_points": 0}
    rows = [dict(base, chrom="7", pos=140753336, csq_gene="BRAF", csq_hgvs_c="c.1799T>A", csq_hgvs_p="p.Val600Glu", csq_aa_change="V600E", csq_exon="15/18",
                 reported_class="oncogenic", reported_basis="CIViC assertion AID7", oncogenicity_class="oncogenic", germline_class="uncertain",
                 amp_tier="I-A", amp_tier_basis="EID1", report_as="somatic", origin="somatic", origin_basis="0 of 40 reads in the normal",
                 amp_tier_records=json.dumps([{"record": "EID1", "tier": "I-A", "type": "PREDICTIVE", "significance": "SENSITIVITYRESPONSE", "disease": "Melanoma",
                                               "therapies": "Dabrafenib|Trametinib", "same_tumour": True, "link": "https://civicdb.org/evidence/1", "match": "exact", "profile": "BRAF V600E"}])),
            dict(base, chrom="1", pos=1000, csq_gene="GENE2", csq_hgvs_c="c.5C>T", csq_hgvs_p="p.Ala2Val", csq_aa_change="A2V", csq_exon="1/3",
                 reported_class="uncertain", reported_basis="computed by varanno", oncogenicity_class="uncertain", germline_class="uncertain",
                 amp_tier="III", amp_tier_basis=None, report_as="somatic", origin="somatic", origin_basis="", amp_tier_records="[]")]
    if mode == "germline":
        rows = [dict(rows[0], reported_class="pathogenic", germline_class="pathogenic")]
        for r in rows:
            r.pop("report_as")
    out = tmp_path / "r.parquet"
    pq.write_table(pa.Table.from_pylist(rows), out)
    (tmp_path / "r.parquet.run.json").write_text(json.dumps({"profile": profile, "varanno_version": "0.1.0", "run_at": "2027-01-01T00:00:00+00:00", "sources_used": [],
                                                              "run": {"mode": mode, "samples": {}, "tumour_type": "melanoma" if mode == "tumour" else None,
                                                                      "germline_rules": "x", "somatic_rules": "y"}}))
    return out


def _web(tmp_path, **kw):
    hist = {"results": [{"submissions": [{"submission_type": "ORIG", "submission_status": "AP", "submission_status_date": "20130529"}]}]}
    rules = [("clinicaltrials.gov", 200, lambda u: {"totalCount": 1, "studies": [] if "pageSize=1&" in u else [study("NCT00000003", "Newraf in melanoma", INC)]}),
             ("label.json", 200, {"results": [label("set-taf", "DABRAFENIB", "Tafinlar", "NDA202806", LABEL), label("set-new", "NEWRAFENIB", "Newraf", "NDA299999", NEW)]}),
             ("drugsfda.json", 200, hist),
             ("ema.europa.eu", 200, {"data": [medicine("EMEA/H/C/1", "dabrafenib", "Tafinlar", EU), medicine("EMEA/H/C/2", "eurafenib", "Euraf", EU.replace("Dabrafenib", "Euraf"))]}),
             ("europepmc", 200, {"hitCount": 6, "resultList": {"result": [paper(99100000 + i, f"BRAF V600E in melanoma, part {i}", "Text.", cited=i) for i in range(6)]}})]
    return fetcher(rules, tmp_path / "cache", **kw)


def test_evidence_is_collected_for_listed_variants_only_and_reaches_the_report(tmp_path):
    out = _table(tmp_path)
    fx, web = _web(tmp_path)
    s = C.collect(out, country="India", fetcher=fx)
    assert s["variants_searched"] == 1 and s["errors"] == 0                      # the uncertain Tier III variant is not in the report, so not searched
    assert s["trials"] == {"trials_asking_for_an_alteration": 1} and s["approvals"] == {"labelled_indications": 2}
    ev = json.loads((tmp_path / "r.parquet.evidence.json").read_text())
    assert list(ev["variants"]) == ["chr7:140753336 A>T (GRCh38)"] and ev["tumour_type"] == "melanoma" and ev["country"] == "India"
    assert {x["source"] for x in ev["sources"]} == {"europepmc", "clinicaltrials_gov", "openfda", "ema"} and all(x["requests"] for x in ev["sources"])
    # nothing about the patient leaves the machine: only gene, variant and tumour type appear in any request
    assert not any("GENE2" in c or "r.parquet" in c for c in web.calls)
    rep = build(out)
    v = rep["sections"][0]["variants"][0]
    pe = v["published_evidence"]
    assert [i["drug"] for i in pe["approvals"]["indications"]] == ["DABRAFENIB", "NEWRAFENIB"]
    assert [i["in_curated_evidence"] for i in pe["approvals"]["indications"]] == [True, False]
    assert [(i["drug"], i["in_curated_evidence"], i["names_tumour_type"]) for i in pe["approvals_eu"]["indications"]] == [("dabrafenib", True, True), ("eurafenib", False, True)]
    html = to_html(rep)
    assert "EMA-authorised indications naming this biomarker (European Union)" in html and "European Medicines Agency" in html
    assert pe["trials"]["trials"][0]["nct"] == "NCT00000003" and pe["trials"]["searched"]["requests"] >= 2        # the log is counted, not copied
    assert len(pe["literature"]["papers"]) == 6 and rep["evidence"]["variants_with_evidence"] == 1 and rep["evidence"]["stale"] is False
    page = to_html(rep)
    for text in ("FDA-labelled indications naming this biomarker (United States)", "Open clinical trials whose record asks for this alteration",
                 "Published papers naming this variant", "NCT00000003", "Sites in India: Tata Memorial Hospital, Mumbai", '<span class="new">new</span>',
                 "Melanoma with a BRAF V600E mutation", "Data provided by the U.S. Food and Drug Administration", "ClinicalTrials.gov, U.S. National Library of Medicine",
                 "Eligibility has to be confirmed in the trial record", "No statement in those sections is a conclusion of this report"):
        assert text in page, text
    assert page.count('<span class="new">new</span>') == 2          # one in the US list, one in the EU list


def test_a_report_without_a_search_says_so(tmp_path):
    out = _table(tmp_path)
    rep = build(out)
    assert rep["evidence"] is None and render.NOT_SEARCHED in rep["limits"]
    assert "published_evidence" not in rep["sections"][0]["variants"][0] and "were not searched for this report" in to_html(rep)


def test_a_failed_search_is_reported_as_not_searched_never_as_nothing_found(tmp_path):
    out = _table(tmp_path)
    rules = [("clinicaltrials.gov", 403, 'request blocked: "clinicaltrials.gov" is not allowed'), ("api.fda.gov", 500, "down"),
             ("europepmc", 200, {"hitCount": 0, "resultList": {"result": []}})]
    fx, _ = fetcher(rules, tmp_path / "c")
    s = C.collect(out, fetcher=fx)
    assert s["errors"] == 3                                   # trials, US labels and the EU table (no answer at all)
    page = to_html(build(out))
    assert page.count("Not searched:") == 3 and "the network policy of this environment refused the request" in page and "This is not a negative result" in page
    assert "No paper naming this variant was found." in page and "No open trial asking" not in page


def test_germline_reports_get_literature_only_and_old_searches_are_flagged(tmp_path):
    out = _table(tmp_path, mode="germline")
    fx, web = _web(tmp_path)
    C.collect(out, fetcher=fx)
    assert all("europepmc" in c for c in web.calls)
    p = tmp_path / "r.parquet.evidence.json"
    ev = json.loads(p.read_text())
    assert set(ev["variants"]["chr7:140753336 A>T (GRCh38)"]) >= {"literature"} and "trials" not in ev["variants"]["chr7:140753336 A>T (GRCh38)"]
    ev["oldest_answer_used"] = "2026-01-01T00:00:00+00:00"
    p.write_text(json.dumps(ev))
    rep = build(out)
    assert rep["evidence"]["stale"] and any("days old" in x for x in rep["limits"]) and "Search again before use" in to_html(rep)


def test_a_source_the_licence_profile_excludes_is_not_asked(tmp_path, monkeypatch):
    out = _table(tmp_path)
    from varanno import registry
    real = registry.load_registry()
    blocked = dict(real, openfda=registry.Source("openfda", "drug-approvals", "test", "confirm", "https://x", "2027-01-01"))
    monkeypatch.setattr(C, "load_registry", lambda: blocked)
    fx, web = _web(tmp_path)
    s = C.collect(out, fetcher=fx)
    assert s["skipped_by_licence"] == ["approvals"] and not any("api.fda.gov" in c for c in web.calls)
    assert "Not searched under this licence profile: approvals" in to_html(build(out))


def test_text_from_the_services_cannot_inject_markup(tmp_path):
    out = _table(tmp_path)
    rules = [("clinicaltrials.gov", 200, lambda u: {"totalCount": 1, "studies": [] if "pageSize=1&" in u else [
                 study("NCT00000003", "<script>alert(1)</script>", "Inclusion Criteria:\n* BRAF V600E <img src=x onerror=alert(1)> mutation.")]}),
             ("api.fda.gov", 404, "{}"), ("europepmc", 200, {"hitCount": 1, "resultList": {"result": [paper(99100001, 'BRAF V600E "><script>x</script>', "t")]}})]
    fx, _ = fetcher(rules, tmp_path / "c")
    C.collect(out, fetcher=fx)
    page = to_html(build(out))
    assert "<script>alert" not in page and "<img" not in page and "<script>x" not in page and "&lt;script&gt;alert(1)" in page


def test_command_line_runs_offline_from_the_cache(tmp_path, capsys):
    out = _table(tmp_path)
    fx, _ = _web(tmp_path)
    C.collect(out, fetcher=fx, cache_dir=tmp_path / "cache")
    assert main(["evidence", str(out), "--cache", str(tmp_path / "cache"), "--offline"]) == 0
    s = json.loads(capsys.readouterr().out)
    assert s["variants_searched"] == 1 and s["errors"] == 0 and all(v["requests"] == v["from_cache"] for v in s["requests"].values())


def test_copy_number_changes_and_fusions_get_the_same_sections(tmp_path):
    out = _table(tmp_path)
    meta = json.loads((tmp_path / "r.parquet.run.json").read_text())
    meta["run"]["structural"] = {"events": [
        {"type": "fusion", "gene5": "EML4", "gene3": "ALK", "breakpoint5": "2:1", "breakpoint3": "2:2", "reads": 29, "in_frame": True, "tier": "I-A", "tier_basis": "x",
         "records": [{"record": "EID1", "therapies": "Crizotinib"}]},
        {"type": "deletion", "gene": "CDKN2A", "log2": -3.0, "copies": 0, "gene_fraction": 1.0, "where": "chr9:1-2", "tier": "II-C", "tier_basis": "x", "records": []}], "notes": []}
    (tmp_path / "r.parquet.run.json").write_text(json.dumps(meta))
    alk = "XALKORI is indicated for metastatic NSCLC whose tumors are anaplastic lymphoma kinase (ALK)-positive. ( 1.1 )"
    pd1 = "IMMUNO is indicated for NSCLC with no EGFR or ALK genomic tumor aberrations. ( 1.1 )"
    rules = [("clinicaltrials.gov", 200, lambda u: {"totalCount": 1, "studies": [] if "pageSize=1&" in u else [
                 study("NCT00000009", "ALK trial", "Inclusion Criteria:\n* Documented ALK rearrangement.\nExclusion Criteria:\n* Pregnancy.")]}),
             ("label.json", 200, {"results": [label("s1", "CRIZOTINIB", "Xalkori", "NDA202570", alk), label("s2", "IMMUNOMAB", "Immuno", "BLA1", pd1)]}),
             ("drugsfda.json", 200, {"results": []}),
             ("ema.europa.eu", 200, {"data": [medicine("EMEA/H/C/9", "lorlatinib", "Lorviqua", "Lorviqua is indicated for adults with ALK-positive advanced NSCLC.")]}),
             ("europepmc", 200, {"hitCount": 1, "resultList": {"result": [paper(99200001, "EML4-ALK fusion in lung cancer", "Text.")]}})]
    fx, web = fetcher(rules, tmp_path / "cache")
    s = C.collect(out, fetcher=fx)
    assert s["variants_searched"] == 3 and s["errors"] == 0
    ev = json.loads((tmp_path / "r.parquet.evidence.json").read_text())["variants"]
    f = ev["EML4::ALK fusion"]
    assert f["finding"] == "fusion" and [i["drug"] for i in f["approvals"]["indications"]] == ["CRIZOTINIB"]
    assert f["approvals"]["indications"][0]["in_curated_evidence"] is True and [i["drug"] for i in f["approvals"]["restrictions"]] == ["IMMUNOMAB"]
    assert f["approvals"]["indications"][0]["match"]["level"] == "gene_fusion" and [i["drug"] for i in f["approvals_eu"]["indications"]] == ["lorlatinib"]
    assert f["trials"]["trials"][0]["match"]["level"] == "gene_fusion" and f["literature"]["papers"][0]["found_in"] == "title"
    assert 'TITLE_ABS:"EML4-ALK"' in f["literature"]["searched"]["title_abstract_query"]
    assert ev["CDKN2A deletion"]["approvals"]["indications"] == []
    page = to_html(build(out))
    assert "Published papers naming this finding" in page and "names a fusion or rearrangement of the gene, partner not named" in page and "NCT00000009" in page
    rep = build(out)
    named = {v["name"]: v for sec in rep["sections"] for v in sec["variants"] if v.get("event")}
    assert set(named) == {"EML4::ALK fusion", "CDKN2A deep deletion"} and all("published_evidence" in v for v in named.values())


def test_high_mutation_burden_and_stated_msi_are_searched_as_biomarkers(tmp_path):
    out = _table(tmp_path)
    meta = json.loads((tmp_path / "r.parquet.run.json").read_text())
    meta["run"]["tmb"] = {"per_megabase": 14.2, "high": True, "high_at": 10, "mutations": 475, "coding_megabases": 33.4, "notes": []}
    (tmp_path / "r.parquet.run.json").write_text(json.dumps(meta))
    pem = ("KEYTRUDA is indicated for unresectable or metastatic microsatellite instability-high (MSI-H) or mismatch repair deficient (dMMR) solid tumors. ( 1.1 ) "
           "KEYTRUDA is indicated for tumor mutational burden-high (TMB-H) [≥10 mutations/megabase] solid tumors. ( 1.2 )")
    rules = [("clinicaltrials.gov", 200, lambda u: {"totalCount": 2, "studies": [] if "pageSize=1&" in u else [
                 study("NCT00000011", "Immunotherapy in MSI-H tumours", "Inclusion Criteria:\n* MSI-H or dMMR solid tumour.\n* TMB-H (at least 10 mut/Mb) is allowed."),
                 study("NCT00000012", "Chemotherapy in MSS tumours", "Inclusion Criteria:\n* Microsatellite stable (MSS) tumour.")]}),
             ("label.json", 200, {"results": [label("s1", "PEMBROLIZUMAB", "Keytruda", "BLA125514", pem)]}), ("drugsfda.json", 200, {"results": []}),
             ("ema.europa.eu", 200, {"data": [medicine("EMEA/H/C/9", "dostarlimab", "Jemperli", "Jemperli is indicated for dMMR/MSI-H endometrial cancer.")]}),
             ("europepmc", 200, {"hitCount": 0, "resultList": {"result": []}})]
    fx, web = fetcher(rules, tmp_path / "cache")
    C.collect(out, fetcher=fx, biomarkers=["msi-high"])
    ev = json.loads((tmp_path / "r.parquet.evidence.json").read_text())
    assert ev["biomarkers"] == ["Microsatellite instability: high", "Tumour mutational burden: high"]       # MSI as stated, TMB from the run itself
    msi, tmb = (ev["variants"][k] for k in ev["biomarkers"])
    assert msi["basis"].startswith("stated by the laboratory") and tmb["basis"].startswith("14.2 mutations per megabase")
    assert [t["nct"] for t in msi["trials"]["trials"]] == ["NCT00000011"] and [t["nct"] for t in msi["trials"]["excluding"]] == ["NCT00000012"]
    assert [t["nct"] for t in tmb["trials"]["trials"]] == ["NCT00000011"]
    assert [i["drug"] for i in msi["approvals"]["indications"]] == ["PEMBROLIZUMAB"] and "TMB-H" in tmb["approvals"]["indications"][0]["match"]["sentence"]
    assert [i["drug"] for i in msi["approvals_eu"]["indications"]] == ["dostarlimab"] and tmb["approvals_eu"]["indications"] == []
    page = to_html(build(out))
    assert "Tumour-wide biomarkers" in page and "Microsatellite instability: high" in page and "14.2 mutations per megabase" in page
    # without a high burden and without a stated biomarker nothing is searched
    meta["run"]["tmb"]["high"] = False
    (tmp_path / "r.parquet.run.json").write_text(json.dumps(meta))
    C.collect(out, fetcher=fx)
    assert json.loads((tmp_path / "r.parquet.evidence.json").read_text())["biomarkers"] == [] and "Tumour-wide biomarkers" not in to_html(build(out))
