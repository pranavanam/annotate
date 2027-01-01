"""Trials, drug labels, literature and the HTTP layer, against a fake network."""
import json

import pytest

from fakes import fetcher, label, paper, study
from varanno.evidence import approvals, literature, trials
from varanno.evidence.fetch import FetchError
from varanno.evidence.mentions import load_aliases, target
from varanno.registry import load_registry

AL = load_aliases()
V600E = target("BRAF", "p.Val600Glu", "c.1799T>A", "V600E", "15/18", "missense", aliases=AL)
G12D = target("KRAS", "p.Gly12Asp", "c.35G>A", "G12D", "2/5", "missense", aliases=AL)
L939W = target("PALB2", "p.Leu939Trp", "c.2816T>G", "L939W", "8/13", "missense", aliases=AL)


# --- HTTP layer --------------------------------------------------------------
def test_answers_are_cached_with_their_time_and_replayed_offline(tmp_path):
    fx, web = fetcher([("example.org/a", 200, {"n": 1})], tmp_path)
    d1, r1 = fx.get_json("https://example.org/a", {"q": "x y"})
    d2, r2 = fx.get_json("https://example.org/a", {"q": "x y"})
    assert d1 == d2 == {"n": 1} and len(web.calls) == 1
    assert r1["from_cache"] is False and r2["from_cache"] is True and r2["retrieved_at"] == r1["retrieved_at"]
    off, web2 = fetcher([], tmp_path, offline=True)
    assert off.get_json("https://example.org/a", {"q": "x y"})[0] == {"n": 1} and web2.calls == []
    with pytest.raises(FetchError, match="offline"):
        off.get_json("https://example.org/other")


def test_rate_limits_are_retried_and_policy_blocks_are_not(tmp_path):
    answers = iter([(429, b"slow down"), (503, b"busy"), (200, b'{"ok": true}')])
    fx, _ = fetcher([])
    fx.transport = lambda url: next(answers)
    assert fx.get_json("https://example.org/x")[0] == {"ok": True}
    fx, web = fetcher([("blocked.example", 403, 'request blocked: "blocked.example" accepts only listed requests')])
    with pytest.raises(FetchError) as e:
        fx.get("https://blocked.example/x")
    assert e.value.blocked and len(web.calls) == 1          # one attempt, no workaround


def test_api_keys_never_reach_the_audit_log(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENFDA_API_KEY", "SECRET123")
    fx, web = fetcher([("api.fda.gov/drug/label.json", 200, {"results": []})], tmp_path)
    approvals.for_variant(V600E, fx)
    assert all("SECRET123" in c for c in web.calls) and "SECRET123" not in json.dumps(fx.log)
    assert "SECRET123" not in "".join(p.read_text() for p in tmp_path.iterdir())


def test_openfda_no_match_is_an_answer_not_an_error():
    fx, _ = fetcher([("api.fda.gov", 404, {"error": {"code": "NOT_FOUND"}})])
    r = approvals.for_variant(V600E, fx)
    assert r["indications"] == [] and r["searched"]["labels_found"] == 0


# --- trials -----------------------------------------------------------------
INC_FOR = "Inclusion Criteria:\n* Melanoma with a BRAF V600E or V600K mutation.\n\nExclusion Criteria:\n* Prior BRAF inhibitor therapy."
INC_GENE = "Inclusion Criteria:\n* Documented BRAF mutation.\nExclusion Criteria:\n* Pregnancy."
WILD = "Inclusion Criteria:\n* Patients must be BRAF wild-type.\nExclusion Criteria:\n* None."
EXCL = "Inclusion Criteria:\n* Advanced melanoma.\nExclusion Criteria:\n* Tumour with BRAF V600E mutation."
BOTH = "Inclusion Criteria:\n* BRAF V600E mutation.\nExclusion Criteria:\n* Known BRAF V600E mutation previously treated."
DRUG = "Inclusion Criteria:\n* Progression on a BRAF inhibitor.\nExclusion Criteria:\n* None."
EXCEPT = "Inclusion Criteria:\n* Melanoma.\nExclusion Criteria:\n* BRAF wild-type tumours."


def test_inclusion_and_exclusion_criteria_are_read_apart():
    inc, exc = trials.split_criteria(INC_FOR)
    assert "V600E" in inc and "V600E" not in exc and "Prior BRAF inhibitor" in exc
    r = lambda c: trials.read_study(study("NCT00000001", "A trial", c), V600E)
    assert (r(INC_FOR)["polarity"], r(INC_FOR)["match"]["level"], r(INC_FOR)["match"]["where"]) == ("for", "variant", "inclusion criteria")
    assert "V600E or V600K" in r(INC_FOR)["match"]["sentence"]
    assert r(INC_GENE)["match"]["level"] == "gene_mutation"
    assert r(WILD)["polarity"] == "against" and r(WILD)["against"]["where"] == "inclusion criteria"
    assert r(EXCL)["polarity"] == "against" and r(EXCL)["against"]["where"] == "exclusion criteria"
    assert r(BOTH)["polarity"] == "conflicting"
    assert r(DRUG)["polarity"] == "none"            # naming the drug class is not asking for the mutation
    # excluding the wild type is asking for the mutation
    assert r(EXCEPT)["polarity"] == "for" and r(EXCEPT)["match"]["where"] == "exclusion criteria (as an exception)"


def _ct(studies, same_ids, total=None):
    def answer(url):
        if "pageSize=1&" in url or url.endswith("pageSize=1"):
            return {"totalCount": total if total is not None else len(studies), "studies": []}
        if "query.cond=" in url:
            return {"totalCount": len(same_ids), "studies": [s for s in studies if s["protocolSection"]["identificationModule"]["nctId"] in same_ids]}
        return {"totalCount": len(studies), "studies": studies}
    return [("clinicaltrials.gov/api/v2/studies", 200, answer)]


def test_trials_are_sorted_by_tumour_type_then_by_how_exactly_they_match(tmp_path):
    studies = [study("NCT00000001", "Gene-level, same tumour", INC_GENE),
               study("NCT00000002", "Variant, same tumour, no Indian site", INC_FOR, countries=(("France", "Gustave Roussy", "Villejuif"),)),
               study("NCT00000003", "Variant, same tumour, Indian site", INC_FOR),
               study("NCT00000004", "Variant, any solid tumour", INC_FOR, conditions=("Advanced Solid Tumors",)),
               study("NCT00000005", "Variant, thyroid", INC_FOR, conditions=("Thyroid Cancer",)),
               study("NCT00000006", "Wild-type only", WILD), study("NCT00000007", "Excluded", EXCL), study("NCT00000008", "Drug class", DRUG),
               study("NCT00000009", "Both", BOTH)]
    fx, web = fetcher(_ct(studies, {"NCT00000001", "NCT00000002", "NCT00000003", "NCT00000006", "NCT00000007", "NCT00000009"}), tmp_path)
    r = trials.match(V600E, "cutaneous melanoma", fx, country="India")
    assert [t["nct"] for t in r["trials"]] == ["NCT00000003", "NCT00000002", "NCT00000001", "NCT00000004", "NCT00000005"]
    assert [t["tumour_scope"] for t in r["trials"]] == ["this tumour type"] * 3 + ["tumours in general", "other tumour type"]
    assert r["trials"][0]["sites_in_country"] == ["Tata Memorial Hospital, Mumbai"] and r["trials"][1]["sites_in_country"] == []
    assert r["counts"]["asks_for_alteration"] == 5 and r["counts"]["excludes_alteration"] == 2 and r["counts"]["conflicting"] == 1
    assert r["counts"]["gene_named_only_or_other_alteration"] == 1 and r["counts"]["by_level"]["variant"] == 4
    assert {t["nct"] for t in r["excluding"]} == {"NCT00000006", "NCT00000007"} and r["conflicting"][0]["nct"] == "NCT00000009"
    # the broader name is searched with the reported one, and every request is on record
    assert r["searched"]["condition_names"] == ["cutaneous melanoma", "melanoma"]
    assert any('query.cond=cutaneous melanoma OR melanoma' in c for c in web.calls)
    assert all(x["retrieved_at"] for x in r["searched"]["requests"]) and all("RECRUITING" in c for c in web.calls)
    assert r["trials"][0]["link"] == "https://clinicaltrials.gov/study/NCT00000003"


def test_a_gene_named_in_thousands_of_trials_is_narrowed_outside_the_tumour_type(tmp_path):
    fx, web = fetcher(_ct([study("NCT00000001", "t", INC_FOR)], {"NCT00000001"}, total=5000), tmp_path)
    r = trials.match(V600E, "melanoma", fx)
    assert r["searched"]["other_tumour_types_narrowed_to"] == ["V600E", "Val600Glu", "V600", "exon 15"]
    assert any('AREA[EligibilityCriteria]("V600E" OR "Val600Glu" OR "V600" OR "exon 15")' in c for c in web.calls)
    assert r["searched"]["records_naming_gene_any_tumour_type"] == 5000


def test_broader_tumour_names():
    assert trials.broader_terms("lung adenocarcinoma") == ["non-small cell lung cancer", "lung cancer"]
    assert trials.broader_terms("colon adenocarcinoma") == ["colorectal cancer"]
    assert trials.broader_terms("melanoma") == [] and trials.broader_terms("something unheard of") == []


def test_parents_from_the_disease_ontology_widen_the_search():
    from varanno.somatic.disease import Diseases
    d = Diseases([{"doid": "1", "name": "cancer", "parents": [], "synonyms": []}, {"doid": "2", "name": "organ system cancer", "parents": ["1"], "synonyms": []},
                  {"doid": "3", "name": "lung cancer", "parents": ["2"], "synonyms": []}, {"doid": "4", "name": "lung non-small cell carcinoma", "parents": ["3"], "synonyms": ["NSCLC"]},
                  {"doid": "5", "name": "lung adenocarcinoma", "parents": ["4"], "synonyms": []}])
    assert trials.ontology_terms(d, "lung adenocarcinoma") == ["lung non-small cell carcinoma", "lung cancer"]      # nearest first, "cancer" left out
    assert trials.ontology_terms(d, "no such tumour") == []


# --- labels -----------------------------------------------------------------
TAF = ("1 INDICATIONS AND USAGE TAFINLAR is a kinase inhibitor indicated as a single agent for the treatment of patients with unresectable or "
       "metastatic melanoma with BRAF V600E mutation as detected by an FDA-approved test. ( 1.1 , 2.1 ) in combination with trametinib, for the "
       "treatment of patients with metastatic non-small cell lung cancer (NSCLC) with BRAF V600E mutation. ( 1.3 , 2.1 ) Limitations of Use: "
       "TAFINLAR is not indicated for treatment of patients with wild-type BRAF solid tumors. ( 1.7 )")
ERB = ("ERBITUX is indicated for K-Ras wild-type, EGFR-expressing, metastatic colorectal cancer as determined by an FDA-approved test. ( 1.2 ) "
       "Limitations of Use: ERBITUX is not indicated for treatment of Ras-mutant colorectal cancer or when the results of the Ras mutation tests are unknown. ( 1.2 )")


def test_label_sentences_and_not_indicated():
    s = approvals.label_sentences(TAF)
    assert len(s) == 3 and s[0].startswith("TAFINLAR is a kinase inhibitor") and s[1].startswith("in combination with trametinib")
    r = approvals.read_label(TAF, V600E)
    assert r["for"].level == "variant" and r["against"] is None       # "not indicated for wild-type BRAF" is not a restriction for a mutant
    r = approvals.read_label(ERB, G12D)
    assert r["for"] is None and "not indicated for treatment of Ras-mutant" in r["against"].sentence


def _fda(labels, subs=None):
    hist = {"results": [{"application_number": "NDA202806", "submissions": subs or [
        {"submission_type": "ORIG", "submission_number": "1", "submission_status": "AP", "submission_status_date": "20130529"},
        {"submission_type": "SUPPL", "submission_number": "30", "submission_status": "AP", "submission_status_date": "20250307", "submission_class_code_description": "Efficacy"},
        {"submission_type": "SUPPL", "submission_number": "31", "submission_status": "AP", "submission_status_date": "20260101", "submission_class_code_description": "Labeling"}]}]}
    return [("api.fda.gov/drug/label.json", 200, {"meta": {"results": {"total": len(labels)}}, "results": labels}),
            ("api.fda.gov/drug/drugsfda.json", 200, hist)]


def test_labelled_indications_for_a_variant(tmp_path):
    labels = [label("set-taf", "DABRAFENIB", "Tafinlar", "NDA202806", TAF, "20260520", "37"),
              label("set-taf-old", "DABRAFENIB", "Tafinlar", "NDA202806", "TAFINLAR is indicated for melanoma.", "20200101", "12"),
              label("set-generic", "DABRAFENIB", "Dabrafenib", "ANDA999999", TAF, "20261201"),
              label("set-new", "NEWRAFENIB", "Newraf", "NDA299999", "NEWRAF is indicated for thyroid cancer with a BRAF V600E mutation.", "20261215")]
    fx, _ = fetcher(_fda(labels), tmp_path)
    r = approvals.for_variant(V600E, fx, "melanoma", known_therapies=["Dabrafenib", "Trametinib"])
    assert [i["drug"] for i in r["indications"]] == ["DABRAFENIB", "NEWRAFENIB"]       # this tumour type first; one label per drug
    d, n = r["indications"]
    assert d["label_set_id"] == "set-taf" and d["label_date"] == "2026-05-20" and d["names_tumour_type"] is True and d["in_curated_evidence"] is True
    assert "melanoma with BRAF V600E mutation" in d["match"]["sentence"] and d["link"].endswith("setid=set-taf")
    assert d["approval"] == {"application": "NDA202806", "first_approved": "2013-05-29", "latest_efficacy_supplement": "2025-03-07"}
    assert n["in_curated_evidence"] is False and n["names_tumour_type"] is False      # the drug the knowledge base does not have yet
    assert r["regulator"] == "FDA (United States)" and r["restrictions"] == []


def test_a_label_that_restricts_use_is_not_listed_as_an_indication(tmp_path):
    fx, _ = fetcher(_fda([label("set-erb", "CETUXIMAB", "Erbitux", "BLA125084", ERB)]), tmp_path)
    r = approvals.for_variant(G12D, fx, "colorectal cancer")
    assert r["indications"] == [] and r["restrictions"][0]["drug"] == "CETUXIMAB"
    assert "Ras-mutant" in r["restrictions"][0]["restriction"]["sentence"]


def test_watch_lists_new_approvals_that_name_a_gene(tmp_path):
    apps = {"meta": {"results": {"total": 3}}, "results": [
        {"application_number": "NDA299999", "sponsor_name": "TEST", "products": [{"brand_name": "NEWRAF"}], "submissions": [
            {"submission_type": "ORIG", "submission_number": "1", "submission_status": "AP", "submission_status_date": "20261215",
             "submission_class_code_description": "Type 1 - New Molecular Entity"}]},
        {"application_number": "NDA202806", "sponsor_name": "TEST", "products": [{"brand_name": "TAFINLAR"}], "submissions": [
            {"submission_type": "SUPPL", "submission_number": "40", "submission_status": "AP", "submission_status_date": "20261120", "submission_class_code_description": "Labeling"},
            {"submission_type": "ORIG", "submission_number": "1", "submission_status": "AP", "submission_status_date": "20130529"}]},
        {"application_number": "ANDA111111", "submissions": [{"submission_type": "ORIG", "submission_number": "1", "submission_status": "AP", "submission_status_date": "20261201"}]}]}
    rules = [(["drugsfda.json", "submission_status_date"], 200, apps),
             (["label.json", "NDA299999"], 200, {"results": [label("set-new", "NEWRAFENIB", "Newraf", "NDA299999", "NEWRAF is indicated for thyroid cancer with a BRAF V600E mutation.", "20261215")]})]
    fx, web = fetcher(rules, tmp_path)
    r = approvals.watch("2026-10-01", "2026-12-31", {"BRAF": ["B-RAF"], "KRAS": ["RAS"]}, fx, known={"BRAF": {"dabrafenib"}})
    assert any("[20261001 TO 20261231]" in c for c in web.calls)
    assert r["searched"]["approvals_and_efficacy_supplements"] == 1      # generics and labelling supplements are not approvals of an indication
    e = r["events"][0]
    assert (e["application"], e["date"], e["kind"], e["drug"]) == ("NDA299999", "2026-12-15", "new approval", "NEWRAFENIB")
    assert e["biomarkers"] == [{"gene": "BRAF", "statement": "indication", "sentence": "NEWRAF is indicated for thyroid cancer with a BRAF V600E mutation", "new_to_knowledge_base": True}]


# --- literature -------------------------------------------------------------
def test_a_paper_is_listed_only_where_the_name_is_confirmed(tmp_path):
    hits = [paper(99000001, "The PALB2 p.Leu939Trp mutation and breast cancer risk", "We genotyped cases.", types=("Journal Article",), cited=8),
            paper(99000002, "Rare variants in PALB2", "Background. We tested PALB2 c.2816T>G in 40,000 women. No association was seen.", licence="cc by", cited=169),
            paper(99000003, "WD40 domain mutants of PALB2", "The L939W mutant showed reduced binding.", cited=110),
            paper(99000004, "PALB2 variants, retracted", "PALB2 L939W is described.", types=("Retracted Publication",)),
            paper(99000005, "A paper about L939 in PALB2", "Nothing specific.", cited=500),                       # index hit, name not in the text
            paper(99000006, "Kinase mutations", "The L939W change in another protein.")]                            # variant named, gene not
    full = [paper(99000010, "Panel testing in Poland", "PALB2 was sequenced.", licence="cc by", pmcid="PMC9000010"),
            paper(99000011, "A closed-access cohort", "PALB2 was sequenced.", pmcid="PMC9000011"),
            paper(99000012, "Non-commercial licence", "PALB2 was sequenced.", licence="cc by-nc", pmcid="PMC9000012")]
    xml = ("<article><front><article-meta/></front><body><sec><p>We sequenced PALB2.</p><p>Park et al. reported that the rare missense variant, "
           "<italic>PALB2</italic> Leu939Trp, alters binding to RAD51C.</p></sec></body></article>")
    rules = [(["europepmc", "/search", "NOT (("], 200, {"hitCount": 3, "resultList": {"result": full}}),
             (["europepmc", "/search"], 200, {"hitCount": 6, "resultList": {"result": hits}}),
             ("PMC9000010/fullTextXML", 200, xml)]
    fx, web = fetcher(rules, tmp_path)
    r = literature.search(L939W, fx)
    got = {p["pmid"]: p for p in r["papers"]}
    assert set(got) == {"99000001", "99000002", "99000003", "99000010"}
    assert got["99000001"]["found_in"] == "title" and got["99000003"]["found_in"] == "abstract" and got["99000010"]["found_in"] == "full text"
    # the sentence is quoted only where the article's licence allows it
    assert got["99000002"]["quote"] == "We tested PALB2 c.2816T>G in 40,000 women." and got["99000003"]["quote"] is None
    assert got["99000010"]["quote"].startswith("Park et al. reported") and "Leu939Trp" in got["99000010"]["quote"]
    assert [p["pmid"] for p in r["papers"]][:1] == ["99000001"]                        # title before abstract before full text
    c = r["counts"]
    assert c["named_in_title_or_abstract"] == 3 and c["named_in_full_text_read_here"] == 1 and c["retracted_left_out"] == 1
    idx = {p["pmid"] for p in r["found_by_index_only"]}
    assert idx == {"99000005", "99000006", "99000011", "99000012"}                    # never shown as confirmed
    assert sum("fullTextXML" in u for u in web.calls) == 1                            # only the reusable full text was fetched
    assert 'TITLE_ABS:"PALB2"' in r["searched"]["title_abstract_query"] and 'TITLE_ABS:"c.2816T>G"' in r["searched"]["title_abstract_query"]
    assert got["99000001"]["link"] == "https://pubmed.ncbi.nlm.nih.gov/99000001/"


def test_common_variants_skip_the_full_text_search_and_drop_duplicate_preprints(tmp_path):
    hits = [paper(99100000 + i, f"BRAF V600E study {i}", "Melanoma.", cited=i, types=("Review",) if i == 3 else ("Journal Article",)) for i in range(8)]
    hits.append(paper("PPR1", "BRAF V600E study 2", "Melanoma.", types=("Preprint",), source="PPR"))
    fx, web = fetcher([(["europepmc", "/search"], 200, {"hitCount": 9, "resultList": {"result": hits}})], tmp_path)
    r = literature.search(V600E, fx, ["melanoma"])
    assert r["searched"]["full_text_query"] is None and len(web.calls) == 2                # the second is the residue-only search
    assert 'TITLE_ABS:"codon 600"' in r["searched"]["residue_query"] and 'TITLE_ABS:"BRAFV600E"' in r["searched"]["title_abstract_query"]
    assert r["residue"]["papers"] == []                                                    # the same papers are not listed twice
    assert len(r["papers"]) == 8 and all(p["names_tumour_type"] for p in r["papers"]) and r["counts"]["by_type"] == {"review": 1}
    assert all("preprint" not in p["types"] for p in r["papers"])


def test_a_variant_with_no_name_is_not_searched():
    t = target("BRAF", aliases=AL)
    fx, web = fetcher([])
    assert literature.search(t, fx)["papers"] == [] and web.calls == []


# --- licences ----------------------------------------------------------------
def test_evidence_sources_are_registered_with_their_licence():
    reg = load_registry()
    for s in ("europepmc", "clinicaltrials_gov", "openfda"):
        assert reg[s].allowed("commercial"), s
    assert not reg["litvar"].allowed("commercial") and reg["litvar"].allowed("research")


def test_eu_indications_are_read_from_the_ema_table(tmp_path):
    from fakes import medicine
    from varanno.evidence import ema
    rows = [medicine("EMEA/H/C/1", "osimertinib", "Tagrisso", "Tagrisso as monotherapy is indicated for:  the adjuvant treatment of adult patients with non-small cell lung cancer "
                     "(NSCLC) whose tumours have EGFR exon 19 deletions or exon 21 (L858R) substitution mutations (see section 5.1). the treatment of EGFR T790M mutation-positive NSCLC."),
            medicine("EMEA/H/C/2", "gefitinib", "Iressa", "Iressa is indicated for adults with non-small-cell lung cancer with activating mutations of epidermal-growth-factor-receptor tyrosine kinase."),
            medicine("EMEA/H/C/3", "gefitinib", "Gefitinib Generic", "Adults with non-small-cell lung cancer with activating mutations of EGFR-TK.", generic="Yes"),
            medicine("EMEA/H/C/4", "cemiplimab", "Libtayo", "First-line treatment of adult patients with non-small cell lung cancer expressing PD-L1, with no EGFR, ALK or ROS1 aberrations."),
            medicine("EMEA/H/C/5", "oldinib", "Oldin", "Lung cancer with EGFR L858R mutation.", status="Withdrawn"),
            medicine("EMEA/V/C/6", "dogdrug", "Dogdrug", "Dogs with EGFR L858R mutation.", category="Veterinary")]
    fx, web = fetcher([("medicines_json", 200, {"data": rows})], tmp_path)
    L858R = target("EGFR", aa_change="L858R", aliases={"EGFR": ["HER1"]})
    r = ema.for_variant(L858R, fx, "lung adenocarcinoma", known_therapies=["Osimertinib"])
    assert r["regulator"] == "EMA (European Union)" and len(web.calls) == 1 and "L858R" not in web.calls[0]      # the whole table is read; nothing about the variant is sent
    got = {i["drug"]: i for i in r["indications"]}
    assert list(got) == ["osimertinib", "gefitinib"]                                   # the exact variant first; withdrawn, veterinary and generic rows left out
    assert got["osimertinib"]["match"]["level"] == "variant" and "L858R" in got["osimertinib"]["match"]["sentence"] and got["osimertinib"]["names_tumour_type"]
    assert got["osimertinib"]["in_curated_evidence"] is True and got["gefitinib"]["in_curated_evidence"] is False
    assert got["gefitinib"]["brand"] == "Iressa" and got["gefitinib"]["match"]["level"] == "gene_mutation"      # gene spelled out in full is still recognised
    assert "epidermal-growth-factor-receptor tyrosine kinase" in got["gefitinib"]["match"]["sentence"]         # and quoted as published
    assert got["osimertinib"]["approval"]["first_approved"] == "2020-02-01" and got["osimertinib"]["link"].startswith("https://www.ema.europa.eu/")
    assert [i["drug"] for i in r["restrictions"]] == ["cemiplimab"]


def test_eu_watch_lists_new_authorisations_and_opinions_naming_a_gene(tmp_path):
    from fakes import medicine
    from varanno.evidence import ema
    rows = [medicine("EMEA/H/C/1", "newrafenib", "Newraf", "Melanoma with a BRAF V600 mutation.", authorised="15/11/2026"),
            medicine("EMEA/H/C/2", "dabrafenib", "Tafinlar", "Melanoma with a BRAF V600 mutation.", authorised="26/08/2013"),
            medicine("EMEA/H/C/3", "soonrafenib", "Soonraf", "Colorectal cancer with BRAF V600E mutation.", authorised="", status="Opinion", opinion="12/12/2026"),
            medicine("EMEA/H/C/4", "statin", "Chol", "Hypercholesterolaemia.", authorised="20/11/2026")]
    post = [{"category": "Human", "ema_product_number": "EMEA/H/C/2", "post_authorisation_opinion_status": "Positive", "post_authorisation_opinion_date": "10/12/2026",
             "medicine_url": "https://www.ema.europa.eu/en/medicines/human/variation/tafinlar"}]
    fx, _ = fetcher([("post_authorisation", 200, {"data": post}), ("medicines_json", 200, {"data": rows})], tmp_path)
    r = ema.watch("2026-10-01", "2026-12-31", {"BRAF": ["B-RAF"]}, fx, known={"BRAF": {"dabrafenib"}})
    assert r["searched"]["with_activity_in_period"] == 4
    assert [(e["date"], e["drug"], e["kind"].split(",")[0]) for e in r["events"]] == [
        ("2026-12-12", "soonrafenib", "positive opinion"), ("2026-12-10", "dabrafenib", "positive opinion on a change to the indication"),
        ("2026-11-15", "newrafenib", "new authorisation")]
    assert [e["biomarkers"][0]["new_to_knowledge_base"] for e in r["events"]] == [True, False, True]
    assert r["events"][1]["link"].endswith("/variation/tafinlar")


def test_papers_cited_by_curated_evidence_are_marked_and_added(tmp_path):
    hits = [paper(99100001, "BRAF V600E in melanoma", "Text."), paper(99100002, "Another BRAF V600E study", "Text.")]
    cited_only = [paper(99100009, "Dabrafenib in BRAF-mutant melanoma", "A randomised trial."), paper(99100010, "Old retracted work", "x", types=("Retracted Publication",))]
    fx, web = fetcher([(["europepmc", "EXT_ID:"], 200, {"hitCount": 2, "resultList": {"result": cited_only}}),
                       (["europepmc", "/search"], 200, {"hitCount": 2, "resultList": {"result": hits}})], tmp_path)
    rec = lambda n: {"record": f"EID{n}", "type": "PREDICTIVE", "significance": "SENSITIVITYRESPONSE", "disease": "Melanoma", "therapies": "Dabrafenib", "link": f"https://civicdb.org/evidence/{n}"}
    r = literature.search(V600E, fx, ["melanoma"], curated={"99100001": [rec(1)], "99100009": [rec(2), rec(3)], "99100010": [rec(4)], "99100099": [rec(5)]})
    got = {p["pmid"]: p for p in r["papers"]}
    assert got["99100001"]["curated"][0]["record"] == "EID1" and "curated" not in got["99100002"]      # found by the search: marked
    c = r["curated"]
    assert c["cited"] == 4 and c["found_by_search"] == 1
    assert [(p["pmid"], p["found_in"], [x["record"] for x in p["curated"]]) for p in c["papers"]] == [("99100009", "not in title or abstract", ["EID2", "EID3"])]
    assert sum("EXT_ID:99100009" in u for u in web.calls) == 1 and not any("EXT_ID:99100001" in u for u in web.calls)   # only the missing ones are looked up
    assert literature.search(V600E, fx, ["melanoma"])["curated"] is None
