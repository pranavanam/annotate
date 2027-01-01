"""A stand-in for the network in the evidence tests: answers come from a list
of (text the URL must contain, status, body) rules, first match wins."""
from __future__ import annotations

import json
import urllib.parse

from varanno.evidence.fetch import Fetcher


class FakeWeb:
    def __init__(self, rules):
        self.rules = [(needles if isinstance(needles, (list, tuple)) else [needles], status, body) for needles, status, body in rules]
        self.calls: list[str] = []

    def __call__(self, url: str):
        plain = urllib.parse.unquote(url)
        self.calls.append(plain)
        for needles, status, body in self.rules:
            if all(n in plain for n in needles):
                if callable(body):
                    body = body(plain)
                return status, (body if isinstance(body, bytes) else json.dumps(body).encode() if not isinstance(body, str) else body.encode())
        return 404, b'{"error": "no rule for this URL"}'


def fetcher(rules, tmp_path=None, **kw) -> tuple[Fetcher, FakeWeb]:
    web = FakeWeb(rules)
    return Fetcher(tmp_path, transport=web, sleep=lambda s: None, **kw), web


def study(nct, title, criteria, conditions=("Melanoma",), phases=("PHASE2",), summary="", countries=(("India", "Tata Memorial Hospital", "Mumbai"),),
          updated="2026-11-01", interventions=(("DRUG", "Testinib"),)):
    return {"protocolSection": {
        "identificationModule": {"nctId": nct, "briefTitle": title},
        "statusModule": {"overallStatus": "RECRUITING", "statusVerifiedDate": "2026-11", "lastUpdatePostDateStruct": {"date": updated}},
        "sponsorCollaboratorsModule": {"leadSponsor": {"name": "Test Sponsor"}},
        "descriptionModule": {"briefSummary": summary},
        "conditionsModule": {"conditions": list(conditions)},
        "designModule": {"studyType": "INTERVENTIONAL", "phases": list(phases)},
        "armsInterventionsModule": {"interventions": [{"type": t, "name": n} for t, n in interventions]},
        "eligibilityModule": {"eligibilityCriteria": criteria},
        "contactsLocationsModule": {"locations": [{"country": c, "facility": f, "city": city} for c, f, city in countries]}}}


def label(set_id, generic, brand, app, text, effective="20260101", version="3"):
    return {"set_id": set_id, "id": set_id + "-v" + version, "version": version, "effective_time": effective,
            "indications_and_usage": [text],
            "openfda": {"generic_name": [generic], "brand_name": [brand], "application_number": [app], "substance_name": [generic],
                        "manufacturer_name": ["Test Pharma"]}}


def paper(pid, title, abstract, licence=None, types=("Journal Article",), year=2020, cited=10, pmcid=None, source="MED"):
    r = {"id": str(pid), "source": source, "pmid": str(pid) if source == "MED" else None, "title": title, "abstractText": abstract,
         "authorList": {"author": [{"fullName": "Author A"}, {"fullName": "Author B"}]},
         "journalInfo": {"journal": {"medlineAbbreviation": "Test J"}}, "pubYear": str(year), "pubTypeList": {"pubType": list(types)},
         "citedByCount": cited, "isOpenAccess": "Y" if licence else "N"}
    if licence:
        r["license"] = licence
    if pmcid:
        r["pmcid"] = pmcid
    return r


def medicine(number, inn, brand, indication, authorised="01/02/2020", status="Authorised", generic="No", opinion="", decision="", category="Human"):
    return {"category": category, "name_of_medicine": brand, "ema_product_number": number, "medicine_status": status, "opinion_status": "Positive" if opinion else "",
            "international_non_proprietary_name_common_name": inn, "therapeutic_indication": indication, "generic": generic, "biosimilar": "No",
            "conditional_approval": "No", "marketing_authorisation_developer_applicant_holder": "Test Pharma", "marketing_authorisation_date": authorised,
            "opinion_adopted_date": opinion, "european_commission_decision_date": decision, "last_updated_date": "10/09/2026", "first_published_date": "01/01/2020",
            "medicine_url": f"https://www.ema.europa.eu/en/medicines/human/EPAR/{brand.lower()}"}
