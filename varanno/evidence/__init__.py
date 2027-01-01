"""Published evidence that changes between knowledge-base releases.

literature   papers naming a variant, from Europe PMC
trials       open trials for a gene, variant and tumour type, from ClinicalTrials.gov
approvals    FDA-labelled indications naming a biomarker, from openFDA

Three rules hold across the package:

1. Nothing is shown without its source. Every item carries the identifier of
   the record it came from (PMID, NCT number, label set id), a link, the exact
   request that found it and the time of the request.
2. The engine reports where text was found; it does not interpret it. A match
   says "this paper names the variant in its abstract" or "this trial's
   inclusion criteria name the gene", with the sentence quoted where the
   licence allows. Whether it applies to the patient is the reviewer's call.
3. Only the gene, the variant name and the tumour type leave the machine.
   No patient or sample identifier is ever part of a request.
"""
