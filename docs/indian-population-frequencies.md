# Population frequencies for Indian and South Asian patients

Surveyed 1 January 2027. The question: which population data beyond gnomAD
can be used for Indian patients in reports that are **sold**, and what does
each add. Licence wording below is quoted from the page named, read on that
date. "Reached" means the build environment could fetch the data itself.

## Verdict

**No India-specific frequency data set may go into a sold report today
without a letter or a licence from its owner.** The two that matter both say
so on their own pages. The commercial profile therefore stays on gnomAD
(public domain), and GenomeIndia is wired in as a research-only source so
that the day written permission arrives it is a one-word change
(`commercial_use: "yes"` in `varanno/sources.yaml`).

Two letters would change this:

1. **Department of Biotechnology (DBT), for GenomeIndia** (9,768 genomes, the
   best data there is). The terms ask for "explicit written permission from
   the relevant DBT authorities and data custodians".
2. **CSIR-IGIB, for IndiGenomes** (1,029 genomes). Its site invites an
   "Expression of Interest from Industry to license the knowledgebase of
   allele frequencies of genetic variants".

## Sources

| Source | People | What is published | Licence for sold reports | Reached | Decision |
|---|---|---|---|---|---|
| gnomAD v4.1, South Asian group | see "What gnomAD already holds" | per-group counts, frequencies, homozygotes | **Yes.** CC0: "available free of restrictions under the Creative Commons Zero Public Domain Dedication" (terms of use, copy in gnomAD's public repository) | yes | core, already loaded |
| GenomeIndia (DBT; data centre IBDC) | 9,768 genomes, 83 population groups | one pooled frequency per variant, about 130 million variants; archive `9768GI_SummaryStats.tar.gz`, no registration | **No, not without a letter.** GI-DB terms: must not "use the data for commercial exploitation (including product development or services) without explicit written permission from the relevant DBT authorities and data custodians"; also not "the sole basis for clinical decision-making" | yes | ingested, research profile only |
| IndiGenomes (CSIR-IGIB) | 1,029 genomes | frequencies, counts, homozygotes | **No, licence needed.** Site: for "purely research purposes"; commercial use "would require licensing". Industry page invites expressions of interest to license it | no (host refused by the environment's proxy; terms read through web search and the reachable IndiGen industry page) | not ingested |
| GenomeAsia 100K pilot | 1,739 genomes, 598 from India | per-population allele counts | **Unclear.** The 2019 paper says summary data has "no requirement for login or other form of restriction"; the browser now asks for a login and a Data Access Agreement, whose text could not be read | no (host refused) | not ingested; treat as no until the agreement is read |
| Regeneron Million Exome browser | 983,578 exomes, fine-scale ancestry incl. South Asian | frequencies by ancestry | **No.** Terms: "any use by commercial entities requires a license"; users confirm they are not employed by a company | site reachable, terms from search | not ingested |
| 1000 Genomes, 30x (NYGC) | 601 South Asian of 3,202: Gujarati, Telugu, Sri Lankan Tamil, Punjabi, Bengali | genotypes, so frequencies per group can be computed | Yes (released without embargo or restriction) | yes | not ingested: the same people are already inside gnomAD's genomes, and about 100 per group cannot show a variant rarer than 0.5% |
| NCBI ALFA, release 5 | South Asian group | counts per variant | Yes (NCBI) | yes | not ingested: at sequenced sites the South Asian group is 98 alleles (49 people); larger numbers exist only at array positions |
| dbSNP study frequencies | | | Yes (NCBI) | yes | nothing Indian among the studies it carries (checked on rs334) |
| GenomeIndia individual-level data | 9,768 genomes | genotypes | Managed access through IBDC under the Biotech-PRIDE guidelines | n/a | out of scope |
| Genes & Health (British Bangladeshi and Pakistani), Singapore SG10K Indians, UK Biobank and All of Us browsers | | | not verified today | | not ingested; UK Biobank's South Asians are already in gnomAD v4 |

Evidence pages: <https://ibdc.dbt.gov.in/gidb/terms.php>,
<https://ibdc.dbt.gov.in/genomeindia/>, <https://clingen.igib.res.in/indigen/>,
<https://indigen.igib.in/participate/industry>,
<https://github.com/broadinstitute/gnomad-browser/blob/main/browser/about/policies/terms.md>,
<https://browser.genomeasia100k.org/>, <https://rgc-research.regeneron.com/me/>,
<https://ftp.ncbi.nih.gov/snp/population_frequency/latest_release/>.

## What was built

- `varanno ingest genomeindia 9768GI_SummaryStats.tar.gz` reads the archive
  (or an extracted folder, or one chromosome file) into a bundle tagged
  `commercial_use: "no"`. `annotate --profile commercial` lists it under
  `sources_excluded_by_licence` and never joins it; `--profile research`
  adds the column `genomeindia_af`.
- Where that column is present, it joins the highest-population frequency
  that BA1 and PM2 use, for every patient (a variant common in India is not
  a cause of rare disease in anyone). Rules: `frequency.other_populations`
  in `varanno/germline/rules.yaml`. The tumour side uses the same maximum to
  set aside inherited variants.
- `--ancestry ind` (Indian). In the commercial profile it reads gnomAD's
  South Asian group; in the research profile also GenomeIndia, whichever is
  higher. The report prints the GenomeIndia frequency on its own line.
- gnomAD ingest now keeps, per population, the number of alleles examined
  and the number of people carrying two copies (`gnomad_an_sas`,
  `gnomad_nhomalt_sas`), and reads gnomAD v4's own name for the highest
  filtering frequency (the old name left that column empty).

Limits of the GenomeIndia file: chromosomes 1 to 22 only (no X, Y or
mitochondrial); one pooled frequency for the whole country (the 83 groups
are not broken out, so a founder variant common in one community is
diluted); no allele counts. Its README says the 129.9 million variants are
those that passed the project's filters (call quality 30 or more, genotyped
in 98% or more of the samples, Hardy-Weinberg and allele-balance checks), so
a variant missing from the file may have been filtered out and is not
proven absent from India. Insertions and deletions are stored as written,
with shared bases trimmed.
