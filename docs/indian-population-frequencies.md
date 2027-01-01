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

One thing could be done without anyone's permission, and it turned out to
be the larger part of the problem: the engine read only gnomAD's **exomes**.
Where the exome capture did not reach, a variant common in every population
looked absent, hence rare. gnomAD's own **genomes** (same public-domain
terms) show those variants, and include 2,419 South Asian genomes. They are
now read for coding sequence (`varanno ingest gnomad-joint`). See
"Measured" below: this alone removes about four in five of the common
Indian variants the engine could not call benign.

Two letters would change the rest:

1. **Department of Biotechnology (DBT), for GenomeIndia** (9,768 genomes, the
   best data there is). The terms ask for "explicit written permission from
   the relevant DBT authorities and data custodians".
2. **CSIR-IGIB, for IndiGenomes** (1,029 genomes). Its site invites an
   "Expression of Interest from Industry to license the knowledgebase of
   allele frequencies of genetic variants".

## Sources

| Source | People | What is published | Licence for sold reports | Reached | Decision |
|---|---|---|---|---|---|
| gnomAD v4.1, South Asian group | about 43,100 exomes and 2,419 genomes (86,258 and 4,838 alleles at well-covered sites), by gnomAD's own account largely Pakistani and British South Asian cohorts (not re-checked today) | per-group counts, frequencies, homozygotes | **Yes.** CC0: "available free of restrictions under the Creative Commons Zero Public Domain Dedication" (terms of use, copy in gnomAD's public repository) | yes | core: exomes already loaded, genomes added by this work |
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

- `varanno ingest gnomad-joint` (commercial core). Reads gnomAD v4.1's joint
  exome-and-genome files by position, for the coding exons of the gene
  models with 20 bases either side. Where one of the two data types failed
  gnomAD's filters, the counts of the other are used; where both failed,
  none. Its frequency joins the highest-population frequency that BA1 and
  PM2 use. About two to three hours for all chromosomes on four cores
  (estimated from the five loaded here); needs the optional package pysam.
- `varanno ingest genomeindia 9768GI_SummaryStats.tar.gz` (research only).
  The bundle is tagged `commercial_use: "no"`: `annotate --profile
  commercial` lists it under `sources_excluded_by_licence` and never joins
  it; `--profile research` adds the column `genomeindia_af`, which joins the
  same maximum for every patient (a variant common in India is not a cause
  of rare disease in anyone). The tumour side uses the same maximum to set
  aside inherited variants. Loaded: 129,938,889 variants, the project's own
  count.
- `--ancestry ind` (Indian). Commercial profile: gnomAD's South Asian group,
  exomes and genomes. Research profile: also GenomeIndia, whichever is
  higher. The report prints the GenomeIndia frequency on its own line.
- A site that gnomAD's exomes failed no longer silences the other sources:
  the exome number is ignored, and the genomes or GenomeIndia speak if they
  have the variant.
- gnomAD ingest keeps, per population, the number of alleles examined and of
  people carrying two copies (`gnomad_an_sas`, `gnomad_nhomalt_sas`), and
  reads gnomAD v4's own name for the highest filtering frequency (the old
  name left that column empty).
- Rules: `frequency.other_populations` in `varanno/germline/rules.yaml`
  (version 0.11-draft).

Limits of the GenomeIndia file: chromosomes 1 to 22 only (no X, Y or
mitochondrial); one pooled frequency for the whole country (the 83 groups
are not broken out, so a founder variant common in one community is
diluted); no allele counts. Its README says the 129.9 million variants are
those that passed the project's filters (call quality 30 or more, genotyped
in 98% or more of the samples, Hardy-Weinberg and allele-balance checks), so
a variant missing from the file may have been filtered out and is not
proven absent from India. Insertions and deletions are stored as written,
with shared bases trimmed.

## Measured, 1 January 2027

Three set-ups: gnomAD exomes only (the engine before this work); gnomAD
genomes added (the commercial profile now); GenomeIndia added as well (the
research profile). Five chromosomes were loaded in every source: 3, 17, 19,
21 and 22, which hold about a fifth of all coding sequence. Output files are
in `benchmarks/results/indian_*`.

**1. ClinVar hold-out: almost nothing moves, and nothing moves the wrong
way.** (`benchmarks/indian_frequencies.py`; 9,900 pathogenic, 31,270 benign
and 63,348 uncertain variants that ClinVar gained in 2026, one star or more.)

| | Exomes only | With genomes | With GenomeIndia too |
|---|---|---|---|
| Pathogenic called pathogenic | 6,878 | 6,877 | 6,877 |
| Pathogenic called benign | 17 | 17 | 17 |
| Benign called benign | 20,348 | 20,352 | 20,352 |
| Benign called pathogenic | 10 | 10 | 10 |

The genomes add four correct benign calls and move one pathogenic variant
(MYO15A c.4777G>A) from pathogenic to uncertain: its frequency goes from
0.0098% to 0.0101%, across the 0.01% rarity line. GenomeIndia changes no
class at all. It takes the rarity point away from 18 pathogenic, 396 benign
and 705 uncertain variants, which is one point and not enough to change a
class. The reason is the test, not the data: variants newly submitted to
ClinVar are mostly so rare that only 3,766 of the 41,170 resolved ones
appear in 9,768 Indian genomes at all.

**2. What an Indian patient carries: a large difference.**
(`benchmarks/indian_exome_burden.py`.) GenomeIndia's frequencies say how many
variants of a given kind an average Indian carries. On the five chromosomes
that is 4,540 coding variants. Of those:

| Per person, five chromosomes | Exomes only | With genomes | With GenomeIndia too |
|---|---|---|---|
| Common in India (5% or more), yet not called benign by frequency | 105 | 21 | 0 |
| No frequency evidence at all, because gnomAD failed the site | 100 | 17 | only where GenomeIndia lacks the variant too |
| Given the rarity point (PM2), yet above 0.01% in India | 26 | 20 | 0 |
| ... of those, 0.1% or more in India | 6.2 | 1.0 | 0 |

So the genomes, which cost nothing and need no permission, remove four in
five of the common Indian variants the engine could not dismiss. What only
Indian data fixes is the last two rows: about 20 variants per person (on a
fifth of the exome) that gnomAD calls rare and India does not, of which 3.9
change a protein in a gene with an established disease, the kind a reviewer
has to read. Examples, all missense, frequency in GenomeIndia against
gnomAD's South Asians (about 86,000 alleles examined in each case):
RNASEH2A p.Ser284Cys 0.16% against 0.007%; COL6A2 p.Leu87Met 0.14% against
0.001%; C3 p.Asp1416Asn 0.15% against 0.006%. gnomAD's South Asians do not stand for India.

**3. One real Indian genome.** HG03713, a Telugu man from the 1000 Genomes
30x set, chromosomes 19 and 22 (164,124 variants; `varanno run --ancestry
ind`). Of his 2,266 coding variants, 196 are left uncertain with exomes
only, 134 with genomes, 130 with GenomeIndia. Caveats: the public panel
leaves out variants seen only once in 1000 Genomes, so his rarest variants
are missing, and he is himself one of gnomAD's genomes. Outside coding
sequence the research profile calls a further 95,272 of his variants benign
by frequency, because GenomeIndia covers the whole genome and the loaded
gnomAD data only exons: for whole-genome patients, loading gnomAD's genomes
genome-wide is the commercially usable way to the same end.

**4. Safety of using Indian frequency as benign evidence.** On the five
chromosomes, 963 variants that ClinVar holds as pathogenic or likely
pathogenic (one star or more) are in GenomeIndia. None is at 1% or more; 14
are at 0.1% or more. The 5% stand-alone benign rule would touch none.

## Open points

- For the clinical geneticist: a variant seen twice among 9,768 people has a
  frequency of 0.0101%, just above the 0.01% rarity line, so two carriers in
  GenomeIndia take the rarity point away. With no allele counts in the file
  a confidence bound cannot be computed exactly. Raising the line for this
  source (for example to five carriers) is one line in the rules.
- 82 coding variants on the five chromosomes are 5% or more in India and
  under 5% or failed in gnomAD, genomes included. Many sit where gnomAD
  failed the site in both data types, which is where sequencing artefacts
  gather; GenomeIndia's number may be an artefact too. Calling them benign
  is the practical outcome either way, but they were not checked one by one.
- Only five chromosomes were loaded for the measurement. The bundles are
  rebuilt per machine; the full gnomad-joint load has not been run.
