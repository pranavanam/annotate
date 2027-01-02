# Open decisions checked against published guidance

2 January 2027. Germline rules 0.12-draft, somatic rules 0.6-draft.

The engine audit and the checks on public reference samples left 34 policy
decisions open, each with a draft default. This record goes through all of
them with one test: does published professional guidance settle the question
clearly? Where it does, the default now follows the guidance and the older
behaviour is a switch in the rules file. Where it does not, the default is
unchanged and the question stays with the clinical geneticist or molecular
pathologist.

Every quotation below was read in the source itself (full text on PubMed
Central, the publisher's page, ClinGen's PDF, or the project's own
documentation repository) on 1 January 2027. Two sources could only be read
through a page reader and not as raw text: Li 2017 and Walker 2023. Their
quotations should be checked by eye against the printed papers before they
are cited outside this project.

Everything is still a draft for research use. A default that follows a
guideline is not a validated laboratory procedure.

## What changed

| # | Decision | Guidance | New default | Switch back |
|---|---|---|---|---|
| 1 | Loss of function (PVS1) in genes without a ClinGen dosage verdict | Abou Tayoun 2018, Table 1 | The paper's own test of whether loss of function is a disease mechanism | `lof.mechanism: gencc_only` |
| 2 | What the stand-alone benign rule (BA1) is tested on | Ghosh 2018; ClinGen VCEP Review Committee, June 2025; gnomAD | gnomAD's filtering allele frequency | `frequency.benign_frequency: af` |
| 3 | Findings at sites the population data itself failed | ACMG sequencing standard (Rehder 2021); gnomAD | Listed in a separate "confirm by a second method first" section | `report.needs_confirmation: []` |
| 4 | CIViC case-study evidence and the AMP tier | Li 2017 (AMP/ASCO/CAP) | Tier II-D, not II-C | `tiers.same_tumour.C: "II-C"` |
| 5 | AlphaMissense thresholds "to be checked against the printed table" | Bergquist 2025, Table 1 | Checked, every number correct, no change | none needed |

### 1. Loss of function in genes without a ClinGen dosage verdict

The old default gave PVS1 at full strength to any gene whose link to a
disease GenCC rates Definitive or Strong. A strong gene-disease link does
not say that loss of function is how the disease arises. The alternative
on the table, lowering PVS1 one level for all such genes, cut the share of
new pathogenic variants called from 68% to 16%.

The guidance gives a third way, and it is explicit. Abou Tayoun et al. 2018
(Hum Mutat 39:1517, PMC6185798), Table 1, "Criteria for LoF disease
mechanism":

> Follow PVS1 Flowchart if: Clinical validity classification of gene is
> STRONG or DEFINITIVE AND 3 or more LOF variants are Pathogenic without
> PVS1 AND >10% of variants associated with the phenotype are LOF (must be
> across more than 1 exon)

> Decrease final strength by one level (i.e. VeryStrong to Strong) if:
> Clinical validity classification of gene is at least MODERATE AND 2 or
> more LOF variants have been previously associated with the phenotype (must
> be across more than 1 exon) AND Null mouse model recapitulates disease
> phenotype

Two levels lower when validity is at least Moderate and only one of the
last two holds, and: "If there is no evidence that LOF variants cause
disease, PVS1 should not be applied at any strength level."

What the engine does now, for a gene without ClinGen haploinsufficiency
score 3 (those are unchanged):

- Full strength: GenCC Definitive or Strong, and three or more
  loss-of-function variants classified Pathogenic in ClinVar, and they are
  more than 10% of the gene's pathogenic variants, and they lie in more than
  one exon (unless the whole coding sequence is one exon).
- Two levels lower: GenCC Moderate or better and two or more known
  disease-causing loss-of-function variants in more than one exon. The paper
  lowers by one level only with a null mouse model as well; no mouse data is
  loaded, so it is always two.
- Otherwise PVS1 is not applied.

`varanno build-knowledge` counts the variants per gene into a new derived
bundle, `lofcounts` (4,845 genes). The hold-out counts them from the older
ClinVar release only.

Two stand-ins, which are ours and not the paper's. "Pathogenic without
PVS1" cannot be read from ClinVar, which does not record the criteria a
submitter used; the engine counts variants classified Pathogenic (not only
Likely pathogenic) at one star or more, because loss of function with rarity
alone reaches only Likely pathogenic. And "associated with the phenotype"
is counted per gene, not per disease.

Examples from the rebuilt data: BRCA2, CFTR, PAH, TPP1 and SMPD1 pass at
full strength. MYH7 (10 pathogenic loss-of-function variants of 412
pathogenic, 2.4%) and RYR2 (none classified Pathogenic, 11 reported) get
PVS1 two levels lower, which no longer reaches likely pathogenic by itself.
KRT83, whose stop variant with 231 homozygotes in gnomAD was computed likely
pathogenic, gets no PVS1.

Measured effect: see "Measured" below.

### 2. The stand-alone benign rule reads the filtering allele frequency

The old rule compared the highest plain frequency in any group, founder
groups and the patient's own group included, with 5%, however few alleles
stood behind it.

- Ghosh et al. 2018 (Hum Mutat 39:1525, PMC6188666): "Allele frequency is
  >0.05 in any general continental population dataset of at least 2,000
  observed alleles and found in a gene without a gene- or variant-specific
  BA1 modification." And: "we have excluded Finnish European as a
  recommended population for allele frequency filtering given that it is a
  founder population".
- ClinGen Variant Curation Expert Panel Review Committee, communication
  v3.0 of 23 June 2025: "gnomAD v4 now contains an exome/genome combined
  filtering allele frequency (labeled Grpmax Filtering AF on the browser)
  which is the allele frequency VCEPs should use when applying BA1 and BS1
  for a given variant."
- gnomAD's help page on the filtering allele frequency: it "only includes
  non-bottlenecked genetic ancestry groups", leaving out Amish, Ashkenazi
  Jewish, Finnish and "Remaining Individuals".

BA1, and BS1 where a gene override sets one, now read gnomAD's filtering
allele frequency (the lower bound of the 95% confidence interval of the
highest continental group), from the exomes and from exomes and genomes
together when that bundle is loaded. A variant at 5% by the plain count but
not by this measure gets a line `BA1_not_reached` saying why, and no
evidence either way. PM2 (rarity) still reads the highest plain frequency
anywhere, the patient's own population included, which is the cautious side
for that criterion. The nine variants on ClinGen's BA1 exception list are
unaffected.

Where a frequency file carries no such estimate, the plain frequency of
gnomAD's highest continental group counts only if that group holds 2,000
alleles.

### 3. A section for findings whose call is in doubt

In the healthy reference exomes every checkable pathogenic or likely
pathogenic finding at a site that gnomAD marks as failing its quality
filters was false (25 of 25), and none of the 19 real ones sat at such a
site. The two options written up were to block a pathogenic class at such
sites at any frequency, or to move such findings to a section that asks for
confirmation.

The guidance supports the second and not the first. A variant's class is
about the variant; whether this sample really carries it is a separate
question, and 0.8% of ClinVar's pathogenic variants lie at such sites.

- ACMG technical standard for sequencing (Rehder et al. 2021, Genet Med
  23:1399): "In the absence of a validated approach, laboratories should
  continue orthogonal confirmation." On regions of high homology or low
  complexity: "Confirmation of variant calls using gene-specific ancillary
  technology may be necessary. Appropriate caveats specifically addressing
  potential false negative and false positive results should be reported."
- gnomAD (Gudmundsson et al. 2022, Hum Mutat 43:1012, PMC9160216), on
  variants that did not pass its quality control: "these variants should be
  interpreted with caution".

The report now lists a pathogenic or likely pathogenic variant at such a
site under "Pathogenic or likely pathogenic calls to confirm by a second
method before reporting", with the reason, and not among the findings. The
class is unchanged, and so is the existing rule that a failed-site call seen
in 5% or more of people gets no pathogenic class. The same routing is
available for segmental duplications (`segmental_duplication` in
`report.needs_confirmation`) but is not on by default: the guidance asks for
a strategy there, real findings in PMS2, SMN1 and CYP21A2 lie in such
regions, and the effect of moving them has not been measured.

### 4. Case reports are AMP level D

The tier table mapped CIViC evidence level C to AMP/ASCO/CAP Tier II-C. The
two scales use the letter for different things.

- CIViC documentation (griffithlab/civic-docs, `docs/model/evidence/level.rst`):
  level C is "Case study — Individual case reports from clinical journals."
- Li et al. 2017 (J Mol Diagn 19:4, PMC5707196): level C is evidence for
  therapies "approved by FDA or professional societies for a different
  tumor type", trial inclusion criteria, or "multiple small studies";
  level D is "based on small studies or multiple case reports with no
  consensus" and preclinical work.
- CIViC publishes no mapping from its evidence levels to AMP levels; its
  curators assign the AMP category on assertions, and those are used as
  given.

CIViC level C now gives Tier II-D in the same tumour type and in another
one. Levels A and B are unchanged.

### 5. AlphaMissense thresholds

Checked against Table 1 of Bergquist et al. 2025 (Genet Med 27:101402,
PMC12208618). All eight intervals in the rules file match the paper. The
paper labels -3 and +3 points as unnamed columns between Moderate and
Strong, and notes that strong benign was never reached. The warning in the
rules file is replaced by the date of the check.

## Tried, measured, and left as it was

**Evidence about "mutations of the gene" applied to a variant of uncertain
oncogenicity** (audit question 15; reference-sample row 3). The guidance
leans towards not applying it: Horak et al. 2022 (Genet Med 24:986,
PMC9081216) "endorse a stepwise, structured approach to classifying
variants, in which oncogenicity classification by this guideline precedes
assessment of clinical actionability", and OncoKB's curation procedure
(v6.6) says its gene-level biomarker "includes all OncoKB-defined oncogenic
and likely oncogenic variants". Neither the oncogenicity standard nor the
AMP/ASCO/CAP guideline says in so many words that a variant of uncertain
oncogenicity must be Tier III.

It was built and measured (`tiers.category_needs_oncogenic: true`). Against
ClinVar's somatic clinical impact records, which are mostly one
laboratory's:

| Gene-wide evidence applied to | ClinVar Tier I called Tier I | ClinVar Tier III called Tier I |
|---|---|---|
| any protein-changing variant (default, unchanged) | 464 of 753 | 32 of 95 |
| only variants computed oncogenic, or with a ClinVar germline pathogenic record at two stars | 231 of 753 | 9 of 95 |
| only variants computed oncogenic or likely oncogenic | 125 of 753 | 8 of 95 |

The strict reading removes three quarters of the over-calls and about the
same share of the correct calls, because the engine still leaves about half
of real drivers at uncertain oncogenicity. With no explicit rule and that
cost, the default is unchanged. What did change is the switch itself: a
variant held at Tier III now says which tier the held-back evidence would
give, and an existing expert classification of the variant (CIViC
assertion, ClinVar somatic record with stated criteria, ClinVar germline
record at two stars) lets the evidence apply. This becomes an easy decision
once oncogenicity calling improves; it is the strongest argument for
working on that next.

## Guidance confirms the current default

| Decision | What the guidance says | Default |
|---|---|---|
| PM2 strength (audit 4) | ClinGen SVI, PM2 recommendation v1.0 (2020): "decreasing the weight of criterion PM2 ... to a Supporting strength level", and "the combination of one Very Strong criterion and one Supporting criterion reach a classification of Likely pathogenic" | PM2 at supporting; PVS1 + PM2 gives likely pathogenic |
| No frequency evidence from a failed gnomAD site (audit 5) | gnomAD: "should be interpreted with caution" | Kept |
| Splice cut-offs and BP7 positions (audit 9) | Walker 2023 (Am J Hum Genet 110:1046): PP3 at 0.2 or more, BP4 at 0.1 or less, BP7 "only if BP4 is met", intronic "at or beyond positions +7/-21" | Match. Still open: they were calibrated for SpliceAI, not OpenSpliceAI |
| A likely pathogenic comparison variant for PS1 and PM5 | Walker 2023, for splicing PS1: "may be applied at moderate weight ... in the event that the comparison variant is classified as likely pathogenic" | One strength level less, as built |
| Hotspot thresholds (audit 13) | Horak 2022: 50 samples at the position and 10 with the same change | Match. The cohort is smaller than the one the thresholds were written for |
| Records the variant caller failed | No guideline recommends analysing calls that fail the caller's filters | Left out, counted, switch to include |
| Secondary findings: which variants | ACMG SF v3.3 (Lee 2025), Table 1: "All P and LP" for RYR2, APOB, PCSK9 and RET; "HFE p.C282Y homozygotes only"; "Only truncating variants in the Titin gene" | TTN and HFE rules already built. The RYR2 question resolves through decision 1: a RYR2 frameshift no longer computes likely pathogenic |

## No consensus: still open for the geneticist or pathologist

These keep their draft defaults. For each, what was looked for and not found.

**Germline**

- PVS1 alone reaching likely pathogenic. Eight points is likely pathogenic
  in the points system (Tavtigian 2020), and Abou Tayoun 2018 notes that "a
  very strong criterion alone generates a posterior probability of 0.975,
  which is likely pathogenic", while the 2015 combining rules do not allow
  it. No ClinGen document settles it. Decision 1 removes most cases that
  made this matter.
- Truncations that escape decay: critical regions are gene-specific
  (audit 2). No general list exists.
- A generic BS1 threshold (audit 3, reference row 9). ClinGen asks for
  disease-specific values; the June 2025 communication says only which
  frequency to use.
- PM2 threshold per gene and inheritance (audit 4).
- One benign prediction alone (audit 6). The points system would give
  likely benign at one point; the 2015 rules need two supporting items. The
  cautious default stays.
- PS1 and PM5 from one-star ClinVar records (audit 7). Richards 2015 asks
  for an "established pathogenic variant"; no ClinGen document names a
  review status.
- PM1 hotspot definition (audit 8). Gene-specific by nature.
- OpenSpliceAI calibration, and whether BP4 with BP7 should outweigh PM2
  (audit 9). By points the sum is likely benign; Walker 2023 does not
  address the combination.
- Reported class taken from ClinVar at two stars (audit 11), and an
  established ClinVar class at a site short reads call unreliably
  (reference row 2). Decision 3 now routes the second kind to the
  confirmation section when gnomAD failed the site.
- Read-support thresholds for weak calls, unfiltered caller output, two
  changes in one codon or two frameshifts with unknown phase, cut-offs for
  sex from the X chromosome, heterozygous calls on a male X (reference rows
  4, 6, 10 to 13). These are assay validation questions; the ACMG standard
  asks each laboratory to set and validate its own.

**Somatic**

- Gene-wide evidence and uncertain oncogenicity: see above.
- No tumour type given (audit 16), gene roles (audit 18), promoter variants
  (audit 19), ClinVar star level for the somatic reported class (audit 20),
  amplification threshold, copy number on X and Y, out-of-frame fusions,
  tumour burden at low purity.
- Tumour-only runs and likely germline variants (audit 17). Guidance
  exists and is not yet built: the ESMO Precision Medicine Working Group
  (Mandelker 2019, Ann Oncol 30:1221, PMC6683854) recommends that
  "germline-focussed tumour analysis can be restricted to variants of VAF
  >30% (SNVs) or >20% (small insertions/deletions)" in a list of 27 genes,
  some only for tumours of the associated type or under age 30. The gene
  table could not be read reliably from the text copy, so nothing was
  hard-coded from it. Worth building once the table is transcribed from the
  printed paper.

**For Pranav and counsel, unchanged**: whether trial and literature search
should send germline variant names outside; the OpenSpliceAI weights
licence; the HRD patent hold; permission letters for Indian frequency data.

## Measured

Data rebuilt on 1 and 2 January 2027: ClinVar of 28 December 2026 (4,627,834
variants) against the December 2025 release, gnomAD v4.1 exomes
(76,174,532 variants), AlphaMissense, Ensembl 116 gene models, ClinGen,
GenCC, OpenSpliceAI scores for the hold-out. Old and new settings were run
by the same code on the same data, so the differences are the rules alone.

### Inherited variants, temporal hold-out

Variants that ClinVar had not classified in December 2025 and has since
classified at one star or more: 208,329 (53,868 pathogenic or likely
pathogenic, 154,461 benign or likely benign).

| Settings | Pathogenic called pathogenic | Benign called pathogenic | Pathogenic called benign | Benign called benign | Pathogenic calls that are right |
|---|---|---|---|---|---|
| before (rules 0.11 settings) | 38,166 (70.9%) | 136 | 111 | 100,363 (65.0%) | 99.64% |
| PVS1 test only | 36,871 (68.4%) | 41 | 111 | 100,363 | 99.89% |
| frequency change only | 38,166 | 136 | 111 | 100,329 | 99.64% |
| now (rules 0.12) | 36,871 (68.4%) | 41 | 111 | 100,329 (65.0%) | 99.89% |

At two stars or more (9,986 variants: 3,412 pathogenic, 6,574 benign):
pathogenic called pathogenic 1,682 (49.3%) before and 1,655 (48.5%) now;
benign called pathogenic 7 before and 4 now; pathogenic called benign 14
both times; benign called benign 4,042 before and 4,034 now.

Over-calling, measured on 17,658 variants that laboratories newly submitted
as uncertain: 246 (1.39%) were called pathogenic or likely pathogenic
before, 123 (0.70%) now. Counting those as wrong calls, 89.7% of pathogenic
calls matched a laboratory before and 94.5% now. Benign over-calls are
unchanged at 150 (0.85%).

What it costs. The PVS1 test leaves 1,295 more true pathogenic variants at
uncertain (2.4 points of sensitivity at one star, 0.8 at two): truncating
variants in genes where loss of function is not yet a documented cause of
the disease by the paper's own test. In exchange it removes 95 of 136
benign variants wrongly called pathogenic and half of the over-calls on
uncertain variants. The frequency change leaves 34 more benign variants at
uncertain (8 at two stars) and changed no pathogenic call; it is adopted
because it is what the guidance says, not because it scores better here.

### Healthy reference exomes

Five Genome in a Bottle people, four callers each, 20 reports. Every listed
pathogenic or likely pathogenic variant was checked against the person's
benchmark: real (the person carries it), false (the benchmark says they do
not), or not judgeable. Each variant is counted once per person.

| | Real | False | Not judgeable | Listed per report |
|---|---|---|---|---|
| before: findings | 19 | 33 | 11 | 6.95 |
| now: findings | 14 | 5 | 4 | 3.25 |
| now: to confirm first | 0 | 16 | 2 | |

No variant the person really carries was moved to the confirm-first section;
all 16 judgeable ones there are false calls.

The PVS1 test removed 22 listed variants altogether: 12 false, 5 not
judgeable, and 5 that the person does carry. Those five are PKHD1L1
p.Gln2669Ter (HG001), KRT17 p.Lys262Ter (HG002 and HG004), MYH8 p.Arg1292Ter
(HG005) and RYR2 c.6493dup (HG005). None was reported from an expert
classification; each was "likely pathogenic" only by the engine's own
calculation, from PVS1 plus rarity, in a gene that does not pass the
paper's test for loss of function as a disease mechanism. They are now
variants of uncertain significance. "Real" here means the person carries
the variant, not that it causes disease. A geneticist should look at these
five, because this is exactly the judgement the change makes.

Five false calls remain among the findings: CEP164 c.347del and PPP1R13L
c.1297dup (two people each) and ZNF462 c.3292_3293insG. They are caller
errors at sites gnomAD does not flag.

### Tumour variants

Against ClinVar's somatic records (commercial profile): oncogenic called
oncogenic 915 of 1,773 (51.6%), uncertain called oncogenic 16 of 617, the
same as before this work. Tier agreement under the default is in the table
under "Tried, measured, and left as it was": 464 of 753 Tier I records
called Tier I.

Files: `benchmarks/results/germline_holdout_stars{1,2}_rules012*.txt`,
`giab_findings_{before,after}_2027-01-02.txt`, `somatic_commercial_rules06.txt`.

## How to repeat

```
varanno build-knowledge --version <date>         # also writes the lofcounts bundle
python benchmarks/germline_holdout.py BUNDLES OLD_CLINVAR.parquet 1 all RULES.yaml vus
python benchmarks/somatic_clinvar.py BUNDLES commercial
python benchmarks/giab_findings.py BUNDLES REF_DIR OUT_DIR
```

`RULES.yaml` is a copy of `varanno/germline/rules.yaml` with
`lof.mechanism: gencc_only` and `frequency.benign_frequency: af` for the
older behaviour.
