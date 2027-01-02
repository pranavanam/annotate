# varanno

Open variant annotation and classification for germline and somatic variants,
built only on sources a company may use in clinical reports. Paid sources are
kept behind a licence gate so they can be added as plug-ins.

Everything here is a **draft for research use. Nothing is clinically
validated.** Rules live in data files so a clinical geneticist can review and
change them without touching code.

## What it does

| Step | What you get | Where |
|---|---|---|
| Run | One command from a VCF to a classified table, for a germline sample or a tumour with matched normal, with the patient's ancestry. | `varanno/pipeline.py` |
| Report | Report draft as a printable page and as JSON: findings by section, evidence for each, read support, frequency in the patient's population, data versions and limits. Optional gene panel. | `varanno/report.py` |
| Sources | Every source carries its licence. The `commercial` profile uses only sources cleared for commercial use; `research` uses everything loaded. | `varanno/sources.yaml` |
| Bundles | Each source is ingested into a versioned Parquet bundle with a manifest (release, checksum, licence). Every run records the exact versions used. | `bundles/<source>/<version>/` |
| Consequences | Gene, consequence, protein change, exon, and for truncating variants whether decay (NMD) is predicted and how much protein is lost. MANE Select transcripts, own caller, no VEP needed. | `varanno/consequence.py` |
| Annotation | DuckDB join of a VCF against variant-level sources (ClinVar, gnomAD, AlphaMissense) and gene-level sources (ClinGen dosage, GenCC, gene roles). | `varanno/annotate.py` |
| Germline class | ACMG/AMP points (Tavtigian 2020): BA1 and BS1 (on gnomAD's filtering allele frequency; BS1 by gene override), PM2, PP3/BP4 (AlphaMissense at ClinGen-calibrated thresholds; splice predictor), BP7, PVS1 (Abou Tayoun 2018 decision tree and its test for loss of function as the mechanism), PS1, PM5, PM1 (hotspots counted from ClinVar), PP2 (gnomAD missense constraint with ClinVar counts), PM4 (length changes outside repeats). | `varanno/germline/` |
| Patient and family | From a case file (HPO terms, who is affected, relatives in the same VCF): de novo (PS2/PM6), in trans and in cis (PM3, BP2), co-segregation (PP1, BS4) and phenotype fit (PP4), after the three ClinGen recommendations. Gene-phenotype matching from HPO, Orphanet, GenCC and published cases; no OMIM in the commercial profile. | `varanno/case.py`, `varanno/phenotype.py`, `varanno/germline/patient.py` |
| Somatic class | Oncogenicity points (ClinGen/CGC/VICC, Horak 2022; hotspots from TCGA, functional evidence and assertions from CIViC) and AMP/ASCO/CAP tier from matched CIViC evidence, with the tumour type taken into account. | `varanno/somatic/` |
| Benchmarks | Hold-out test across two ClinVar releases; somatic test against ClinVar's somatic fields. | `benchmarks/` |

A ClinVar classification of the same variant is never used as evidence for
our computed class. `run` shows it as the reported class, with ours beside
it. One exception, which the somatic benchmark now switches off: a CIViC
oncogenic record of the same protein change counts as OS1, as the standard
allows, and CIViC records carry no coordinates, so that record can be the
variant's own.

## Use

```
make setup
make test          # tests run locally; there is deliberately no GitHub Actions workflow

V=.venv/bin/varanno
$V ingest clinvar     downloads/clinvar.vcf.gz
$V ingest genemodels  downloads/Homo_sapiens.GRCh38.116.chr.gff3.gz \
       --cds downloads/Homo_sapiens.GRCh38.cds.all.fa.gz \
       --genome downloads/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
$V ingest clingen     downloads/ClinGen_gene_curation_list_GRCh38.tsv
$V ingest gencc       downloads/gencc.tsv --version 2026-12-31
$V ingest alphamissense downloads/AlphaMissense_hg38.tsv.gz --licence-record zenodo
curl -s <gnomAD chrN sites VCF> | $V ingest gnomad - --version v4.1-exomes --part chrN   # one per chromosome
$V ingest gnomad-mito gnomad.genomes.v3.1.sites.chrM.vcf.bgz                              # mitochondrial frequencies
$V ingest gnomad-joint 'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/gnomad.joint.v4.1.sites.chr{chrom}.vcf.bgz' \
       --version v4.1-joint-coding --part chrN   # gnomAD exomes and genomes together, coding exons, one call per chromosome; needs pysam
$V ingest genomeindia 9768GI_SummaryStats.tar.gz    # Indian frequencies; research profile only (licence), see docs/indian-population-frequencies.md
$V ingest mitotip mitotip_scores.txt --version 2027-01-01                                # transfer RNA scores, mitomap.org/downloads
.venv-splice/bin/python tools/splice_openspliceai.py --variants variants.parquet --models models/ --flank 400 \
       --genome GRCh38.fa --genemodels bundles/genemodels/ensembl-116/data.parquet --out splice_scores.parquet
$V ingest splice      splice_scores.parquet --version openspliceai-mane-400nt   # scorer runs in its own environment, see the file header
$V ingest civic       downloads/civic_evidence.jsonl,downloads/civic_assertions.jsonl --version 2026-12-31
python -c "from varanno.ingest import recurrence as r; r.from_occurrences('tcga_calls.tsv', GENEMODELS, 'tcga_counts.jsonl'); \
  r.ingest('tcga_counts.jsonl', 'bundles', 'tcga', 'gdc-46', 10190); r.derive_roles('tcga_counts.jsonl', 'bundles', 'gdc-46', source='tcga_roles')"
$V build-knowledge --version 2026-12-31      # gene roles, known oncogenic and pathogenic protein changes, known loss-of-function variants per gene (for PVS1)
$V ingest constraint  downloads/gnomad.v4.1.constraint_metrics.tsv --version v4.1          # gene constraint, for PP2
$V ingest phenotype   downloads/phenotype.hpoa --hpo-obo downloads/hp.obo --gencc downloads/gencc.tsv \
       --mondo downloads/mondo.obo                                                 # HPO terms and disease profiles
$V ingest phenotype-cases downloads/all_phenopackets.zip                           # gene profiles from published cases

# one step, from a VCF with genotypes to a classified table
$V run patient.vcf --out patient.parquet --ancestry sas                       # germline sample
$V run pair.vcf --out pair.parquet --tumour T1 --normal N1 --ancestry sas \
       --tumour-type "lung adenocarcinoma"                                       # tumour with matched normal

# germline with what is known about the patient and family (relatives are samples in the same VCF)
$V run trio.vcf --out patient.parquet --case case.yaml --ancestry sas
$V run patient.vcf --out patient.parquet --hpo HP:0001250,HP:0001263            # phenotype only
$V run trio.vcf --out patient.parquet --ped family.ped --hpo HP:0001250         # pedigree file plus phenotype

# report draft (HTML page plus the same content as JSON), optionally limited to a panel's genes
$V report pair.parquet --out pair_report.html --patient-id P-0001 --panel panel_genes.txt --panel-name "Solid tumour panel"

# or step by step
$V annotate sample.vcf --out annotated.parquet --profile commercial
$V classify annotated.parquet --out germline.parquet
$V somatic  annotated.parquet --out somatic.parquet --tumour-type "lung adenocarcinoma"
```

Where the files come from: ClinVar VCF and monthly XML releases from
`ftp.ncbi.nlm.nih.gov/pub/clinvar/`; gene models, CDS and genome from
`ftp.ensembl.org/pub/current_*`; ClinGen dosage from `ftp.clinicalgenome.org`;
GenCC from `thegencc.org/download`; gnomAD and AlphaMissense from their Google
buckets; CIViC accepted evidence and assertions exported from its API as JSON
lines. An older ClinVar release for the hold-out is loaded with
`$V ingest clinvar-xml ClinVarVCVRelease_2025-12.xml.gz --bundles bundles_old`.

Docker: `docker build -t varanno . && docker run --rm -v $PWD:/work -w /work varanno sources`

**Patient-aware runs.** `run` reads each sample's genotype, depth and allele
fraction (GT, AD, DP, AF as GATK, DeepVariant and Mutect2 write them) and
drops variants the named samples do not carry. Also read: Strelka's and
SomaticSniper's own somatic read counts, VarScan's RD, AD and FREQ (its AD
is one number, the variant reads), and RO and AO from FreeBayes and Ion
Torrent's caller. A file with no sample columns still runs; the report then
says zygosity and read support are unknown. A file on which the caller
wrote no filter verdicts at all (raw Mutect2 or GATK output) is analysed as
given and the report says the filtering step may not have been run.

**Genes with a near-identical copy.** In a segmental duplication, reads
from the other copy are placed on the gene and their differences come out as
variants the person does not have: a healthy Genome in a Bottle exome shows
up to four "pathogenic" PRSS1 variants, none of them in its benchmark.
`varanno ingest segdups GRCh38_segdups.bed.gz --version v3.6` loads the
Genome in a Bottle list of these regions (NIST, free to reuse); every
variant gets `in_segmental_duplication`, and the report asks for
confirmation by a method that tells the copies apart. Nothing is removed or
reclassified: real disease variants lie there too (PMS2, CYP21A2, SMN1).

**Calls the population data does not trust.** A site that gnomAD marks as
failing its quality filters gives no frequency evidence either way. Two
things follow from the Genome in a Bottle exomes, where 29 of 29 listed
pathogenic or likely pathogenic calls at such sites were absent from the
person's benchmark and none of the 19 real ones sat at one: the report puts
a caution on every listed call at a failed site, and a call seen in 5% or
more of any gnomAD group at a failed site (KMT2C c.2447dup sits at 50% with
no homozygote) gets no pathogenic class from the engine, because it is
either common or a recurrent artefact
(`frequency.failed_site_common_blocks_pathogenic`). Since 2 January 2027 a
pathogenic or likely pathogenic call at a failed site at any frequency is
listed in a section of its own, "to confirm by a second method before
reporting", and not among the findings; its class is not changed
(`report.needs_confirmation` in `germline/rules.yaml`; see "Consensus
defaults" below).

**Two frameshifts side by side.** A one-base and a two-base deletion a
few bases apart are, on the same copy, one in-frame change, yet each alone
reads as a frameshift with an early stop (seen in the Genome in a Bottle
exomes: CIROP c.17del with c.14_15del is p.Leu5_Leu6delinsPro). When two
frameshifts within 30 bases together keep the reading frame, they are read
as one change if certainly on the same copy; if the caller gave no phase,
both keep their names but loss of function is no longer assumed for either,
and the note says why. Phased onto opposite copies they stay as they are.

**Sex from the X chromosome.** Every run works out the sample's sex from
its own calls (share of heterozygous single-base variants on the X outside
the regions shared with the Y; cut-offs in `germline/rules.yaml`
`sex_check`, measured on the Genome in a Bottle exomes: men 0.08 to 0.18,
women 0.44 to 0.64). The report shows it, says so in capitals when the
request form states the other sex (a swapped sample looks like this), writes
a man's X variants as hemizygous and flags heterozygous calls there as
likely artefacts. Small panels with under 100 X variants give no verdict.

**Several variants in one codon.** Callers write neighbouring single-base
changes as separate records; read one at a time, neither gets the amino acid
change the patient has. When two are certainly on the same copy they are read
together and both records take the joint consequence and name: in a germline
sample when the other variant is homozygous or the caller phased them
together (PS with a phased GT, or PGT and PID); in a tumour only on the
caller's phasing. Phased apart or not phased, they are left as they are with
a note that gives the joint reading. A joined record keeps its own position,
frequency and database records, and its prediction score is not used. A
Genome in a Bottle exome holds about 190 such codons; the best known is
FCGR2A c.187C>T with c.188A>G, a stop codon when read alone and p.Gln63Trp
in fact. Not handled: a single-base change beside an insertion or deletion
in the same codon, and joint readings across a splice site.

**What is refused or left out before annotation.** A record the variant
caller marked as failing its own filters (FILTER other than PASS or `.`) is
left out and counted by filter value in the run record; `--include-filtered`
keeps it, with the caller's value in `input_filter`. A VCF that is not on
GRCh38 is refused: the header's contig lengths are compared with GRCh38, and
single-base reference alleles with the genome file (or, without one, with the
reference kept around exons). `--no-build-check` turns that off.

- gnomAD's genomes are read beside its exomes for coding sequence
  (`ingest gnomad-joint`): where the exome capture did not reach, a common
  variant otherwise looks absent and therefore rare.
- Indian patients (`--ancestry ind`): read as gnomAD's South Asian group.
  No India-specific data set may be used in sold reports without its
  owner's written permission (GenomeIndia: the Department of Biotechnology;
  IndiGenomes: a licence from CSIR-IGIB), so the commercial profile uses
  gnomAD alone. GenomeIndia's frequencies from 9,768 Indian genomes are
  loaded as a research-only source: `--profile research` adds them to the
  highest-population frequency for every patient and to the Indian
  patient's own. Survey, licence wording and what each source adds:
  [docs/indian-population-frequencies.md](docs/indian-population-frequencies.md).
- Ancestry (`--ancestry`, one of afr amr asj eas fin mid nfe sas ind, from the
  request form): the frequency in the patient's population is reported beside
  the class. For the class itself the highest frequency in any population is
  still what counts, because a variant common anywhere is not a cause of rare
  disease; the patient's population is added to that maximum (gnomAD's own
  group maximum leaves out Ashkenazi, Finnish and Middle Eastern), so ancestry
  can make a call more cautious and never less.
- Tumour with matched normal: a variant at 25% or more of the normal's reads
  is germline and is reported with its germline class; at most one read and
  2% in the normal is somatic and gets oncogenicity and tier; anything between
  (mosaic, clonal haematopoiesis, tumour cells in the normal) or a normal
  below 10 reads is left undetermined and said so. Tumour-only runs conclude
  nothing about origin. These numbers are in `somatic/rules.yaml` for review.

## Literature, trials and new approvals

`varanno evidence` looks up, for each reportable variant of a `run` table,
what has been published, which open trials ask for it and which US drug labels
and EU authorised indications name it. `varanno report` then shows the result
under each variant in four labelled sections, with a list of every source, request and retrieval time at
the end of the report.

    varanno evidence sample.parquet --country India   # writes sample.parquet.evidence.json
    varanno report sample.parquet --out report.html   # picks the evidence file up
    varanno approvals --since 2026-09-01              # FDA and EMA approvals and new indications naming a gene

Three rules hold throughout (`varanno/evidence/`):

- Nothing is shown without its source: every paper, trial and label row carries
  its identifier and link, and the sentence that matched is quoted beside it.
- The engine reports where a name was found, it does not interpret. A trial is
  listed as asking for the alteration only when its own text names the variant,
  its residue, its exon class or a mutation of the gene in the inclusion
  criteria; records that ask for the absence of the alteration ("wild-type",
  "no known EGFR mutation") are counted separately and never listed as matches.
- Only gene names, variant names and the tumour type leave the machine. No
  patient identifier is sent. A search that fails is reported as not searched,
  never as "nothing found".

Sources (licences recorded in `varanno/sources.yaml`):

| Source | Used for | Terms |
| --- | --- | --- |
| Europe PMC | papers naming the variant; full text only of open-access articles; quotes only from CC BY and CC0 articles | metadata freely reusable, text under each article's licence |
| ClinicalTrials.gov API v2 | open interventional trials by gene, variant and tumour type, with sites in the chosen country | free to use with credit and the retrieval date |
| openFDA drug labels and Drugs@FDA | indications and restrictions naming the biomarker; first approval and latest indication change | CC0 |
| EMA medicines tables | EU authorised indications and restrictions naming the biomarker; new authorisations and opinions | reuse allowed, commercial included, with EMA named as the source |
| CDSCO (India) | not used | site not reachable from the build environment; PDF lists without a stated reuse licence, marked `confirm` |
| LitVar / PubTator | not used | no explicit licence statement found, marked `confirm` |

`varanno approvals` reads every application with an approval or efficacy
supplement in the period, opens the current label and lists those whose
indication names a cancer gene, marking drugs the curated therapy evidence does
not yet hold. That is how a new approval reaches the report before the curated
knowledge base catches up. An `OPENFDA_API_KEY` in the environment lifts the
public rate limit (without it a four-month window takes a few minutes). For
the European Union the same command reads the EMA tables: new authorisations,
positive opinions on new medicines and positive opinions on changes to an
indication (`--regulator fda,ema`).

Measured against curation (`benchmarks/literature_recall.py`, 1 January 2027):
of 208 papers that CIViC curators cite for ten well-known variants, the
title-and-abstract search reaches 121 (58.2%), 146 (70.2%) with open full text
and 151 (72.6%) with papers that name only the residue ("KRAS codon 12"), which
are listed apart. Of the 102 cited papers whose full text Europe PMC holds, 98
are found. The rest name the variant only in a table, a figure or full text that
is not open access, which no openly licensed search can read. Those papers still
reach the report through the curated evidence rows, so the two lists complement
each other; the literature section is not a complete bibliography. With the
bundles folder given, `varanno evidence` joins the two: a searched paper that
the curated evidence cites is marked with its record, and cited papers the
search did not reach are listed below with the record and what it is cited for.

Limits: approvals cover the United States and centrally authorised EU
medicines; Indian (CDSCO) approvals are not covered yet. Matching
is by text, which is why the matched sentence is always shown and eligibility
must be confirmed in the trial record. Germline-only runs get literature only.

Copy number changes and fusions listed by a tumour run are searched too. The
reader says how exactly a record names the finding: the fusion itself
("EML4-ALK"), a fusion or rearrangement of the gene with no partner named
("ALK-positive", "ALK rearrangement"), amplification or deletion of the gene,
positive status or overexpression (a different test, said so), or alterations
of the gene in general. A record that asks only for a point mutation or an exon
change of the same gene is not listed as a match for a fusion or amplification.

Tumour-wide biomarkers are searched as well: a high mutation burden found by
the run, and microsatellite instability when the laboratory states it
(`varanno evidence sample.parquet --biomarker msi-high`; the pipeline does not
call MSI itself). A record that asks for the opposite state ("MSS", "pMMR",
"low TMB") is counted as excluding the biomarker.

## Measured on 31 December 2026

All numbers are from real data on one 4-core machine. 153 tests pass.

**Data loaded**

- ClinVar 2026-12-28: 4,627,834 variants. ClinVar December 2025 (XML): 3,884,538.
- gnomAD v4.1 exomes, all chromosomes: 76,174,532 variants, 185 GB streamed
  into 2.0 GB in about 2 hours.
- AlphaMissense: 71 million variants. Gene models: 19,229 MANE Select
  transcripts (Ensembl 116), none dropped. ClinGen dosage: 1,555 genes.
  GenCC: 6,138 genes. CIViC: 5,307 accepted records, 2,742 matchable to small
  variants.

**Consequences.** On a 10% sample of ClinVar (459,997 variants) our consequence
agrees with ClinVar's own for 99.1%. Most of the rest are genes without a MANE
Select transcript, and indels at exon edges that can be written two ways.

**Germline hold-out.** Truth is every variant that ClinVar classifies
pathogenic or benign in December 2026 and that was uncertain, conflicting or
absent in December 2025. The engine sees no ClinVar classification of the
variant, and PS1/PM5 only see the December 2025 release. Re-measured on
1 January 2027 after the audit fixes, on freshly rebuilt bundles, under rules
0.6 and again under 0.10 with identical results (output in
`benchmarks/results/germline_holdout_stars*_rules010_audit.txt`; before the
audit: `*_splice.txt`). PP2 needs gene constraint data that was not loaded in
this run; with it the pathogenic row is 70.9% and 49.4% (see "Patient
phenotype and family evidence" below).

| | One star or more | Two stars or more |
|---|---|---|
| Variants scored | 208,329 | 9,986 |
| Pathogenic variants called pathogenic or likely pathogenic | 70.4% (37,914 of 53,868) | 48.2% (1,645 of 3,412) |
| Of our pathogenic calls, share that ClinVar agrees with (resolved variants only) | 99.65% | 99.58% |
| Benign variants called benign or likely benign | 65.1% (100,532 of 154,461) | 61.9% (4,069 of 6,574) |
| Of our benign calls, share that ClinVar agrees with (resolved variants only) | 99.89% | 99.63% |
| Pathogenic called benign | 112 | 15 |
| Benign called pathogenic | 135 | 7 |

**How to read the hold-out numbers (audit, 1 January 2027).** Four things make
these figures look better than a laboratory should expect in use:

- The share of our calls "that ClinVar agrees with" is counted only among
  variants that ClinVar resolved to pathogenic or benign during the year. A
  confident call on a variant that laboratories still hold uncertain is not
  counted at all. `benchmarks/germline_holdout.py ... vus` now scores those
  variants too; the result is in the paragraph below.
- The rule settings (the PM1 window, the splice cut-offs, the PVS1 default)
  were chosen while looking at this same hold-out. There is no untouched test
  set, so expect somewhat lower figures on new data.
- ClinVar's classes come from laboratories applying the same guideline to
  much the same public data. High agreement shows that the engine applies the
  rulebook as they do; it is not agreement with an independent clinical truth.
  At one star a few large submitters dominate.
- ClinVar is frozen at December 2025 for the engine, but ClinGen, GenCC,
  gnomAD and the predictors are the current copies.
| Opposite calls, share of all | 0.12% | 0.22% |

**Calls on variants that laboratories hold uncertain (new measure).** ClinVar
gained 303,661 variants during the year that were first submitted as
uncertain (one star or more). A random 17,658 of them were scored, splice
scores included. The engine called 212 (1.2%) pathogenic or likely pathogenic
and 151 (0.9%) benign or likely benign. Scaled to all 303,661 and put beside
the table above, 90.9% of the engine's pathogenic calls and 97.4% of its
benign calls on hold-out variants are ones a laboratory made too. These, not
the 99.65% and 99.89% above, are the figures to quote for how often a
reviewer will agree with a call. Of the 212, 166 are loss-of-function variants
called on PVS1 with PM2, which is the open question of PVS1 strength in genes
without a ClinGen dosage verdict; the rest are missense variants at residues
with another pathogenic change (PM5 with PP3).

One fix came after this run: PP3 or BP4 from the two predictors is now counted
once for a variant that is not missense on MANE Select (one such variant in the
17,658 sampled).

What the audit changed in the rules (germline rules 0.6), all on the cautious
side, which is why fewer variants are called than before:

- The nine variants on ClinGen's BA1 exception list (Ghosh 2018; HFE
  p.Cys282Tyr, GJB2 p.Val37Ile, BTD p.Asp444His and six more) are no longer
  called benign on frequency.
- A benign prediction (BP4) alone no longer gives likely benign when the
  variant is also rare.
- PP3 and PM1 together count for at most 4 points (Pejaver 2022).
- No frequency evidence from a site gnomAD itself failed, none on a
  chromosome whose frequency data is not loaded (including the mitochondrion),
  and "absent from population data" counts only in coding sequence and at
  splice sites while the frequency data is exome-only.

Before the splice predictor the benign row was 4.8% and 4.9%, with 76 and 12
pathogenic variants called benign (`benchmarks/results/holdout_1star.txt`).

**Splice predictor.** OpenSpliceAI (GPL-3.0, retrained on MANE; five-model
ensemble with 400 bases of context) scored 162,025 hold-out variants in 47
minutes on 4 CPU cores. The rules follow the ClinGen splicing recommendations
(Walker 2023): a change of 0.1 or less gives BP4, plus BP7 for synonymous
variants and intronic ones at +7/-21 or deeper; 0.2 or more gives PP3.

- New benign variants now called: synonymous 75,936 of 79,320, intronic
  21,725 of 42,347. Most of the rest are intronic within 20 bases of an
  acceptor, where the guideline allows BP4 but not BP7.
- Known splice-site variants: 95% of 408 canonical ones score 0.2 or more, and
  87% of 526 pathogenic splice-region variants do.
- The cost: 90 of 342 pathogenic intronic and 18 of 37 pathogenic synonymous
  variants are called likely benign, nearly all as BP4 + BP7 against PM2.
  These are deep intronic and silent disease variants the predictor does not
  see. A guard already removes the largest avoidable group: a variant that is
  intronic on MANE Select but inside the coding sequence of another transcript
  gets no benign splice evidence (wrong benign calls 238 to 162).
- The 10,000-base model, run on a sample of 2,108, behaves almost the same
  (correlation 0.91; benign scored low 97% against 94%; it misses the same
  half of pathogenic deep intronic variants) and is about 100 times slower on
  CPU. The short model is the default; the long one needs a GPU to be practical.
- Open points for the geneticist: the 0.1 and 0.2 cut-offs were calibrated for
  SpliceAI, not OpenSpliceAI; and whether BP4 + BP7 should outweigh PM2 for a
  variant absent from gnomAD in a gene with known deep intronic disease variants.

What is still left uncertain:

- Missense: 5,749 of 8,126 pathogenic missense variants stay uncertain.
  PM1 (hotspot) is counted from the older ClinVar release: residues within 8
  either side carrying a pathogenic missense change, none carrying a benign
  one. It lifted pathogenic missense calls from 1,239 to 2,335 and wrong ones
  from 1 to 6. The numbers (window 8, four residues for moderate, two for
  supporting) were the first ones tried; 40 settings were then compared on the
  hold-out and the first was kept, as more aggressive ones bought little.
  Functional data and case-level evidence are not built.
- Loss of function: 36,162 of 43,785 are called. The rest are mostly in genes
  with no ClinGen or GenCC support for loss of function as the mechanism.

A rule decision the numbers inform: in genes that have a definitive or strong
GenCC disease link but no ClinGen dosage verdict, the draft applies PVS1 at
full strength. Lowering it one level instead (measured before the splice and
hotspot rules were added) cuts pathogenic sensitivity from
69.4% to 21.1% and wrong pathogenic calls from 132 to 6 (precision 99.65% to
99.95%). This is `lof.presumed_strength_drop` in `germline/rules.yaml` and is
for the clinical geneticist to decide.

Since 2 January 2027 (rules 0.12) neither of those two is the default: the
engine applies the test the ClinGen recommendation itself gives for whether
loss of function is a disease mechanism of the gene. See "Consensus
defaults" below for the rule and what it measured.

**Somatic, against ClinVar's somatic fields.** Oncogenicity is leave-one-out
for ClinVar records. Tiers come from CIViC and compare the best tier in any
tumour type.

Re-measured on 1 January 2027 with somatic rules 0.4, and with CIViC oncogenic
records of the same protein change left out so a variant cannot vouch for
itself (that exclusion moved the figures by a handful of variants). Read the
table with two cautions:

- The truth is mostly two laboratories: one submitted 2,218 of ClinVar's 2,457
  oncogenicity records and one paediatric laboratory 1,497 of its 1,752
  clinical impact records (ClinVar submission summary, December 2026). CIViC
  submitted 10 of the 1,752, so tiers are close to independent of our source.
- Rules tightened in the audit: a stop-loss counts (OM2) only in a tumour
  suppressor; a silent variant is benign evidence (SBP2) only with a splice
  prediction of no effect; frequency evidence is withheld where the
  frequency data does not look or failed its own filters.

| | Commercial profile (with AlphaMissense since 1 January 2027) | Research profile (adds MSK-MET counts) |
|---|---|---|
| ClinVar oncogenic or likely, called oncogenic or likely by us | 51.6% (915 of 1,773); 49.0% (869) without AlphaMissense | 60.5% (1,072 of 1,773) |
| ClinVar uncertain, called oncogenic by us | 2.6% (16 of 617) | 3.2% (20 of 617) |
| ClinVar Tier I, Tier I by us | 61.6% (464 of 753) | same |
| ClinVar Tier I or II, Tier I or II by us | 63.1% (743 of 1,177) | same |

Hotspot evidence and gene roles (20/20 rule) in the commercial profile come
from TCGA: 205,322 open-access mutation calls in 740 cancer genes across
10,190 tumours, fetched from the NCI Genomic Data Commons (release 46) and
put through varanno's own consequence step, so protein numbering is MANE
Select. GDC open-access data carries no use restriction beyond citation and
no re-identification; only counts are stored. Before TCGA was added the
commercial profile called 35.4% (627 of 1,773).

The research profile adds recurrence counts from the MSK-MET cohort (25,775
tumours, through cBioPortal) to the TCGA counts. Its licence is ODbL with
study terms still to be read, so it is marked `confirm` and the commercial
profile leaves it out automatically. AlphaMissense joined the commercial profile on 1 January 2027, on Pranav's
decision to rely on the Zenodo record's CC BY 4.0 licence (see Known limits;
output in `benchmarks/results/somatic_commercial_rules04_alphamissense.txt`). The hotspot thresholds of the standard were written for
about 24,000 tumours; TCGA alone is 10,190, so some true hotspots fall short.

### Mitochondrial variants, 1 January 2027

Variants on chrM are read with the mitochondrial genetic code and named the
mitochondrial way. Before this they came out as "intergenic" with no gene.
`varanno ingest genemodels` now also writes the 37 mitochondrial genes
(13 protein, 22 transfer RNA, 2 ribosomal RNA, from Ensembl 116), and
`varanno ingest gnomad-mito FILE` loads gnomAD's mitochondrial frequencies
(v3.1, 56,434 genomes, file `gnomad.genomes.v3.1.sites.chrM.vcf.bgz`). Both
sources are tagged usable commercially in `sources.yaml`, with the same
open point as the rest of gnomAD (its terms page still has to be read).

What a mitochondrial variant gets:

- Gene and effect with the mitochondrial code (TGA is tryptophan, AGA and AGG
  stop, ATA is methionine), alternative start codons, stop codons finished by
  the poly-A tail, and the one gene on the other strand. Checked by hand on
  well-known disease variants: m.8993T>G is MT-ATP6 p.Leu156Arg, m.11778G>A
  MT-ND4 p.Arg340His, m.3460G>A MT-ND1 p.Ala52Thr, m.14484T>C MT-ND6
  p.Met64Val, m.14459G>A MT-ND6 p.Ala72Val, m.13513G>A MT-ND5 p.Asp393Asn,
  m.10191T>C MT-ND3 p.Ser45Pro, m.3243A>G in the transfer RNA gene MT-TL1.
- Frequency evidence with the thresholds ClinGen set for mitochondrial DNA
  (McCormick et al. 2020, PubMed 32906214,
  [doi:10.1002/humu.24107](https://doi.org/10.1002/humu.24107)): carried in
  all copies by more than 1% of people is benign by itself, 0.5% to 1% is
  strong benign evidence, under 1 in 50,000 is supporting pathogenic evidence.
- Stop and frameshift changes scored by the share of protein lost (no
  transcript decay and no splicing in mitochondria), protein length changes,
  and silent changes. Settings are in `germline/rules.yaml`, `mitochondrial`.
- The existing ClinVar class (two stars or more, which includes ClinGen's
  mitochondrial expert panel) as the reported class, as for any variant.
- In the report, heteroplasmy (the share of mitochondrial copies carrying the
  variant, from the read counts) instead of heterozygous or homozygous, and
  the share of people carrying it in all copies and in some copies.

- MitoTIP scores for single-base changes in the transfer RNA genes
  (`varanno ingest mitotip mitotip_scores.txt --version DATE`, from
  mitomap.org/downloads): supporting pathogenic evidence in the top quarter,
  supporting benign in the bottom quarter. A computer prediction never
  decides a class by itself, so this shows in the evidence and tips a call
  only together with other evidence.
- Optional, off by default: maternal lineage (haplogroup) frequency. A
  variant that is rare overall but carried by at least 1% of one lineage in
  gnomAD (its cautious lower estimate) gets strong benign evidence. Switch
  on with `lineage_min_af` in `germline/rules.yaml`.

Measured on the 2,989 mitochondrial variants in ClinVar (28 December 2026)
with one review star or more (`benchmarks/mito_vs_clinvar.py`, result in
`benchmarks/results/mito_vs_clinvar_2026-12.json`). The computed class does
not read ClinVar:

| ClinVar says | computed benign or likely benign | computed uncertain | computed pathogenic |
|---|---|---|---|
| Benign or likely benign (1,613) | 429 (26.6%) | 1,184 | 0 |
| Pathogenic or likely pathogenic (137) | 0 | 137 | 0 |
| Uncertain (1,239) | 14 | 1,225 | 0 |

No call is opposite to ClinVar. With the lineage rule switched on, the first
row becomes 706 (43.8%), still with no opposite call and no pathogenic
variant touched (none even at a 0.2% threshold). It is off by default
because it goes beyond the published specification, and because it moves six
variants that ClinGen's expert panel keeps as uncertain to likely benign
(m.4295A>G, m.5558A>G, m.9478T>C, m.9804G>A, m.10931T>C, m.15848A>G): a
decision for the clinical geneticist. gnomAD's own "lineage-defining" flag is
never used: it is set on the disease variant m.11778G>A. One expert-panel
uncertain variant, m.3394T>C, is called likely benign by the published
frequency rule itself (0.9% of people).

The rules alone never reach a pathogenic call: for mitochondrial DNA that
class rests on evidence from patients (heteroplasmy across tissues and
maternal relatives, enzyme tests, cybrid studies), which a variant file does
not hold. The 106 pathogenic variants curated by ClinGen's expert panel are
reported through the ClinVar class. One pathogenic variant, m.7445A>G, was
first called likely benign as a silent change in the stop codon of MT-CO1;
silent-change credit is now withheld at start and stop codons and where two
genes share a base.

Terms of the mitochondrial sources, read on 1 January 2027 and recorded in
`sources.yaml`:

| Source | Terms | Commercial profile |
|---|---|---|
| gnomAD mitochondrial frequencies | open, same as gnomAD | loaded |
| MitoTIP (MITOMAP) | CC BY 3.0; MITOMAP states its data is free for clinical labs and commercial services, credit required | loaded |
| MITOMAP frequencies and disease lists | same CC BY 3.0 | allowed, not loaded: the bulk tables sit behind a browser check the build machine cannot pass |
| APOGEE 1 and 2 (MitImpact) | CC BY-NC 4.0; fee-based clinical use needs a licence from the authors | not allowed |
| HelixMTdb | no licence stated, only a citation request | to confirm with Helix, not loaded |
| HmtVar | no data terms found, service listed as inactive | to confirm, not loaded |

So missense changes in the 13 protein genes still have no predictor in the
commercial profile; an APOGEE licence from its authors would fill that. One
place departs from the paper by default: MitoTIP counts without HmtVar's
agreement, only in its outer quarters (a switch in `rules.yaml`). The loss-of-function strengths are our
reading of the paper's prose, since its decision-tree figure was not readable
as text. Also not done: large deletions (not callable from a small-variant
file), MitoTIP for single-base deletions, and 3' shifting of indel names.

### Inherited copy number variants, 1 January 2027

`varanno cnv FILE --bundles B` classifies a patient's deletions and
duplications, and `varanno run ... --germline-cnv FILE` adds them to a run and
to the report. Input is a structural variant VCF (`<DEL>`, `<DUP>`, or `<CNV>`
with a copy number) or a table of chrom, start, end, DEL or DUP, on GRCh38.

The class follows the ACMG/ClinGen technical standard (Riggs et al. 2020,
doi:10.1038/s41436-019-0686-8; points in `varanno/germline/cnv_rules.yaml`).
The part of the standard that follows from position is scored: genomic
content, overlap with ClinGen's established haploinsufficient and
triplosensitive genes and regions (whole, 5' end, 3' end, or inside the gene,
with the reading frame), ClinGen's regions where dosage sensitivity is
unlikely, and the number of genes. ClinGen's region list is a new source
(`varanno ingest clingen-regions`, CC0, 508 regions). Published cases,
population frequency and inheritance (sections 4 and 5) are not scored, and
every result says so.

Against ClinVar (December 2025 release): 7,236 deletions and duplications of
1,000 bases or more with a GRCh38 position and one review star or more
(`benchmarks/cnv_vs_clinvar.py`).

| | Deletions | Duplications |
|---|---|---|
| ClinVar pathogenic or likely pathogenic | 3,922 | 905 |
| of these called pathogenic or likely | 1,628 (41.5%) | 349 (38.6%) |
| of these called benign | 0 | 0 |
| ClinVar benign or likely benign | 168 | 107 |
| of these called pathogenic or likely | 5 | 0 |
| of these called benign or likely | 11 | 13 |

So a pathogenic call is right 1,977 times in 1,982 against ClinVar, and no
pathogenic variant is called benign, but six in ten pathogenic variants stay
uncertain. Most of those (1,943 of 2,850) touch a single gene that ClinGen
has not curated for dosage, where the standard needs the published cases of
section 4. The five wrong calls are two gene-rich but harmless stretches
(olfactory receptor and defensin clusters, called on gene number), two
deletions at the 5' end of KANSL1 in the 17q21.31 polymorphism, and one
whole-gene deletion ClinVar lists as likely benign. Few benign variants are
called benign because no population frequency source for copy number is
loaded yet (gnomAD structural variants is the candidate).

Known limits: genes are the MANE Select protein-coding set, so non-coding
elements are not seen; sex is not used on X and Y; a duplication is presumed
to lie in tandem; the strength settings for deletions inside a gene are a
draft for the geneticist.

### Built-in gene lists of widely sold tumour and inherited cancer tests, 1 January 2027

`varanno panels` lists them; `varanno report RESULT --panel f1cdx` restricts
a report to one (a file of gene symbols still works). Every list was read
from the maker's own FDA document on accessdata.fda.gov, and the number of
genes matches the number the document states. Older gene symbols in the
documents were moved to current ones (41 renames, kept in the data file).

| Id | Test | Genes | FDA document |
|---|---|---|---|
| `f1cdx` | FoundationOne CDx | 324 | P170019/S048 technical information, Tables 2 and 3 |
| `f1liquidcdx` | FoundationOne Liquid CDx | 311 | P190032 summary, Table 2 |
| `msk_impact_468` | MSK-IMPACT, 468 gene version | 467 | DEN170058 decision summary, Appendix 1b |
| `guardant360cdx` | Guardant360 CDx | 55 | P200010 summary, Table 2 |
| `tso_comprehensive` | TruSight Oncology Comprehensive | 517 | P230011 package insert, Table 2 |
| `tempus_xt_cdx` | Tempus xT CDx | 648 | P210011 technical information, Table 1 |
| `mi_cancer_seek` | MI Cancer Seek | 228 | P240010 summary, Table 2 |
| `oncomine_dx_target` | Oncomine Dx Target Test | 24 | P160045 summary and labelling |
| `invitae_common_hereditary_cancers` | Invitae Common Hereditary Cancers Panel (inherited) | 47 | DEN210011 decision summary, Table 1 |

These are gene lists only. They say which genes a test covers, not how it
captures, calls or reports them, and a report restricted to one is this
pipeline's analysis of those genes, not the maker's test; the report says so.
The test names are trade marks of their makers. "Widely sold" here means
FDA approved or authorised tests with a public gene list: no sales figures
were used. Not included, because no public regulatory gene list was found:
the 505 gene MSK-IMPACT, the research-use TruSight Oncology 500, and the
inherited cancer panels of other commercial laboratories (ACMG secondary
findings v3.3 is built in separately). Six genes across the lists are not in the MANE
gene models (TERC, H19, RYBP, STK19 and two HLA pseudogenes), so variants in
them are not annotated; each list names its own under `not_in_gene_models`.

### Speed and memory on exome and genome sized files, 1 January 2027

Measured on 4 cores with every source loaded (full gnomAD v4.1 exomes,
ClinVar, AlphaMissense, splice scores), germline run with ancestry, single
sample. The files are real ClinVar and gnomAD positions; the 4.9 million file
repeats them at shifted positions to reach the size of a whole genome.

| Variants | Before | Now | Peak memory before | Peak memory now |
|---|---|---|---|---|
| 100,000 (an exome is 30,000 to 100,000) | 46 s | 19 s | 0.9 GB | 0.9 GB |
| 1,000,000 | 114 s | 56 s | 4.9 GB | 3.4 GB |
| 4,900,000 (a whole genome) | not measured | 3 min 35 s | not measured | 7.8 GB |

The results of the 100,000 and 1,000,000 variant runs are the same rows
before and after, and one process and four give the same file. What changed:
the protein is no longer re-translated from its start for every variant;
consequences and the germline classification for inputs of 200,000 variants
or more are shared between processor cores (`VARANNO_WORKERS` sets how many,
each worker loads its own gene models and rules); rows are read a batch at a
time instead of all at once; the source join runs once instead of twice.
`VARANNO_MEMORY` (for example `4GB`) caps the join's memory; 1GB was too
little for 1,000,000 variants and 2GB worked, and 5GB was too little for the
genome-sized file. Without the setting a run caps itself at half of the memory
free when it starts (at least 2 GB) and falls back to the engine's own limit
only if that proves too little: left alone, one exome against the full
frequency data took 11.7 GB of a 15 GB machine and a second run started
beside it was killed.

The work also showed that the order of the output rows was not fixed: the
join could return them in the order of the frequency source. The output is
now always in the order of the input file.

Not yet done: memory still grows with the number of variants, so a genome
needs a machine with about 8 GB free; the somatic steps still run on one
core. A script that calls `varanno.pipeline.run` on a large file must sit
under `if __name__ == "__main__":`, as the worker processes import it.

### Tumour purity, re-analysis and the service, 1 January 2027

**Purity.** `varanno run ... --cnv FILE --purity 0.3 [--ploidy 2]` works out
the tumour's own copies from the measured log2 ratio where the caller gave
none. Seven copies in a 30% pure sample measure as log2 0.81 and were missed
by the plain threshold; with the purity given they are called.

**Re-analysis.** Sources move, so a sample should be run again when they do.
`varanno diff old.parquet new.parquet` lists every result that changed between
two runs of the same sample, ranked by what it does to a report (newly
reportable, no longer reportable, details changed), with the source versions
that differ. On the demo sample, December 2025 against December 2026 ClinVar
moved 8 of 61 results, 3 of them among the reported findings.

`varanno reanalyse old.parquet --vcf sample.vcf --out new.parquet` reruns a
sample with the settings recorded beside the old result, against the sources
as they are now, and writes the changes. For a service, `varanno reanalyse
RUNS_FOLDER --all` (or `POST /reanalyse`) goes through every stored run, reruns
only those whose sources have moved, keeps the earlier result as
`result.<n>.parquet`, appends each comparison to the run's `changes.json` and
returns the runs that need a reviewer. `--check-only` lists the runs that are
behind without rerunning them. A nightly job is then three steps: ingest the
new ClinVar and CIViC releases, `varanno build-knowledge`, and the sweep.

**Service.** `varanno/api.py` serves the same steps over HTTP (FastAPI):
`POST /runs` with the VCF as the body, then `/runs/{id}`, `/runs/{id}/report`,
`/runs/{id}/report.json`, `/runs/{id}/result`. Every route but `/health`
needs the `X-API-Key` header, and the service refuses to start without
`VARANNO_API_KEY`, since what it stores is patient data. Put TLS in front.

```
docker build -t varanno .
docker run -p 8000:8000 -e VARANNO_API_KEY=<secret> -v /path/to/bundles:/bundles:ro -v /path/to/runs:/data varanno
```

The image holds code only (574 MB, runs as an unprivileged user); source
bundles are mounted. Built and exercised locally with the tumour demo; not
deployed anywhere. Copy number and fusion files are not yet accepted over the
API.

### Copy number changes and gene fusions, 1 January 2027

A tumour run takes the callers' own files:

```
varanno run tumour.vcf --tumour T --normal N --tumour-type "lung adenocarcinoma" \
    --cnv sample.call.cns --fusions fusions.tsv --out result.parquet
```

Copy number is read from CNVkit (`.cns`, `.call.cns`) or GATK ModelSegments
(`.called.seg`, `.modelFinal.seg`); fusions from Arriba (`fusions.tsv`) or
STAR-Fusion. Each reader turns its file into the same plain events, so another
caller is one more small reader (`varanno/somatic/structural.py`). Segments
become gene-level amplifications and deep deletions by the settings in
`somatic/rules.yaml` (`copy_number`, `fusions`); events are matched to CIViC
(1,120 usable records: 844 fusion, 182 amplification, 94 deletion, including
partner-agnostic profiles such as `v::ALK Fusion`) and tiered with the tumour
type like small variants. The report lists every fusion that passes the
support settings, and copy number changes of genes with curated evidence or a
matching cancer role.

Limits: the readers follow the callers' documented formats and have not yet
been run on real output from a production pipeline; tumour purity and ploidy
are not modelled (see the purity option below); structural-variant VCFs are
read since the section below; profiles that combine a fusion with a point mutation (`BCR::ABL1 Fusion AND
ABL1 T315I`) are not matched; CIViC's "loss" can mean lost expression, and the
basis says so when such a record sets the tier.

#### Readers checked on the callers' own example files, 1 January 2027

The copy number and fusion readers were run on files the callers publish in
their own repositories (copies with their licences in `tests/data/public/`):
CNVkit `tr95t.cns` (124 segments) and `cl_seq.cns`, a GATK copy ratio segment
file, and Arriba's `test/fusions.tsv`. All were read without an adapter. The
Arriba BCR::ABL1 fusion came out Tier I-A for chronic myeloid leukaemia. No
public STAR-Fusion example was found, so that reader is still checked only
against the documented columns.

The CNVkit and Arriba examples are on GRCh37, and running them showed a real
hazard: copy number is read by position, so a GRCh37 file silently gave a
CDK4 amplification where the caller's own gene column says DDIT3. Two checks
were added. A copy number file that names genes is compared with where
GRCh38 puts the genes at the edges of each segment, and refused below 97%
agreement (`copy_number.build_check` in the somatic rules; the two GRCh37
files score 89% and 86%; the 97% cut-off is not yet confirmed on a real
GRCh38 file). Fusions are matched by gene name, so they are not refused, but
the run notes how many breakpoints lie outside their gene on GRCh38.

### Structural variants from DNA (Manta, GRIDSS, Delly, Lumpy, SvABA), 1 January 2027

```
varanno run tumour.vcf --tumour T --normal N --tumour-type "glioblastoma" \
    --sv somaticSV.vcf.gz --out result.parquet
```

`--sv` takes the structural variant VCF of a DNA caller. One reader
(`varanno/somatic/sv_vcf.py`) covers the callers that follow the VCF breakend
notation: Manta, GRIDSS (and GRIPSS/PURPLE output), Delly, Lumpy/Smoove and
SvABA, with each caller's own read-count fields. A junction is two
breakpoints, each with the side of the chromosome that stays attached. From
that and the strands of the genes at the two ends:

- **Gene fusion**: the 5' gene keeps its start and the 3' gene its end. It is
  tiered from CIViC exactly like a fusion from RNA. The reading frame is
  predicted from the coding bases either side of the junction and shown as a
  prediction ("EML4 exon 13 joined to ALK exon 20, predicted in frame, confirm
  by RNA"). A predicted out-of-frame fusion keeps its evidence, with a warning
  in capitals, because only RNA shows what is really made and missing a real
  ALK fusion is the worse error. A fusion the RNA caller also reports is
  listed once, with the DNA breakpoints beside it.
- **Rearrangement inside one gene**: the exons deleted, duplicated or
  inverted are named on the MANE Select transcript. Two have names and curated
  evidence and are tiered: EGFR vIII (deletion of exons 2 to 7) and MET exon
  14 skipping (`structural_variants.named` in `somatic/rules.yaml`).
- **Breakpoint in a gene with no fusion**: listed as a rearrangement of that
  gene, Tier III, and evidence for fusions of the gene is deliberately not
  applied.

Single-gene rearrangements are listed only for genes with curated fusion
evidence or a cancer role. Left out, and counted in the run summary: junctions
the caller itself filtered, junctions with under 3 supporting reads in the
tumour, junctions with more than 1 read in the matched normal, junctions
between genes, and rearrangements inside one intron.

The genome build is read from the chromosome lengths in the VCF header. A
GRCh37 file is refused, since junctions are placed on genes by position. A
header with no lengths is read and the report says the build could not be
checked.

Measured (`benchmarks/sv_public_files.py`, result in
`benchmarks/results/sv_public_files_2027-01-01.json`): the reader was run on
example files of Manta 0.29.6, GRIDSS and Delly 0.6.8 from the
StructuralVariantAnnotation package, on the COLO829 somatic truth set
(Valle-Inclan 2022, 68 events) and on a GRIDSS/PURPLE call set of the same
tumour. Every record was read or counted under a stated reason (insertions
and single breakends are not read). All four files that state chromosome
lengths are GRCh37 and were refused, as intended. For the measurement only,
genes were placed with Ensembl's GRCh37 gene set: in 57 of the 68 truth
events the genes found are the ones the truth file names; in the other 11 the
reader names a gene the truth file does not (or spells differently, NHSL1),
and the only truth gene not found is a pseudogene. Both COLO829 files give
the same three gene fusions (RARB::BICC1 predicted in frame) and the
deletion of PTEN exon 6. The frame prediction gives "in frame" for the
well-known junctions tried on GRCh38 gene models: EML4 exon 13, 6 and 20 to
ALK exon 20, BCR exon 13, 14 and 1 to ABL1 exon 2, KIF5B exon 15 to RET exon
12.

Limits, plainly: no public GRCh38 caller file with a known driver fusion was
found, so the whole path has been run only on GRCh37 files with substitute
gene models and on constructed records. Lumpy and SvABA records are checked
against the documented format only. Rearrangements that move a gene next to
another gene's promoter or enhancer without breaking either gene (IGH::MYC
and similar) are not interpreted. Insertions and single breakends are not
read. The example files are GPL-3 or carry no licence and are downloaded by
the benchmark, not copied into the repository.

### Microsatellite instability and homologous recombination deficiency, 1 January 2027

```
varanno run tumour.vcf --tumour T --normal N --genome GRCh38.fa \
    --msi-result sample.msisensor --hrd-segments sample.ascat.segments.txt --out result.parquet
```

Neither can be measured from an annotated VCF alone, so the run takes what a
laboratory realistically has and says in the report which route was used.

**Microsatellite instability** (`varanno/somatic/msi.py`, settings under `msi`).

1. *An MSI caller's result, read in* (`--msi-result`): the summary file of
   MSIsensor (tumour with normal), MSIsensor2 or MSIsensor-pro (tumour only),
   or the `.status` file of MANTIS. The cut-offs are the ones each tool
   publishes (3.5%, 20%, 0.4) and are settings. Licences read on 1 January
   2027: MSIsensor permissive (MIT-style), MSIsensor2 and MANTIS GPL-3,
   MSIsensor-pro free for non-commercial use only, so a laboratory selling
   reports needs the authors' permission for that one. Reading a result file
   carries no licence duty for varanno either way.
2. *An estimate from the run's own variants*, always made in a tumour run when
   reference bases are at hand (`--genome`, or gene models built with a
   genome): somatic insertions and deletions that sit in coding
   microsatellites (runs of one base of 5 or more, units of 2 to 5 bases
   repeated 3 or more times), per megabase of coding sequence. Unstable at 0.6
   or more, stable below 0.3, no call between. A tumour with thousands of
   substitutions and few indels (under 1% of coding mutations) gets no call
   and a note that this is the polymerase proofreading (POLE) pattern. Below
   20 Mb of coding territory no estimate is made: on a panel, use a caller.

When both are present the caller's result leads, and the report flags a
disagreement in capitals.

Measured (`benchmarks/msi_tcga.py`, `benchmarks/results/msi_tcga_2027-01-01.json`
and a per-tumour table beside it): 1,516 TCGA exomes (GDC open-access somatic
mutation files, GRCh38) against TCGA's own laboratory result, a PCR marker
panel (MSI-H counted as unstable; MSI-L and MSS as stable). The cut-offs were
chosen on colon and rectum only and then frozen.

| | tumours | unstable called unstable | unstable called stable | stable called stable | stable called unstable | no call |
|---|---|---|---|---|---|---|
| Colon and rectum (cut-offs chosen here) | 580 | 74 of 77 | 2 | 496 of 503 | 1 | 7 |
| Stomach (not seen when choosing) | 434 | 84 of 85 | 1 | 345 of 349 | 0 | 4 |
| Endometrium (not seen when choosing) | 502 | 149 of 160 | 2 | 318 of 342 | 2 | 31 |

So on the 936 tumours the choice never saw: 95.1% of unstable tumours are
called unstable, 95.9% of stable ones stable, 5 opposite calls (0.5%), 35 no
call. Endometrium is the hard case: 25 of its 31 no-calls are
ultramutated tumours (over 3,000 coding substitutions, the POLE type), of
which PCR calls 5 MSI-H, 12 MSI-L and 8 MSS. The missed unstable tumours have few mutations called
at all (low tumour content). Limits: this is an estimate from variant calls
and depends on the caller finding indels in repeats; it was measured on
exomes with matched normals from one consortium's pipeline, not on a
laboratory's own data, not on tumour-only runs and not on panels; it is not a
replacement for a dedicated MSI caller, PCR or immunohistochemistry.

**Homologous recombination deficiency** (`varanno/somatic/hrd.py`, settings
under `hrd`).

- *Repair gene findings*: every tumour run lists its pathogenic or oncogenic
  variants in 14 homologous recombination repair genes (BRCA1, BRCA2, ATM,
  BARD1, BRIP1, CDK12, CHEK1, CHEK2, FANCL, PALB2, RAD51B, RAD51C, RAD51D,
  RAD54L), with germline or somatic origin. Whether both copies are lost is
  not worked out.
- *Genomic scar scores* (`--hrd-segments`): LOH (Abkevich 2012), TAI (Birkbak
  2012), LST (Popova 2012), their sum, and the percentage of the genome under
  LOH, from allele-specific copy number segments of ASCAT, PURPLE, Sequenza,
  FACETS, CNVkit (with `cn1`, `cn2`) or a plain table. Total copy number alone
  (CNVkit `.cns` without alleles, GATK `.seg`) cannot show LOH and is refused
  with that explanation. Under 2,000 Mb or 20 autosomes of coverage, no call.

Measured: the arithmetic follows scarHRD (MIT licence) and reproduces the
result of its published example exactly (LOH 25, TAI 35, LST 33, sum 93). On
1,103 TCGA ovarian and breast tumours (`benchmarks/hrd_tcga.py`, GDC ASCAT3
segments on GRCh38) the sum was compared with the scores TCGA's DNA damage
repair study published from another copy number method on GRCh37 (Knijnenburg
2018): rank correlation 0.97 (LOH 0.95, TAI 0.96, LST 0.95), median
difference 2 points, and the same side of 42 in 95.6% of tumours (250 high in
both, 804 in neither, 34 high only here, 15 high only there).

What is not sound to claim, plainly:

- **Patents.** Counting LOH, TAI and LST regions and summing them is claimed
  in granted US patents (for example US 10,400,287 and US 12,221,656, Myriad
  Genetics). The papers and scarHRD's code being open does not make the method
  free to sell. So the scar scores are **computed in the research profile
  only**; in the commercial profile the report says they were withheld, until
  counsel clears them and `hrd.scores_in_commercial_profile` is set to true.
- **Cut-offs.** 42 was set for Myriad's assay (Telli 2016) and 16% genomic LOH
  for the FoundationFocus CDx BRCA LOH test in ovarian cancer. They are shown
  as settings, not as validated thresholds, and no treatment statement is
  attached to them.
- **Not built, and why.** Mutational-signature classifiers: CHORD (needs a
  whole genome with structural variants; MIT/GPL-3, could be read in later),
  HRDetect (licence to be read, needs a whole genome), SigMA (academic and
  non-commercial licence only, so not usable). Biallelic status of the repair
  genes. Purity and ploidy fitting: the scores take the copy number caller's
  segments as given and are only as good as that fit. Panels without a SNP
  backbone cannot give these scores at all.

### ACMG secondary findings, 1 January 2027

`varanno report ... --secondary-findings` adds a section for the ACMG SF v3.3
list (84 genes; Lee et al., Genet Med 2025, doi:10.1016/j.gim.2025.101454).
The list and its per-gene rules are data in `varanno/germline/acmg_sf.yaml`:
any pathogenic or likely pathogenic variant in the dominant genes; two
variants or a homozygote in the recessive genes; only truncating variants in
TTN; only p.Cys282Tyr homozygotes in HFE; heterozygotes included for GLA and
OTC but not for ABCD1. LMNA and RYR1 findings carry the note the list attaches
to them, for the reviewer. Uncertain variants are never secondary findings.
The section is off by default because returning these findings needs the
patient's agreement; in a tumour run it reads the matched normal.

### Left-alignment of insertions and deletions, 1 January 2027

The sources store an insertion or deletion in a repeat at its left-most
position. A caller or a hand-made file may write it elsewhere, and the look-up
then finds nothing, silently. Every run now moves indels to the left-most
position first: everywhere when `--genome GRCh38.fa` (indexed) is given, and
otherwise wherever the gene models hold the reference (exons and 60 bases
either side), with no extra file. The run record says which was used and how
many indels moved.

Measured on ClinVar insertions and deletions rewritten at their right-most
position (`benchmarks/leftalign_rescue.py`): of 1,017, none can be found as
written; 935 (91.9%) are found again with the gene models alone and 1,016
(99.9%) with the genome file.

### Tumour type and mutation burden, 1 January 2027

`varanno ingest doid doid.obo` loads the Disease Ontology (CC0), the hierarchy
CIViC names its diseases by. `--tumour-type` accepts a name, a common short
form (NSCLC, AML, CRC, GIST, HCC) or a DOID. Evidence counts as the patient's
tumour type when its disease is the reported type or a broader class of it:
evidence in lung non-small cell carcinoma covers lung adenocarcinoma, and no
longer matches on a shared word alone. When the reported type is the broader
one, `tiers.broader_tumour_type_counts` decides (default yes, and the basis
asks for the subtype to be confirmed). A type the hierarchy cannot place is
matched by words as before, and the run record says how the type was read.
4,931 of 5,307 CIViC records carry an id found in the hierarchy.

A tumour run also gives mutation burden: somatic protein-changing mutations
per megabase of coding sequence. For a panel pass the assay's target regions
(`varanno run ... --regions panel.bed`); without them the territory is all
MANE Select coding sequence (33.4 megabases), right only for an exome or
genome. Settings are in `somatic/rules.yaml` under `tmb`. The number is not
calibrated against a reference assay: the cut-off of 10 is a setting, and the
run never calls a territory under 0.8 megabases high.

### Variant names (HGVS), 1 January 2027

Every variant gets a coding name and, where it applies, a protein name on the
MANE Select transcript (`csq_hgvs_c`, `csq_hgvs_p`), for example
`c.5946del` and `p.Ser1982ArgfsTer22`. Insertions and deletions in a repeat are
moved to the 3' end and named as duplications where they are one.

`varanno ingest mane mane.json --version ensembl-116 --gff3 <the GFF3>` adds
the RefSeq number of each transcript (`csq_refseq`, such as `NM_004333.6`) from
Ensembl's MANE list (`tark.ensembl.org/api/transcript/manelist/`): 19,190 of
19,229 transcripts are paired, none on a different Ensembl version. The report
then writes `NM_004333.6(BRAF):c.1799T>A (p.Val600Glu)`. ClinVar names the
variant on the same transcript and version for 293,338 of 295,021 (99.4%).

Compared with the names ClinVar prints, on 300,000 variants drawn at random
from the December 2025 release (`benchmarks/hgvs_vs_clinvar.py`, counts in
`benchmarks/results/hgvs_vs_clinvar.txt`):

| | Same coding name |
|---|---|
| Single-base changes | 275,000 of 275,335 (99.9%) |
| Insertions and deletions within 55 bases of an exon | 18,688 of 18,917 (98.8%) |
| Insertions and deletions deeper in an intron | not moved to the 3' end, 756 differ |

Where the coding name matches, the protein name matches for 229,440 of 229,896
single-base changes (99.8%) and 12,635 of 13,542 insertions and deletions
(93.3%, counting ClinVar's short `fs` form as a match). Most of the rest are
differences of style: ClinVar prints `p.Met1Thr` where the HGVS rule is
`p.Met1?`, and `insTer` where we print the new stop as `Ter`. The remaining
coding differences are mostly ClinVar names given on a transcript other than
MANE Select. ClinVar writes 1,599 repeat changes in repeat-count form
(`c.54GCA[14]`); we name those as deletions or duplications.

### Patient phenotype and family evidence, 1 January 2027

`run --case case.yaml` (or `--hpo`, `--ped`) adds what is known about the
person to what is known about the variant. The case file:

```
proband: {sample: P1, sex: male, affected: true}
phenotypes: [HP:0001250, HP:0001263]          # HPO terms from the request form
excluded_phenotypes: [HP:0001631]             # looked for and absent
family:
  mother: {sample: M1, affected: false}       # samples in the same VCF
  father: {sample: F1, affected: false}
  relatives:
    - {sample: S1, relation: sibling, sex: female, affected: true}
parentage: auto                               # auto (checked from the genotypes), confirmed or assumed
```

What is computed, each with its point table in the `patient` section of
`germline/rules.yaml`:

| Criterion | Rule followed | What the run needs |
|---|---|---|
| PS2 / PM6, de novo | ClinGen SVI de novo recommendation v1.1: points by how specific the phenotype is for the gene and by whether parentage is confirmed | Both parents in the VCF with read counts, stated unaffected; HPO terms |
| PM3, in trans; BP2, in cis | ClinGen SVI PM3 recommendation v1.0: 1 point confirmed in trans with a pathogenic variant, 0.5 or 0.25 when phase is unknown, 0.5 homozygous | Recessive gene, rare variant, phenotype that fits; phase from the parents or from read-backed phasing (PS, or GATK PGT/PID) |
| PP1, co-segregation; BS4 | Biesecker et al. 2024 Table 3: 1 point per affected carrier relative (dominant), 2 per affected sibling with the same two alleles (recessive) | Affected relatives in the VCF |
| PP4, phenotype | Biesecker et al. 2024 Table 2: points from the share of patients with this phenotype the gene explains; PP1 and PP4 together at most 5 | HPO terms |

The table shows each variant's class without this evidence beside the class
with it (`germline_class_without_patient`), the gene's phenotype rank, and a
note for everything that was considered and not counted, so a reviewer sees
why a de novo or in trans finding earned nothing.

**Parentage** is checked from the genotypes: at sites where child or parent
is homozygous, a true parent and child are almost never homozygous for
opposite alleles. At most 1% over 200 or more sites is "confirmed" (PS2), 5%
or more is "excluded", between the two is "doubtful" and gives no de novo
evidence, and too few sites is "assumed" (PM6).

**Gene and phenotype matching, and why there is no OMIM in it.** HPO's own
licence allows commercial use, but its disease annotations come from two
places: rows numbered by Orphanet (CC BY 4.0) and rows numbered by OMIM, for
which HPO's documentation says OMIM must be asked. The ingest splits them:
Orphanet rows go into `pheno_orphanet` (commercial), OMIM rows into
`pheno_omim` (research profile only). Genes are linked to diseases through
GenCC (CC0) and MONDO cross-references (CC BY 4.0). A third, commercially
usable source fills much of the gap: gene profiles counted from the 11,367
published cases of Phenopacket Store (Danis et al. 2025, BSD-3-Clause).
The model gives each gene a likelihood ratio for the patient's terms
(frequency of the term in the gene's disease against its frequency across all
diseases, with credit for a more general or more specific term), turns the
best disease per gene into a share of the total, and maps that share through
a calibration table to "how often is a gene with this share the causal one".

Measured on published cases (`benchmarks/phenotype_phenopackets.py`). Genes
were split in two halves by a hash of the gene symbol; settings and the
calibration table were chosen on one half and everything below is from the
other. A case is never scored by a model that saw any case from its own
publication.

| Held-out half: 4,444 cases in 296 genes | Commercial (Orphanet + published cases) | Commercial, Orphanet only | Research (adds OMIM rows) |
|---|---|---|---|
| Causal gene ranked first | 33.9% | 18.5% | 53.7% |
| Causal gene in the top 10 | 59.3% | 43.4% | 73.6% |
| Causal gene in the top 1% of genes | 73.4% | 60% | 84.2% |
| Cases whose gene has no profile at all | 1,769 | 3,624 | 748 |

The research column is optimistic: HPO's curators wrote the OMIM-numbered
annotations partly from the same publications the test cases come from.
Even so, the gap is the price of leaving OMIM out, and an OMIM licence is the
single change that would most improve phenotype matching.

For PP4 the calibrated share matters more than the rank. In the commercial
profile the causal gene reaches a share of 0.5 or more in 9.2% of cases,
against 0.037 other genes per case; after calibration the estimated and
observed rates agree closely across the range. PP4 points are then taken
from `prior_solved` (0.4: the share of patients in whom any single gene is
found, a setting for the laboratory to replace with its own solve rate)
times that share, through Table 2 of the guidance. The first point needs a
yield of 19.1%, so PP4 is only given when the phenotype points at one gene
with a calibrated share near one half or more. Listing findings that were
looked for and absent made ranking slightly worse on these cases (top
29.7% against 33.9%), so excluded terms lower a gene's score only mildly.

**What patient evidence changes** (`benchmarks/patient_phenopackets.py`,
commercial profile, all chromosomes, rules 0.7).

*Published cases.* 5,036 cases in the held-out genes give 5,529 causal
variants with their zygosity and the patient's HPO terms; none has parents
or relatives sequenced, so this measures a single patient with phenotype
only. PS1, PM5 and PM1 see ClinVar as of December 2025.

| 5,529 causal variants | Count |
|---|---|
| Pathogenic or likely pathogenic from the variant alone | 1,853 |
| Uncertain from the variant alone | 3,676 |
| Of those, made likely pathogenic by phenotype and zygosity | 65 (1.8%); 70 when the second variant's ClinVar class is used |
| Same variants, phenotype of a patient with a different disease gene | 4 (0.1%) |
| Called benign, before or after | 0 |

A single patient's phenotype and zygosity resolve few variants. The
guidance gives at most supporting strength to a homozygous or
phase-unknown finding (PM3, given 729 times) and PP4 only when the
phenotype singles out the gene (330 times), and one or two points rarely
carry an uncertain variant to likely pathogenic.

*Hold-out variants given the gene's phenotype.* Each newly classified
ClinVar variant (one star or more) in one of 378 held-out genes is put into
a patient with the HPO terms of a published case of that gene: the hardest
test, because a benign variant in the right gene of a patient with the
right disease is where phenotype evidence can mislead.

| 6,731 pathogenic, 13,316 benign | Variant alone | Heterozygous patient | Homozygous patient |
|---|---|---|---|
| Pathogenic called pathogenic | 4,542 | 4,575 (+33) | 4,775 (+233) |
| Benign called pathogenic | 5 | 5 | 5 |
| Benign called benign | 8,839 | 8,839 | 8,839 |

No benign variant was pushed to pathogenic and no benign call was lost. An
earlier version gave the homozygous point to any rare variant and undid
2,812 benign calls in this test; PM3 and PP4 are now given only to variants
whose consequence or prediction gives a reason to suspect them.

*Trio mechanics on real genotypes* (`benchmarks/trio_giab.py`). The Genome
in a Bottle Ashkenazi family (son HG002, mother HG004, father HG003; exome,
joint-called with GATK by Oslo University Hospital, public data from NIST)
carries no disease answer, but it tests the steps a de novo or in trans
finding rests on, and each de novo claim can be looked up in the v4.2.1
benchmark calls of all three samples.

- Parentage: both true parents come out confirmed (0.39% and 0.46% opposite
  homozygotes over 33,000 sites). The father stated as a parent of the
  mother, who are unrelated, is excluded (18.7%).
- De novo: of the son's 45,099 heterozygous autosomal calls, 375 have both
  parents genotyped reference. Of the 174 the benchmarks can judge, 25 are
  real and new in the son (de novo, or arisen in the cell line), 40 are
  inherited after all and 109 are not real variants. The first version's
  gates (reads in the parents, no read with the variant in either) still
  let 90 through, of which only 24 were real. Four more gates were then
  added from what separated them: the caller's PASS, 20 reads in the
  proband and in each parent, an allele fraction between 0.3 and 0.7, and
  no second such variant within 150 bases. That leaves 34 claims: all 24
  real ones kept (the 25th had already failed the first gates),
  3 wrong, 7 in regions the benchmark cannot judge. The gates were chosen
  on this one family, so the 3 in 27 is a best case, and it is the reason
  the report asks for confirmation of any de novo finding by a second
  method. In a real run a claim must in addition be rare, in a disease
  gene and fit the phenotype.
- Phase: for 12,500 of 23,665 pairs of the son's heterozygous variants
  within 10,000 bases, the parents' genotypes decide cis or trans. The
  benchmark files carry no phase, so accuracy of those calls was not
  measured; they follow from Mendel's rules once the genotypes are right.

*What family evidence would add.* A family with a known disease answer was
not available, so the strength given to de novo, in trans and segregation
findings follows the published point tables and is covered by unit tests.
The hold-out does show what is at stake: of the 15,586 pathogenic variants
left uncertain, 5,697 are one point short of likely pathogenic, 6,697
within two and 13,111 within four, against 81, 173 and 2,505 of the 53,793
uncertain benign ones. A confirmed de novo finding with a fitting phenotype
(2 to 4 points) or a confirmed in trans finding (2 points) is therefore
where most of the remaining gain lies, and it needs parents in the VCF.

**PP2 and PM4 on the hold-out** (all chromosomes, one star or more,
208,329 variants).

| | Without PP2 and PM4 | With (shipped) |
|---|---|---|
| Pathogenic called pathogenic | 37,914 (70.4%) | 38,170 (70.9%) |
| Benign called pathogenic | 135 | 136 |
| Of our pathogenic calls, share that ClinVar agrees with | 99.65% | 99.64% |
| Variants ClinVar newly lists as uncertain that we call pathogenic (of 303,623) | 3,919 | 4,416 |

PP2 (gnomAD missense Z of 3.09 or more, pathogenic missense at five or more
residues in ClinVar, benign at no more than a tenth of them) accounts for
all of the change: 256 more correct calls for one wrong one. It also calls
497 more variants pathogenic that laboratories submitted as uncertain,
which is the cost to weigh; stricter settings were measured and scale both
down together (ten residues and 5% benign: +109 correct, +205 uncertain;
twenty and 2%: +52, +85). PM4 changes no class by itself, as 2 points with
PM2 do not reach likely pathogenic; it is carried by 401 pathogenic and 260
benign hold-out variants, odds of about 4.4 to 1 given how many more benign
variants the set holds, which fits its moderate strength. It starts to
matter together with patient evidence.

The hold-out as a whole under rules 0.7 (after the audit's more cautious
rules, with PP2 and PM4): one star or more, 70.9% of pathogenic variants
called, 99.64% of pathogenic calls agreed, 65.1% of benign called, 99.89% of
benign calls agreed, 112 pathogenic called benign, 136 benign called
pathogenic. Two stars or more (9,986 variants): 49.4%, 99.59%, 61.9%,
99.63%, 15 and 7. Full outputs are in `benchmarks/results/`.

Limits of this part:

- Relatives must be samples in the same VCF (a joint-called trio or family).
  A relative's genotype with no read counts behind it counts as unknown.
- A de novo call rests on reads at one position in three samples. Depth and
  allele-fraction gates are applied, but the finding should be confirmed by a
  second method before it is reported, and a mosaic parent cannot be seen.
- Phenotype evidence is only as good as the terms on the request. No terms,
  or a gene with no phenotype profile (1,769 of 4,444 test cases in the
  commercial profile), means no de novo, in trans or phenotype evidence is
  given: the recommendations all ask for a phenotype that fits the gene. Two
  switches in `rules.yaml` (`without_phenotype`) relax this.
- Published cases are better described than a routine request form, and all
  of them are solved, so real-world phenotype matching will be somewhat worse.
- Draft settings for the clinical geneticist to confirm: `prior_solved`, the
  three phenotype tiers (share of 0.5; top 1%; top 10% of genes), BS4 at
  strong, unaffected relatives noted but not counted, and the parentage
  limits.

### Indian population frequencies and gnomAD's genomes, 1 January 2027

Survey, licence wording and full results:
[docs/indian-population-frequencies.md](docs/indian-population-frequencies.md).
No India-specific frequency data may be used in sold reports without its
owner's written permission, so GenomeIndia (9,768 genomes, 129,938,889
variants loaded) is a research-only source. What could be added to the
commercial core is gnomAD's genomes, which see what its exomes miss.
Measured on chromosomes 3, 17, 19, 21 and 22, the only ones loaded in every
source (`benchmarks/indian_frequencies.py`, `benchmarks/indian_exome_burden.py`,
output in `benchmarks/results/indian_*`).

| | Exomes only (before) | With genomes (commercial now) | With GenomeIndia (research) |
|---|---|---|---|
| Hold-out: pathogenic called pathogenic, of 9,900 | 6,878 | 6,877 | 6,877 |
| Hold-out: pathogenic called benign | 17 | 17 | 17 |
| Hold-out: benign called benign, of 31,270 | 20,348 | 20,352 | 20,352 |
| Average Indian, of 4,540 coding variants carried: common in India (5% or more) yet not called benign by frequency | 105 | 21 | 0 |
| ... given the rarity point (PM2) yet above 0.01% in India | 26 | 20 | 0 |
| ... of those, 0.1% or more in India | 6.2 | 1.0 | 0 |
| One Indian genome (1000 Genomes HG03713, chromosomes 19 and 22): coding variants left uncertain, of 2,266 | 196 | 134 | 130 |

The ClinVar hold-out barely moves because newly submitted variants are
mostly too rare to be in any population set; the difference shows in what a
patient actually carries. No variant that ClinVar holds as pathogenic is at
1% or more in GenomeIndia on these chromosomes (963 looked at).

### Checked on public reference samples, 1 January 2027

The whole path (VCF in, annotation, classification, tiers, report out) was run as a laboratory would run it
on 43 public datasets: 28 exomes of the seven Genome in a Bottle people (HG001 to HG007, 100x, called by
DeepVariant 1.0, GATK4, Octopus and Strelka2), a 30x genome of HG002, a trio made from the three Ashkenazi
single-person files, and 13 tumour and normal pairs of the SEQC2 cell line HCC1395 (exome and genome, Mutect2,
Strelka and SomaticSniper, a purity series from 100% to 5% tumour, and a formalin-fixed sample). Truth is the
GIAB benchmark v4.2.1 inside its confident regions (HG001 to HG005) and the SEQC2 high-confidence somatic
list v1.2.1.

Tumour with matched normal:

- No truth-set variant was called germline in any of the 13 runs; 2 to 168 per run were left undetermined.
- TP53 p.Arg175His and BRCA2 p.Glu1593Ter are Tier I-B in every run where the caller passed them, down to
  10% tumour content (allele fractions 0.11 and 0.09). At 5% the caller passes neither.
- The genome runs recover 38,072 (Mutect2) and 38,145 (Strelka) of the 41,072 truth variants.
- Tumour burden falls from 16.6 to 4.8 per megabase as tumour content falls from 100% to 5%: the figure
  follows the caller's sensitivity and is not corrected for purity.
- Tier II-C from evidence about a gene in general is unreliable on exome calls: of ten such calls, nine are
  not in the truth set (allele fraction 1 to 13%) and all ten are of uncertain oncogenicity. The report
  prints a caution on each.

Healthy people:

- A report lists 3 to 12 pathogenic or likely pathogenic variants per exome (DeepVariant 4 to 6, GATK4
  without filtering 6 to 10, Octopus 4 to 10, Strelka2 3 to 12), 184 over the 28 exomes.
- Where the benchmark can judge, and counting each person's variant once, 19 listed findings are real
  carrier findings and 33 are not in the benchmark. Fourteen of the 33 are three ClinVar two-star records at
  sites short reads call unreliably (PRSS1 c.47C>T, SLC9B1 c.1338_1339del, SMPD1 c.564dup).
- All 25 judgeable listed findings at a site gnomAD marks as failed are false, and none of the 19 real ones
  is at such a site. For scale, 2,628 of 340,004 ClinVar pathogenic or likely pathogenic variants with one
  star or more (0.8%) sit at gnomAD-failed sites. The engine blocks a computed pathogenic class there only
  when the variant is also seen in 5% of a population; going further is a decision for the laboratory.
- With secondary findings switched on, 2 of 7 people get one (an RYR2 frameshift, a TTN stop-gain).
- The genome (4,930,972 variants) takes 9 min 19 s and 9.1 GB on 4 cores, the report 8 s; it lists 3
  pathogenic or likely pathogenic variants and no secondary finding.
- The trio confirms both parents, counts no de novo evidence and changes no class.
- Sex from the X chromosome is right for all 29 samples (men 0.04 to 0.18 heterozygous, women 0.44 to 0.64).
- Splice scores for one exome (22,027 variants, 16 minutes) move 13,239 of 36,019 uncertain variants to
  likely benign and change no listed finding.

Not covered by these files: copy number and fusion calls, panels sequenced as panels, and a family with a
real disease (so de novo calling was not exercised).

### Consensus defaults, 2 January 2027

Each open policy decision was checked against the published guidance, read at the source. Where the
guidance is clear the default changed and the old behaviour is a switch; where it is not, nothing changed
and the question stays with the clinical geneticist. Quotes, sources and the full list of what stays open
are in [docs/consensus-defaults.md](docs/consensus-defaults.md). Germline rules 0.12-draft, somatic rules
0.6-draft, 525 tests.

| Decision | Guidance | Default now | Switch back |
|---|---|---|---|
| PVS1 in genes without a ClinGen dosage verdict | Abou Tayoun 2018, Table 1: loss of function must be a documented disease mechanism, judged from gene validity and the known pathogenic loss-of-function variants | full strength, two levels lower, or not applied, from GenCC validity plus ClinVar counts per gene (`lofcounts` bundle, written by `build-knowledge`) | `lof.mechanism: gencc_only` |
| Stand-alone benign frequency (BA1, BS1) | ClinGen, June 2025: use gnomAD's filtering allele frequency of the highest group, or 2,000 alleles in that group | filtering allele frequency; plain frequency only with 2,000 alleles | `frequency.benign_frequency: af` |
| Pathogenic calls at sites gnomAD marks as failed | ACMG sequencing standard (Rehder 2021): confirm by another method where calls are unreliable; nothing supports changing the class | separate report section "to confirm by a second method before reporting"; class unchanged | `report.needs_confirmation: []` |
| CIViC level C (case reports) | AMP/ASCO/CAP 2017 puts case reports at level D | Tier II-D, was II-C | `tiers` table in the somatic rules |
| AlphaMissense thresholds | Bergquist 2025, Table 1 | checked against the printed table, already right | |
| Gene-wide tumour evidence only for variants called oncogenic | no guideline says so in terms | unchanged; the switch was measured and costs too much (below) | `tiers.category_needs_oncogenic: true` turns it on |

Measured with the same code and data, old settings against new (files in `benchmarks/results/`, names
ending `rules012`, `rules06` and `2027-01-02`):

| | Before | Now |
|---|---|---|
| Hold-out, one star: pathogenic called pathogenic | 38,166 of 53,868 (70.9%) | 36,871 (68.4%) |
| Hold-out, one star: benign called pathogenic | 136 | 41 |
| Hold-out, one star: pathogenic called benign | 111 | 111 |
| Hold-out, one star: benign called benign | 100,363 of 154,461 (65.0%) | 100,329 (65.0%) |
| Hold-out, one star: pathogenic calls that are right | 99.64% | 99.89% |
| Hold-out, two stars: pathogenic called pathogenic | 1,682 of 3,412 (49.3%) | 1,655 (48.5%) |
| Hold-out, two stars: benign called pathogenic | 7 | 4 |
| Newly submitted uncertain variants called pathogenic | 246 of 17,658 (1.39%) | 123 (0.70%) |
| Pathogenic calls matching a laboratory, counting those | 89.7% | 94.5% |
| Healthy exomes, listed as findings per report | 6.95 | 3.25 |
| Healthy exomes, findings: real / false (each variant once per person) | 19 / 33 | 14 / 5, plus 0 / 16 in the confirm-first section |

What it costs:

- 1,295 true pathogenic variants (2.4 points of sensitivity at one star) stay uncertain. They are
  truncating variants in genes where loss of function does not pass the paper's test as a cause of disease.
- Five variants that healthy reference people really carry are no longer called likely pathogenic
  (PKHD1L1 p.Gln2669Ter, KRT17 p.Lys262Ter in two people, MYH8 p.Arg1292Ter, RYR2 c.6493dup). None came
  from an expert classification; all were the engine's own PVS1-plus-rarity calls. Whether that is a loss
  or a correction is the geneticist's call; the decision record lists them.
- 34 benign variants (of 100,363) stay uncertain under the frequency rule. That change is adopted because
  it is what ClinGen says, not because it scores better.
- The tumour switch that was left off: turned on, ClinVar Tier III records called Tier I fall from 32 to
  8, but correct Tier I calls fall from 464 to 125 of 753 (231 if a ClinVar germline pathogenic record may
  vouch). The engine still leaves about half of real drivers at uncertain oncogenicity, so it stays off.

`benchmarks/giab_findings.py` is the new benchmark for the healthy exomes: it runs every file, writes the
report and judges each listed variant against the person's Genome in a Bottle benchmark.

## Known limits

- Population frequencies: the figures above come from five chromosomes; the
  full `gnomad-joint` load (two to three hours, estimated) has not been run.
  gnomAD's genomes are read for coding exons only, so whole-genome patients
  still have no frequency outside them in the commercial profile.
  GenomeIndia gives one pooled frequency for India, no allele counts, and
  chromosomes 1 to 22 only.

- Splice scores are computed per variant by a separate GPL-3.0 tool and must
  be pre-computed for each sample's variants (about 55 variants a second on 4
  cores). GPL allows commercial use; shipping the scorer itself to customers
  brings source-sharing duties, so confirm with counsel before that. Pangolin
  (also GPL-3.0) has not been measured. No genome-wide score table exists yet.
- Only MANE Select is annotated. Other transcripts are used only to withhold
  benign splice evidence where they are coding.
- AlphaMissense licence, checked 1 January 2027: the file Zenodo publishes
  under CC BY 4.0 (record 10813168, version 3) is byte for byte the file
  already in the build (same md5, 9fd167735f16a1b87da6eb3e4c25fcb5), and it
  still carries the first release's line "Licensed under CC BY-NC-SA 4.0".
  There is no separate "commercial copy". By default the ingest trusts the
  line in the file and keeps the scores out of the commercial profile.
  `varanno ingest alphamissense FILE --licence-record zenodo` takes the
  licence from the record instead, only for a file with that checksum, and
  writes both statements into the manifest. Which statement governs is the
  laboratory's decision. Decided by Pranav on 1 January 2027: rely on the
  Zenodo record, so build the bundle with `--licence-record zenodo`; reports
  must credit AlphaMissense (Cheng 2023). Still worth a confirmation from
  counsel. The germline hold-out figures above were always measured with
  AlphaMissense loaded, so they now describe the commercial profile as built.
- AlphaMissense thresholds were transcribed from an extracted copy of
  Bergquist 2025 Table 1 and must be checked against the printed table.
- Gene roles (tumour suppressor or oncogene) in the commercial profile come
  from provisional rules over ClinGen, GenCC and CIViC and cover about 130
  genes. A curated open list is needed.
- Expression-based evidence is not handled. Microsatellite status and genomic
  scar scores are estimates or read-in results, as their section says.
  Tumour mutation burden is reported but not calibrated against a reference
  assay.
- Cohort protein numbering follows the cohort's transcripts, which for a few
  genes differ from MANE Select.
- Gene-wide therapy evidence ("PALB2 mutation") is applied to any
  protein-changing variant of the gene, including ones of uncertain
  oncogenicity. The report marks those for the reviewer. Restricting it to
  oncogenic variants is a switch (`tiers.category_needs_oncogenic`), off by
  default because it removes 357 of 460 correct Tier I calls against ClinVar.
- CIViC records that still cannot reach a small variant: internal tandem
  duplications (FLT3, BCOR), domain-wide profiles (FLT3 TKD, ABL1 TKD, TP53
  DNA binding domain), star alleles, profiles that combine two alterations,
  and an insertion that CIViC names one way and HGVS another. A variant just
  before a transcript is called `upstream` and named for the gene, but no
  rule scores it; mitochondrial variants are not interpreted.
- Panels are given as a gene list by the user. Gene lists of the common
  commercial panels are not shipped.
- Read counts are taken from GT, AD, DP and AF or VAF (GATK, DeepVariant,
  Mutect2, Strelka2 germline), from Strelka's somatic tier 1 counts
  (AU/CU/GU/TU, TAR/TIR) and from SomaticSniper's BCOUNT. Octopus writes no
  allele counts, so its calls carry a genotype and depth only. VarScan's
  fields (RD, AD, FREQ) are not read yet.
- `run` reports an existing expert classification of the same variant where
  there is one (ClinVar at two stars or more for germline; a CIViC assertion
  or ClinVar's somatic classification for tumours) and keeps our computed
  class beside it. Which records qualify is a policy choice to confirm.
- Without a genome file, insertions and deletions more than 60 bases from an
  exon are looked up as written, not left-aligned.
- No comparison against a paid product has been run yet. The hold-out sets
  and scorers are ready for one.
- Germline criteria not built: PS3/BS3 (functional studies), PS4 (case
  counts), BS2 (seen in healthy adults), BP1, BP3, BP5, and ClinGen
  gene-specific rule sets. Mitochondrial inheritance, mosaic parents and
  imprinting are not modelled in the family evidence.
