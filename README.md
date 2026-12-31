# varanno

Open variant annotation engine for germline and somatic variants, built only
on sources a company may use in clinical reports.

Phase 1 (foundation) is in place:

- **Source registry** (`varanno/sources.yaml`): every source carries its licence.
  The `commercial` profile uses only sources marked `yes`; `confirm` counts as no.
- **Normalisation** (`varanno/normalize.py`): chromosome naming, allele trimming,
  left-alignment when a reference is supplied.
- **Versioned bundles** (`bundles/<source>/<version>/`): Parquet data plus a
  manifest with the release, checksum and licence.
- **ClinVar ingest**: germline classification, review stars, oncogenicity and
  somatic clinical impact.
- **AlphaMissense ingest**: one row per variant, highest score across transcripts.
  Tested on a fixture only; the real file has not been run yet.
- **Annotation**: a DuckDB join of a VCF against all permitted bundles. Each run
  writes a `.run.json` that pins the exact source versions used.

## Also in place (draft, not clinically validated)

- **Hold-out benchmark** (`varanno/benchmark/temporal.py`): truth set from two ClinVar
  releases, plus a scorer. Not yet run on real data.
- **Germline points engine** (`varanno/germline/`): rules live in `rules.yaml`.
  Implements BA1, BS1 (gene overrides only), PM2 at supporting strength and
  PP3/BP4 from AlphaMissense at ClinGen-calibrated thresholds. PVS1, PS, PM1, PM5,
  segregation and de novo criteria are not built.

## Use

```
make setup
make test                      # tests run locally; there is no GitHub Actions workflow
curl -o downloads/clinvar.vcf.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
.venv/bin/varanno ingest clinvar downloads/clinvar.vcf.gz
.venv/bin/varanno annotate sample.vcf --out annotated.parquet --profile commercial
.venv/bin/varanno sources --profile commercial
```

Docker: `docker build -t varanno . && docker run --rm -v $PWD:/work -w /work varanno sources`

## Measured on 31 December 2026

ClinVar release 2026-12-28: 4,627,834 variants ingested in 57 seconds into a
110 MB Parquet file. One million variants annotated in 3.5 seconds on one machine.

## Real-data checks, 31 December 2026

- AlphaMissense: 71,034,269 variants ingested in 1 min 52 s. The copy on the
  Google bucket still carries a CC BY-NC-SA header, so the ingest marks it
  non-commercial. Use the Zenodo copy (CC BY 4.0) for a commercial bundle.
- gnomAD v4.1 exomes, chromosome 21: streamed 2.25 GB in 3 minutes into a 24 MB
  part file (838,522 variants with an observed allele).
- Calibrated AlphaMissense evidence against ClinVar missense variants at two
  stars or more: 70.0% of 25,317 pathogenic variants receive PP3 and 3.8%
  wrongly receive BP4; 75.6% of 40,965 benign variants receive BP4 and 2.4%
  wrongly receive PP3. This is a sanity check, not an independent test,
  because the calibration itself used ClinVar.
- Draft engine on chromosome 21 single-nucleotide variants (5,504 with a
  confident ClinVar call): no benign variant was called pathogenic; 1,284 of
  4,767 benign variants were called benign or likely benign; 5 of 737
  pathogenic variants were called likely benign on predictor evidence alone;
  no pathogenic variant can be called pathogenic yet, because frequency plus
  predictor evidence tops out at 5 points.

## Not built yet

Left-alignment against a real GRCh38 reference in the pipeline, transcript
consequences (Ensembl VEP), the full gnomAD run, ClinGen, CIViC, the
rest of the germline criteria, and the somatic engine.
