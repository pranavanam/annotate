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

## Not built yet

Left-alignment against a real GRCh38 reference in the pipeline, transcript
consequences (Ensembl VEP), gnomAD, ClinGen, CIViC, the
rest of the germline criteria, and the somatic engine.
