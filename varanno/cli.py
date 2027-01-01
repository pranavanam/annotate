from __future__ import annotations

import argparse
import json
from pathlib import Path

from .registry import PROFILES, load_registry


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="varanno")
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("sources", help="list sources and whether a profile may use them")
    s.add_argument("--profile", choices=PROFILES, default="commercial")

    i = sub.add_parser("ingest", help="ingest a source file into a versioned bundle")
    i.add_argument("source", choices=["clinvar", "clinvar-xml", "alphamissense", "gnomad", "gnomad-joint", "gnomad-mito", "genomeindia", "mitotip", "genemodels", "clingen", "clingen-regions", "gencc", "civic", "splice", "segdups", "doid", "mane", "constraint", "phenotype", "phenotype-cases"])
    i.add_argument("file")
    i.add_argument("--bundles", default="bundles")
    i.add_argument("--version")
    i.add_argument("--part", help="gnomad and gnomad-joint: the chromosome of this call, e.g. chr21")
    i.add_argument("--licence-record", choices=["zenodo"], help="alphamissense only: take the licence (CC BY 4.0) from the Zenodo record instead of the "
                   "non-commercial line inside the file; refused unless the file's checksum is the one Zenodo publishes")
    i.add_argument("--cds", help="genemodels only: the Ensembl CDS FASTA matching the GFF3")
    i.add_argument("--gff3", help="mane only: the GFF3 the gene models were built from, to check transcript versions")
    i.add_argument("--genome", help="genemodels only: GRCh38 FASTA, to resolve indels in repeats at exon edges")
    i.add_argument("--hpo-obo", help="phenotype only: hp.obo (FILE is phenotype.hpoa)")
    i.add_argument("--gencc", help="phenotype only: the GenCC submissions export")
    i.add_argument("--mondo", help="phenotype only: mondo.obo, for disease cross-references")

    c = sub.add_parser("classify", help="germline classification of an annotated Parquet file")
    c.add_argument("annotated")
    c.add_argument("--out", required=True)
    c.add_argument("--rules", help="rules file; default is the packaged draft")
    c.add_argument("--bundles", default="bundles", help="for the known pathogenic missense table (PS1, PM5)")
    c.add_argument("--ancestry", help="patient's population: afr amr asj eas fin mid nfe sas, or ind (Indian: South Asian in gnomAD, plus Indian data where the profile may use it)")

    r = sub.add_parser("run", help="VCF to classified table in one step: germline sample, or tumour with matched normal")
    r.add_argument("vcf")
    r.add_argument("--out", required=True, help=".parquet")
    r.add_argument("--bundles", default="bundles")
    r.add_argument("--sample", help="germline run: sample name, if the VCF has several")
    r.add_argument("--tumour", help="tumour run: tumour sample name")
    r.add_argument("--normal", help="tumour run: matched normal sample name")
    r.add_argument("--ancestry", help="patient's population: afr amr asj eas fin mid nfe sas, or ind (Indian: South Asian in gnomAD, plus Indian data where the profile may use it)")
    r.add_argument("--tumour-type", help="tumour type as reported, e.g. 'lung adenocarcinoma'")
    r.add_argument("--profile", choices=PROFILES, default="commercial")
    r.add_argument("--genome", help="indexed GRCh38 FASTA: left-align insertions and deletions everywhere, not only near exons")
    r.add_argument("--include-filtered", action="store_true",
                   help="also keep records the variant caller marked as failing its own filters (FILTER other than PASS); left out and counted by default")
    r.add_argument("--no-build-check", action="store_true",
                   help="do not refuse a VCF whose header or reference alleles are not GRCh38 (for a file known to be GRCh38 with an unusual reference)")
    r.add_argument("--germline-cnv", help="inherited deletions and duplications of the patient: a structural variant VCF or a table (see `varanno cnv`)")
    r.add_argument("--cnv", help="tumour run: copy number segments from CNVkit (.cns) or GATK (.called.seg, .modelFinal.seg)")
    r.add_argument("--purity", type=float, help="tumour run: fraction of tumour cells in the sample (0.1 to 1), for copy number")
    r.add_argument("--ploidy", type=float, default=2.0, help="tumour run: average tumour ploidy, used with --purity (default 2)")
    r.add_argument("--fusions", help="tumour run: fusion calls from Arriba (fusions.tsv) or STAR-Fusion")
    r.add_argument("--sv", help="tumour run: structural variant VCF from Manta, GRIDSS, Delly, Lumpy or SvABA (GRCh38)")
    r.add_argument("--hrd-segments", help="tumour run: allele-specific copy number segments (ASCAT, PURPLE, Sequenza, FACETS, CNVkit with cn1/cn2) for genomic scar scores")
    r.add_argument("--msi-result", help="tumour run: result file of an MSI caller (MSIsensor, MSIsensor2, MSIsensor-pro summary, or MANTIS .status)")
    r.add_argument("--regions", help="tumour run: BED file of the assay's target regions, for mutation burden on a panel")
    r.add_argument("--case", help="germline run: case file (YAML, JSON or a phenopacket) with phenotype and family, see varanno/case.py")
    r.add_argument("--hpo", help="germline run: the patient's HPO terms, comma separated; adds to the case file")
    r.add_argument("--ped", help="germline run: pedigree (PED) file whose ids are the VCF sample names, instead of a case file")

    so = sub.add_parser("somatic", help="oncogenicity and AMP tier for an annotated Parquet file")
    so.add_argument("annotated")
    so.add_argument("--out", required=True)
    so.add_argument("--bundles", default="bundles")
    so.add_argument("--profile", choices=PROFILES, default="commercial")
    so.add_argument("--tumour-type", help="tumour type as reported, e.g. 'lung adenocarcinoma'")

    rp = sub.add_parser("report", help="report draft (HTML and JSON) from a table written by `run`")
    rp.add_argument("result")
    rp.add_argument("--out", required=True, help=".html; the same content is written beside it as .json")
    rp.add_argument("--panel", help="only these genes are analysed: a file of gene symbols, one per line, or a built-in list (see `varanno panels`)")
    rp.add_argument("--panel-name")
    rp.add_argument("--patient-id")
    rp.add_argument("--secondary-findings", action="store_true",
                    help="add the ACMG secondary findings section (exome or genome, and only when the patient agreed to receive them)")

    gc = sub.add_parser("cnv", help="classify inherited deletions and duplications (ACMG/ClinGen copy number standard) from a caller's VCF or a table")
    gc.add_argument("file", help="structural variant VCF (<DEL>, <DUP>, <CNV>), or a table: chrom, start, end, DEL or DUP")
    gc.add_argument("--bundles", default="bundles")
    gc.add_argument("--sample", help="VCF sample to read; default the first")
    gc.add_argument("--out", help="write the result as JSON here; default prints a summary")
    pn = sub.add_parser("panels", help="built-in gene lists of widely sold tumour and inherited cancer tests, with the public document each came from")
    pn.add_argument("id", nargs="?", help="print the genes of this list, one per line")
    ev = sub.add_parser("evidence", help="search literature, open trials and FDA labels for the variants a report lists")
    ev.add_argument("result", help="table written by `run`; the searches are saved beside it as .evidence.json")
    ev.add_argument("--country", help="list trial sites in this country first, e.g. India")
    ev.add_argument("--only", help="comma-separated: literature,trials,approvals,approvals_eu")
    ev.add_argument("--cache", help="folder for saved answers; default is beside the result")
    ev.add_argument("--offline", action="store_true", help="answer from the cache only")
    ev.add_argument("--max-variants", type=int, default=60)
    ev.add_argument("--biomarker", help="comma-separated tumour-wide findings from other tests to search as well: msi-high, tmb-high "
                                        "(a high mutation burden found by the run itself is searched without asking)")
    ev.add_argument("--bundles", default="bundles", help="bundles folder: the Disease Ontology adds parent tumour types to the trial search, and the "
                                                         "curated evidence adds the papers it cites to the literature list")

    aw = sub.add_parser("approvals", help="FDA and EMA approvals and new indications in a date range whose indication names a gene")
    aw.add_argument("--regulator", default="fda,ema", help="comma-separated: fda,ema")
    aw.add_argument("--since", required=True, help="YYYY-MM-DD")
    aw.add_argument("--until", help="YYYY-MM-DD; default today")
    aw.add_argument("--bundles", default="bundles", help="for the genes and therapies already in the knowledge base")
    aw.add_argument("--out", help=".json; default prints a summary only")
    aw.add_argument("--cache", default=".evidence-cache")
    df = sub.add_parser("diff", help="what changed between two runs of the same sample, e.g. after new ClinVar or CIViC bundles")
    df.add_argument("old")
    df.add_argument("new")
    df.add_argument("--out", help="write the full list of changes here as JSON")

    ra = sub.add_parser("reanalyse", help="rerun with the old run's settings against the current sources, and list what changed")
    ra.add_argument("old", help="result table of the earlier run, or with --all the folder of stored runs")
    ra.add_argument("--vcf", help="the sample's VCF")
    ra.add_argument("--out", help="new result table (.parquet)")
    ra.add_argument("--bundles", default="bundles")
    ra.add_argument("--all", action="store_true", help="sweep a service's run folder: rerun every stored run whose sources have moved")
    ra.add_argument("--check-only", action="store_true", help="with --all: say which runs are behind, rerun nothing")

    k = sub.add_parser("build-knowledge", help="derive gene roles and known oncogenic changes from the bundles")
    k.add_argument("--bundles", default="bundles")
    k.add_argument("--version", required=True)

    a = sub.add_parser("annotate", help="annotate a VCF against the bundles")
    a.add_argument("vcf")
    a.add_argument("--bundles", default="bundles")
    a.add_argument("--out", required=True, help=".parquet or .tsv")
    a.add_argument("--genome", help="indexed GRCh38 FASTA: left-align insertions and deletions everywhere, not only near exons")
    a.add_argument("--include-filtered", action="store_true",
                   help="also keep records the variant caller marked as failing its own filters (FILTER other than PASS); left out and counted by default")
    a.add_argument("--no-build-check", action="store_true",
                   help="do not refuse a VCF whose header or reference alleles are not GRCh38 (for a file known to be GRCh38 with an unusual reference)")
    a.add_argument("--profile", choices=PROFILES, default="commercial")

    args = ap.parse_args(argv)
    if args.cmd == "sources":
        for name, src in load_registry().items():
            flag = "use " if src.allowed(args.profile) else "skip"
            print(f"{flag}  {name:14} {src.layer:22} {src.licence}")
    elif args.cmd == "ingest":
        from .ingest import alphamissense, clinvar, genelevel, genemodels, gnomad
        if args.source == "genemodels":
            if not args.cds:
                ap.error("genemodels needs --cds")
            print(json.dumps(genemodels.ingest(args.file, args.bundles, args.cds, args.version, genome_fasta=args.genome), indent=2))
            return 0
        if args.source == "constraint":
            if not args.version:
                ap.error("constraint needs --version, e.g. v4.1")
            print(json.dumps(genelevel.ingest_constraint(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "phenotype":
            from .ingest import phenotype
            if not (args.hpo_obo and args.gencc):
                ap.error("phenotype needs --hpo-obo and --gencc (and --mondo for cross-references)")
            print(json.dumps(phenotype.ingest(args.file, args.hpo_obo, args.gencc, args.mondo, args.bundles, args.version), indent=2))
            return 0
        if args.source == "phenotype-cases":
            from .ingest import phenotype
            print(json.dumps(phenotype.ingest_cases(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "mane":
            if not args.version:
                ap.error("mane needs --version, the gene model bundle to add RefSeq numbers to, e.g. ensembl-116")
            print(json.dumps(genemodels.add_refseq(args.bundles, args.file, args.version, args.gff3), indent=2))
            return 0
        if args.source == "doid":
            from .ingest import disease
            print(json.dumps(disease.ingest(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "civic":
            from .ingest import civic
            if not args.version:
                ap.error("civic needs --version, the download date")
            print(json.dumps(civic.ingest(args.file.split(","), args.bundles, args.version), indent=2))
            return 0
        if args.source == "clinvar-xml":
            from .ingest import clinvar_xml
            print(json.dumps(clinvar_xml.ingest(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "splice":
            from .ingest import splice
            if not args.version:
                ap.error("splice needs --version, the model used, e.g. openspliceai-mane-400nt")
            print(json.dumps(splice.ingest(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "segdups":
            from .ingest import regions
            if not args.version:
                ap.error("segdups needs --version, the stratification release, e.g. v3.6")
            print(json.dumps(regions.ingest_segdups(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "clingen-regions":
            print(json.dumps(genelevel.ingest_clingen_regions(args.file, args.bundles, args.version), indent=2))
            return 0
        elif args.source == "clingen":
            print(json.dumps(genelevel.ingest_clingen_dosage(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "gencc":
            if not args.version:
                ap.error("gencc needs --version, the download date")
            print(json.dumps(genelevel.ingest_gencc(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "mitotip":
            from .ingest import mitotip
            if not args.version:
                ap.error("mitotip needs --version, the download date")
            print(json.dumps(mitotip.ingest(args.file, args.bundles, args.version), indent=2))
            return 0
        if args.source == "gnomad-joint":
            from .ingest import gnomad_joint
            if not (args.version and args.part and "{chrom}" in args.file):
                ap.error("gnomad-joint needs --version (e.g. v4.1-joint-coding), --part (e.g. chr17) and {chrom} in FILE")
            print(json.dumps(gnomad_joint.ingest(args.file, args.bundles, args.version, args.part), indent=2))
            return 0
        if args.source == "genomeindia":
            from .ingest import genomeindia
            print(json.dumps(genomeindia.ingest(args.file, args.bundles, **({"version": args.version} if args.version else {})), indent=2))
            return 0
        if args.source == "gnomad-mito":
            from .ingest import gnomad_mito
            print(json.dumps(gnomad_mito.ingest(args.file, args.bundles, args.version or "v3.1"), indent=2))
            return 0
        mod = {"clinvar": clinvar, "alphamissense": alphamissense, "gnomad": gnomad}[args.source]
        kw = {"version": args.version} if args.version else {}
        if args.source == "alphamissense" and args.licence_record:
            kw["licence_record"] = args.licence_record
        if args.source == "gnomad":
            if not args.version:
                ap.error("gnomad needs --version, e.g. v4.1-exomes")
            kw["part"] = args.part or "all"
        print(json.dumps(mod.ingest(args.file, args.bundles, **kw), indent=2))
    elif args.cmd == "cnv":
        from .germline import cnv as gcnv
        res = gcnv.classify_file(args.file, args.bundles, args.sample)
        if args.out:
            Path(args.out).write_text(json.dumps(res, indent=2) + "\n")
        print(json.dumps({k: v for k, v in res.items() if k != "cnvs"}, indent=2))
        for c in res["cnvs"]:
            if c["class"] != "Benign":
                print(f"{c['class']:<23} {c['points']:+.2f}  chr{c['chrom']}:{c['start']}-{c['end']} {c['type']}  {c['genes']} genes  {', '.join((c['dosage_regions'] + c['dosage_genes'])[:5])}")
    elif args.cmd == "panels":
        from . import panels as pn
        if args.id:
            print("\n".join(pn.get(args.id)["genes"]))
        else:
            print(pn.about() + "\n")
            for q in pn.panels():
                print(f"{q['id']:<20} {q['genes_listed']:>4} genes  {q['name']} ({q['maker']}; {q['kind']})\n{'':<20} from {q['source']['document']}, {q['source']['where']}: {q['source']['url']}")
    elif args.cmd == "somatic":
        from .somatic.run import classify_file as somatic_file
        print(json.dumps(somatic_file(args.annotated, args.out, args.bundles, args.tumour_type, profile=args.profile), indent=2))
    elif args.cmd == "build-knowledge":
        from .somatic.knowledge import build
        print(json.dumps(build(args.bundles, args.version), indent=2))
    elif args.cmd == "classify":
        from .germline.run import classify_file
        print(json.dumps(classify_file(args.annotated, args.out, args.rules, args.bundles, ancestry=args.ancestry), indent=2))
    elif args.cmd == "report":
        from .report import write
        print(json.dumps(write(args.result, args.out, args.panel, args.panel_name, args.patient_id, args.secondary_findings), indent=2))
    elif args.cmd == "evidence":
        from .evidence.collect import KINDS, collect
        kinds = tuple(k for k in (args.only.split(",") if args.only else KINDS))
        if bad := [k for k in kinds if k not in KINDS]:
            ap.error(f"unknown evidence kind {bad}; expected {KINDS}")
        print(json.dumps(collect(args.result, country=args.country, cache_dir=args.cache, offline=args.offline, kinds=kinds,
                                 max_variants=args.max_variants, bundle_root=args.bundles,
                                 biomarkers=[b for b in (args.biomarker or "").split(",") if b]), indent=2))
    elif args.cmd == "approvals":
        from .evidence.watch import run_watch
        print(json.dumps(run_watch(args.since, args.until, args.bundles, args.out, args.cache, regulators=tuple(args.regulator.split(","))), indent=2))
    elif args.cmd == "reanalyse":
        from .compare import reanalyse, sweep
        if args.all:
            print(json.dumps(sweep(args.old, args.bundles, rerun=not args.check_only), indent=2))
        else:
            if not args.vcf or not args.out:
                ap.error("reanalyse needs --vcf and --out (or --all for a folder of stored runs)")
            d = reanalyse(args.old, args.vcf, args.bundles, args.out)
            Path(args.out + ".changes.json").write_text(json.dumps(d, indent=2) + "\n")
            print(json.dumps(d | {"changes": f"{d['changed']} written to {args.out}.changes.json"}, indent=2))
    elif args.cmd == "diff":
        from .compare import diff
        d = diff(args.old, args.new)
        if args.out:
            Path(args.out).write_text(json.dumps(d, indent=2) + "\n")
            d = d | {"changes": f"{d['changed']} written to {args.out}"}
        print(json.dumps(d, indent=2))
    elif args.cmd == "run":
        from .pipeline import run
        case = None
        if args.case or args.ped or args.hpo:
            from .case import Case
            if args.case and args.ped:
                ap.error("give --case or --ped, not both")
            case = Case.from_file(args.case) if args.case else Case.from_ped(args.ped, args.sample) if args.ped else Case()
            case.hpo += [t.strip() for t in (args.hpo or "").split(",") if t.strip()]
        print(json.dumps(run(args.vcf, args.out, args.bundles, args.sample, args.tumour, args.normal, args.ancestry,
                             args.tumour_type, args.profile, args.regions, args.genome, args.cnv, args.fusions, args.purity, args.ploidy, case=case, germline_cnv=args.germline_cnv, sv=args.sv,
                             hrd_segments=args.hrd_segments, msi_result=args.msi_result,
                             include_filtered=args.include_filtered, check_build=not args.no_build_check), indent=2))
    elif args.cmd == "annotate":
        from .annotate import annotate
        print(json.dumps(annotate(args.vcf, args.bundles, args.out, args.profile, genome=args.genome, include_filtered=args.include_filtered, check_build=not args.no_build_check), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
