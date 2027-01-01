"""Gene-level sources, the old-release XML reader and their place in annotation."""
import duckdb
import pyarrow.parquet as pq

from varanno.annotate import annotate
from varanno.ingest import clinvar_xml, genelevel
from varanno.ingest.genemodels import SCHEMA as GM_SCHEMA
from varanno.bundle import write_manifest
from varanno.registry import load_registry

import pyarrow as pa

from test_consequence import build, gpos, _make_stop

DOSAGE = """#ClinGen Gene Curation Results
#31 Dec,2026
#Gene Symbol\tGene ID\tcytoBand\tGenomic Location\tHaploinsufficiency Score\tHaploinsufficiency Description\tHaploinsufficiency PMID1\tHaploinsufficiency PMID2\tHaploinsufficiency PMID3\tHaploinsufficiency PMID4\tHaploinsufficiency PMID5\tHaploinsufficiency PMID6\tTriplosensitivity Score\tTriplosensitivity Description\tTriplosensitivity PMID1\tTriplosensitivity PMID2\tTriplosensitivity PMID3\tTriplosensitivity PMID4\tTriplosensitivity PMID5\tTriplosensitivity PMID6\tDate Last Evaluated\tHaploinsufficiency Disease ID\tTriplosensitivity Disease ID
GENE1\t1\t1p\tchr1:1-2\t3\tSufficient evidence\t\t\t\t\t\t\t0\tNo evidence\t\t\t\t\t\t\t2020-01-01\tMONDO:1\t
GENE2\t2\t1p\tchr1:3-4\t30\tRecessive\t\t\t\t\t\t\tNot yet evaluated\t\t\t\t\t\t\t\t2020-01-01\t\t
"""


def test_clingen_dosage_ingest(tmp_path):
    f = tmp_path / "d.tsv"
    f.write_text(DOSAGE)
    m = genelevel.ingest_clingen_dosage(f, tmp_path / "b")
    assert (m["version"], m["rows"], m["key"]) == ("2026-12-31", 2, "gene")
    rows = pq.read_table(tmp_path / "b/clingen/2026-12-31/data.parquet").to_pylist()
    assert rows[0]["hi_score"] == 3 and rows[1]["hi_score"] == 30 and rows[1]["ts_score"] is None


def test_gencc_keeps_strongest_and_survives_newlines_in_notes(tmp_path):
    f = tmp_path / "g.tsv"
    f.write_text('gene_symbol\tdisease_title\tclassification_title\tmoi_title\tsubmitted_as_notes\n'
                 'GENE1\tSyndrome A\tLimited\tAutosomal dominant\t"line one\nline two"\n'
                 'GENE1\tSyndrome B\tDefinitive\tAutosomal recessive\t\n'
                 'GENE2\tSyndrome C\tSupportive\tUnknown\t\n')
    genelevel.ingest_gencc(f, tmp_path / "b", "v1")
    rows = {r["gene"]: r for r in pq.read_table(tmp_path / "b/gencc/v1/data.parquet").to_pylist()}
    assert rows["GENE1"]["best_classification"] == "Definitive" and rows["GENE1"]["moi"] == "Autosomal recessive"
    assert rows["GENE2"]["best_classification"] == "Supportive" and rows["GENE2"]["moi"] is None


XML = """<?xml version="1.0"?>
<ClinVarVariationRelease>
<VariationArchive RecordType="classified" VariationID="11" DateCreated="2016-10-23">
  <ClassifiedRecord>
    <SimpleAllele>
      <GeneList>
        <Gene Symbol="GENE1" GeneID="1"/>
      </GeneList>
        <SequenceLocation Assembly="GRCh38" Chr="1" positionVCF="100" referenceAlleleVCF="CA" alternateAlleleVCF="C"/>
        <SequenceLocation Assembly="GRCh37" Chr="1" positionVCF="90" referenceAlleleVCF="CA" alternateAlleleVCF="C"/>
    </SimpleAllele>
    <RCVList>
          <GermlineClassification>
            <ReviewStatus>no assertion criteria provided</ReviewStatus>
            <Description>Benign</Description>
          </GermlineClassification>
    </RCVList>
    <Classifications>
      <GermlineClassification DateCreated="2016-10-23">
        <ReviewStatus>criteria provided, multiple submitters, no conflicts</ReviewStatus>
        <Description>Pathogenic/Likely pathogenic</Description>
      </GermlineClassification>
    </Classifications>
  </ClassifiedRecord>
</VariationArchive>
<VariationArchive RecordType="classified" VariationID="12" DateCreated="2020-01-01">
  <ClassifiedRecord>
    <SimpleAllele>
        <SequenceLocation Assembly="GRCh38" Chr="1" start="5" stop="900"/>
    </SimpleAllele>
    <Classifications>
      <GermlineClassification>
        <ReviewStatus>criteria provided, single submitter</ReviewStatus>
        <Description>Uncertain significance</Description>
      </GermlineClassification>
    </Classifications>
  </ClassifiedRecord>
</VariationArchive>
</ClinVarVariationRelease>
"""


def test_old_release_xml_reader(tmp_path):
    f = tmp_path / "ClinVarVCVRelease_2025-12.xml"
    f.write_text(XML)
    m = clinvar_xml.ingest(f, tmp_path / "b")
    assert (m["version"], m["rows"], m["skipped"]) == ("xml-2025-12", 1, 1)   # the record with no VCF position is skipped
    r = pq.read_table(tmp_path / "b/clinvar/xml-2025-12/data.parquet").to_pylist()[0]
    # the aggregate classification is read, not the per-condition one above it
    assert (r["chrom"], r["pos"], r["ref"], r["alt"]) == ("1", 100, "CA", "C")
    assert (r["clnsig"], r["stars"], r["gene"], r["date_created"]) == ("Pathogenic/Likely_pathogenic", 2, "GENE1", "2016-10-23")


def test_annotate_adds_consequence_then_joins_gene_sources(tmp_path):
    gm, g, row = build("+")
    b = tmp_path / "b"
    folder = b / "genemodels" / "toy"
    folder.mkdir(parents=True)
    pq.write_table(pa.Table.from_pylist([row], schema=GM_SCHEMA), folder / "data.parquet")
    write_manifest(folder, load_registry()["ensembl"], "toy", folder / "data.parquet", 1, {"key": "transcript"})
    d = tmp_path / "d.tsv"
    d.write_text(DOSAGE)
    genelevel.ingest_clingen_dosage(d, b)
    # a knowledge bundle in the same root must not be joined as if it were keyed by variant
    import json
    from varanno.ingest import civic
    cj = tmp_path / "civic.jsonl"
    cj.write_text(json.dumps({"name": "EID1", "status": "ACCEPTED", "evidenceType": "PREDICTIVE", "evidenceLevel": "A",
                              "molecularProfile": {"name": "GENE1 Mutation"}}) + "\n")
    civic.ingest(cj, b, "test")
    i, base, _ = _make_stop(row["cds_seq"], 3, 10)
    p = gpos(row, i)
    vcf = tmp_path / "in.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   f"1\t{p}\t.\t{g[p - 1]}\t{base}\t.\t.\t.\n1\t10\t.\t{g[9]}\t{'A' if g[9] != 'A' else 'C'}\t.\t.\t.\n")
    out = tmp_path / "out.parquet"
    run = annotate(vcf, b, out)
    assert run["variants"] == 2
    assert not any(c.startswith("civic_") for c in pq.read_table(out).column_names)
    rows = duckdb.sql(f"SELECT * FROM read_parquet('{out}') ORDER BY pos DESC").fetchall()
    cols = [c[0] for c in duckdb.sql(f"DESCRIBE SELECT * FROM read_parquet('{out}')").fetchall()]
    hit, miss = dict(zip(cols, rows[0])), dict(zip(cols, rows[1]))
    assert (hit["csq_gene"], hit["csq_consequence"], hit["csq_nmd"], hit["clingen_hi_score"]) == ("GENE1", "stop_gained", "predicted", 3)
    assert (miss["csq_gene"], miss["csq_consequence"], miss["clingen_hi_score"]) == ("GENE1", "upstream", 3)  # just before the transcript: named for the gene, nothing predicted

    from varanno.germline.run import classify_file
    s = classify_file(out, tmp_path / "cls.parquet")
    got = dict(duckdb.sql(f"SELECT csq_consequence, germline_codes FROM read_parquet('{tmp_path / 'cls.parquet'}')").fetchall())
    assert got["stop_gained"] == "PVS1(+8)" and s["variants"] == 2
