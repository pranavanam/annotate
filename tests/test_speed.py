"""Large-input paths: consequences shared between processes, batched rows, and the PubMed id on curated evidence."""
import json

import pyarrow as pa
import pyarrow.parquet as pq

from varanno.bundle import rows_of
from varanno.consequence import translate, translate_changed
from varanno.ingest.civic import ingest


def test_rows_of_yields_every_row_in_order():
    t = pa.table({"a": list(range(45))})
    assert [r["a"] for r in rows_of(t, batch=10)] == list(range(45))


def test_translate_changed_matches_a_full_translation():
    import random
    rnd = random.Random(7)
    for _ in range(300):
        seq = "ATG" + "".join(rnd.choice("ACGT") for _ in range(rnd.choice([90, 300, 900])))
        at = rnd.randrange(3, len(seq) - 4)
        dele = rnd.choice([0, 1, 1, 2, 3, 6])
        ins = "".join(rnd.choice("ACGT") for _ in range(rnd.choice([0, 1, 1, 2, 3])))
        if not dele and not ins:
            continue
        mut = seq[:at] + ins + seq[at + dele:]
        assert translate_changed(seq, mut, at, dele, len(ins)) == translate(mut)


def test_workers_only_for_large_inputs(monkeypatch):
    from varanno import annotate as A
    monkeypatch.delenv("VARANNO_WORKERS", raising=False)
    assert A._workers(1000) == 1
    assert A._workers(5_000_000) >= 1
    monkeypatch.setenv("VARANNO_WORKERS", "3")
    assert A._workers(1000) == 3


def test_civic_ingest_keeps_the_pubmed_id(tmp_path):
    base = {"status": "ACCEPTED", "evidenceLevel": "A", "evidenceType": "PREDICTIVE", "evidenceDirection": "SUPPORTS",
            "significance": "SENSITIVITYRESPONSE", "evidenceRating": 5, "variantOrigin": "SOMATIC",
            "disease": {"name": "Melanoma", "doid": "1909"}, "therapies": [{"name": "Vemurafenib"}],
            "molecularProfile": {"name": "BRAF V600E"}}
    recs = [dict(base, id=1, name="EID1", link="https://civicdb.org/evidence/1",
                 source={"sourceType": "PUBMED", "citationId": "22081665", "citation": "A et al., 2011"}),
            dict(base, id=2, name="EID2", link="https://civicdb.org/evidence/2",
                 source={"sourceType": "ASCO", "citationId": "9999", "citation": "B et al., 2012"})]
    f = tmp_path / "c.jsonl"
    f.write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    ingest([f], tmp_path / "b", "test")
    t = pq.read_table(tmp_path / "b" / "civic" / "test" / "data.parquet").to_pylist()
    assert {r["record"]: r["pmid"] for r in t} == {"EID1": "22081665", "EID2": None}
