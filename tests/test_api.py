"""HTTP API: key check, a run end to end on a tiny bundle-less setup, and the report routes."""
import pytest

fastapi = pytest.importorskip("fastapi")
pytest.importorskip("httpx")
from fastapi.testclient import TestClient

from varanno.api import create_app

KEY = "k" * 24
VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t1000\t.\tA\tG\t.\t.\t.\tGT:DP\t0/1:40\n"


@pytest.fixture
def client(tmp_path):
    (tmp_path / "bundles").mkdir()
    return TestClient(create_app(str(tmp_path / "bundles"), str(tmp_path / "runs"), KEY))


def test_the_service_will_not_start_without_a_key(tmp_path, monkeypatch):
    monkeypatch.delenv("VARANNO_API_KEY", raising=False)
    with pytest.raises(RuntimeError):
        create_app(str(tmp_path), str(tmp_path / "runs"))
    with pytest.raises(RuntimeError):
        create_app(str(tmp_path), str(tmp_path / "runs"), "short")


def test_health_is_open_and_everything_else_needs_the_key(client):
    assert client.get("/health").status_code == 200
    assert client.post("/runs", content=VCF).status_code == 401
    assert client.post("/runs", content=VCF, headers={"X-API-Key": "wrong" * 5}).status_code == 401
    assert client.get("/runs/" + "0" * 32, headers={"X-API-Key": KEY}).status_code == 404
    assert client.get("/runs/..%2F..%2Fetc", headers={"X-API-Key": KEY}).status_code == 404


def test_a_run_and_its_report(client):
    h = {"X-API-Key": KEY}
    r = client.post("/runs", content=VCF, headers=h, params={"ancestry": "sas"})
    assert r.status_code == 201, r.text
    run_id = r.json()["id"]
    assert r.json()["summary"]["mode"] == "germline"
    assert client.get(f"/runs/{run_id}", headers=h).json()["samples"] == {"sample": "S1"}
    page = client.get(f"/runs/{run_id}/report", headers=h, params={"patient_id": "P-1"})
    assert page.status_code == 200 and "Germline variant report" in page.text and "P-1" in page.text
    data = client.get(f"/runs/{run_id}/report.json", headers=h, params={"secondary_findings": "true"}).json()
    assert data["variants_analysed"] == 1 and data["secondary_findings"]["list_version"] == "3.3"
    assert client.get(f"/runs/{run_id}/result", headers=h).content[:4] == b"PAR1"


def test_bad_requests_are_refused_and_leave_nothing_behind(client, tmp_path):
    h = {"X-API-Key": KEY}
    assert client.post("/runs", content=b"", headers=h).status_code == 400
    two = VCF.replace("\tS1\n", "\tS1\tS2\n").replace("0/1:40\n", "0/1:40\t0/0:30\n")
    r = client.post("/runs", content=two, headers=h)
    assert r.status_code == 400 and "several samples" in r.json()["detail"]
    assert list((tmp_path / "runs").iterdir()) == []
