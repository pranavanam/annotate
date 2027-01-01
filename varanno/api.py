"""HTTP API over the same steps as the command line.

    VARANNO_BUNDLES=/bundles VARANNO_DATA=/data VARANNO_API_KEY=... uvicorn varanno.api:app

POST /runs            body: the VCF (plain or gzip); settings as query parameters
GET  /runs/{id}       the run's summary
GET  /runs/{id}/report        the report page (query: secondary_findings=true)
GET  /runs/{id}/report.json   the same content as data
GET  /runs/{id}/result        the classified table (Parquet)
POST /reanalyse       rerun every stored run whose sources have moved (query: check_only=true)
GET  /runs/{id}/changes       what each re-analysis changed
GET  /health          version and the source bundles in use

Every request except /health needs the header X-API-Key. The service refuses
to start without VARANNO_API_KEY, because what it stores is patient data.
Run it behind TLS; it does no transport security of its own.
"""
from __future__ import annotations

import hmac
import json
import os
import re
import uuid
from pathlib import Path

from fastapi import Depends, FastAPI, Header, HTTPException, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse

from . import __version__
from .bundle import find_bundles

MAX_BODY = int(os.environ.get("VARANNO_MAX_UPLOAD_MB", "200")) * 1024 * 1024


def create_app(bundles: str | None = None, data: str | None = None, api_key: str | None = None) -> FastAPI:
    bundles = bundles or os.environ.get("VARANNO_BUNDLES", "bundles")
    data_dir = Path(data or os.environ.get("VARANNO_DATA", "runs"))
    key = api_key or os.environ.get("VARANNO_API_KEY")
    if not key or len(key) < 16:
        raise RuntimeError("set VARANNO_API_KEY to a secret of at least 16 characters before starting the service")
    data_dir.mkdir(parents=True, exist_ok=True)
    app = FastAPI(title="varanno", version=__version__)

    def authed(x_api_key: str | None = Header(default=None)):
        if not x_api_key or not hmac.compare_digest(x_api_key, key):
            raise HTTPException(401, "missing or wrong X-API-Key")

    def folder(run_id: str) -> Path:
        if not re.fullmatch(r"[0-9a-f]{32}", run_id) or not (data_dir / run_id / "summary.json").exists():
            raise HTTPException(404, "no such run")
        return data_dir / run_id

    @app.get("/health")
    def health():
        return {"varanno": __version__, "sources": [{k: b.get(k) for k in ("source", "version", "commercial_use")} for b in find_bundles(bundles)]}

    @app.post("/runs", dependencies=[Depends(authed)])
    async def new_run(request: Request, sample: str | None = None, tumour: str | None = None, normal: str | None = None,
                      ancestry: str | None = None, tumour_type: str | None = None, profile: str = "commercial",
                      purity: float | None = None, ploidy: float = 2.0):
        from .pipeline import run
        body = bytearray()
        async for chunk in request.stream():
            body += chunk
            if len(body) > MAX_BODY:
                raise HTTPException(413, f"the file is over {MAX_BODY // (1024 * 1024)} MB")
        if not body:
            raise HTTPException(400, "send the VCF as the request body")
        run_id = uuid.uuid4().hex
        d = data_dir / run_id
        d.mkdir()
        vcf = d / ("input.vcf.gz" if body[:2] == b"\x1f\x8b" else "input.vcf")
        vcf.write_bytes(body)
        try:
            summary = run(vcf, d / "result.parquet", bundles, sample, tumour, normal, ancestry, tumour_type, profile, purity=purity, ploidy=ploidy)
        except Exception as e:
            # whatever went wrong, the upload is patient data and is not left behind in a folder no request can reach
            for f in d.iterdir():
                f.unlink()
            d.rmdir()
            if isinstance(e, (ValueError, KeyError)):
                raise HTTPException(400, str(e))
            raise
        (d / "summary.json").write_text(json.dumps(summary, indent=2))
        return JSONResponse({"id": run_id, "summary": summary}, status_code=201)

    @app.post("/reanalyse", dependencies=[Depends(authed)])
    def reanalyse_all(check_only: bool = False):
        """Rerun every stored run whose sources have moved (call it from a nightly job after new bundles are in place)."""
        from .compare import sweep
        return sweep(data_dir, bundles, rerun=not check_only)

    @app.get("/runs/{run_id}/changes", dependencies=[Depends(authed)])
    def changes(run_id: str):
        log = folder(run_id) / "changes.json"
        return json.loads(log.read_text()) if log.exists() else []

    @app.get("/runs/{run_id}", dependencies=[Depends(authed)])
    def summary(run_id: str):
        return json.loads((folder(run_id) / "summary.json").read_text())

    @app.get("/runs/{run_id}/result", dependencies=[Depends(authed)])
    def result(run_id: str):
        return FileResponse(folder(run_id) / "result.parquet", media_type="application/vnd.apache.parquet", filename=f"{run_id}.parquet")

    def _report(run_id: str, secondary_findings: bool, patient_id: str | None):
        from .report import build
        return build(folder(run_id) / "result.parquet", patient_id=patient_id, secondary_findings=secondary_findings)

    @app.get("/runs/{run_id}/report", response_class=HTMLResponse, dependencies=[Depends(authed)])
    def report(run_id: str, secondary_findings: bool = False, patient_id: str | None = None):
        from .report import to_html
        return to_html(_report(run_id, secondary_findings, patient_id))

    @app.get("/runs/{run_id}/report.json", dependencies=[Depends(authed)])
    def report_json(run_id: str, secondary_findings: bool = False, patient_id: str | None = None):
        return _report(run_id, secondary_findings, patient_id)

    return app


def __getattr__(name: str):            # `uvicorn varanno.api:app` builds the app from the environment on first use
    if name == "app":
        return create_app()
    raise AttributeError(name)
