"""HTTP for the evidence sources: cache, polite pacing, retries, audit trail.

Every answer is kept on disk with the time it was fetched, so a report can
say exactly when each source was asked, a run can be repeated offline, and
the public services are not asked the same question twice in a day.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

USER_AGENT = "varanno-evidence/0.1"
# seconds between two requests to the same host
PACE = {"www.ebi.ac.uk": 0.15, "clinicaltrials.gov": 0.35, "api.fda.gov": 0.6, "eutils.ncbi.nlm.nih.gov": 0.4}
DAY = 86400.0


class FetchError(RuntimeError):
    """A request failed. `blocked` is True when the network policy refused it:
    that is never retried and never worked around."""

    def __init__(self, url: str, reason: str, blocked: bool = False, status: int | None = None):
        super().__init__(f"{reason}: {url}")
        self.url, self.reason, self.blocked, self.status = url, reason, blocked, status


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _http(url: str, timeout: float = 60.0) -> tuple[int, bytes]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json, application/xml;q=0.9"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read()
    except urllib.error.HTTPError as e:
        return e.code, e.read()


class Fetcher:
    """get(url, params) -> (body text, record). The record is the audit entry:
    url, retrieved_at, from_cache. `transport(url) -> (status, bytes)` can be
    replaced in tests. offline=True answers from the cache only."""

    def __init__(self, cache_dir: str | Path | None = None, max_age: float = DAY, offline: bool = False,
                 transport: Callable[[str], tuple[int, bytes]] | None = None, retries: int = 4, sleep=time.sleep):
        self.cache_dir = Path(cache_dir) if cache_dir else None
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.max_age, self.offline, self.retries = max_age, offline, retries
        self.transport, self.sleep = transport or _http, sleep
        self._last: dict[str, float] = {}
        self.log: list[dict] = []          # one entry per distinct request, in order

    @staticmethod
    def url(base: str, params: dict | None = None) -> str:
        if not params:
            return base
        q = urllib.parse.urlencode([(k, v) for k, v in params.items() if v is not None], quote_via=urllib.parse.quote)
        return f"{base}?{q}"

    def _cache_file(self, url: str) -> Path | None:
        return self.cache_dir / (hashlib.sha256(url.encode()).hexdigest()[:32] + ".json") if self.cache_dir else None

    def get(self, base: str, params: dict | None = None, source: str = "", missing_ok: bool = False) -> tuple[str | None, dict]:
        """missing_ok: a 404 is an answer ("no such record"), returned as None."""
        url = self.url(base, params)
        rec = {"source": source, "url": _public(url), "retrieved_at": None, "from_cache": False}
        f = self._cache_file(url)
        if f and f.exists():
            c = json.loads(f.read_text())
            age = time.time() - c["t"]
            if self.offline or age <= self.max_age:
                rec.update(retrieved_at=c["retrieved_at"], from_cache=True)
                self.log.append(rec)
                return c["body"], rec
        if self.offline:
            raise FetchError(_public(url), "offline and not in the cache")
        host = urllib.parse.urlsplit(url).netloc
        wait = 1.0
        for attempt in range(self.retries + 1):
            gap = PACE.get(host, 0.3) - (time.monotonic() - self._last.get(host, 0.0))
            if gap > 0:
                self.sleep(gap)
            try:
                status, raw = self.transport(url)
            except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
                status, raw = 0, str(e).encode()
            self._last[host] = time.monotonic()
            body = raw.decode("utf-8", "replace")
            if status == 200:
                rec["retrieved_at"] = _now()
                if f:
                    f.write_text(json.dumps({"url": _public(url), "t": time.time(), "retrieved_at": rec["retrieved_at"], "body": body}))
                self.log.append(rec)
                return body, rec
            if status == 404:
                # openFDA answers 404 for "no matches"; other services for "no such record"
                if missing_ok or host == "api.fda.gov":
                    rec["retrieved_at"] = _now()
                    self.log.append(rec)
                    return None, rec
                raise FetchError(_public(url), "not found", status=404)
            if status in (403, 407) and ("request blocked" in body or "agent-proxy" in body or status == 407):
                raise FetchError(_public(url), "refused by the network policy of this environment", blocked=True, status=status)
            if status in (0, 429, 500, 502, 503, 504) and attempt < self.retries:
                self.sleep(wait)
                wait = min(wait * 2.5, 30.0)
                continue
            raise FetchError(_public(url), f"HTTP {status}" if status else f"network error ({body[:120]})", status=status or None)
        raise FetchError(_public(url), "no answer")

    def get_json(self, base: str, params: dict | None = None, source: str = "", missing_ok: bool = False) -> tuple[dict | None, dict]:
        body, rec = self.get(base, params, source, missing_ok)
        return (json.loads(body) if body is not None else None), rec


def _public(url: str) -> str:
    """The request as recorded in reports: API keys removed."""
    parts = urllib.parse.urlsplit(url)
    q = [(k, v) for k, v in urllib.parse.parse_qsl(parts.query, keep_blank_values=True) if k.lower() not in ("api_key", "apikey", "email")]
    return urllib.parse.urlunsplit(parts._replace(query=urllib.parse.urlencode(q, quote_via=urllib.parse.quote)))


def api_key(name: str) -> str | None:
    """Optional operator keys from the environment (OPENFDA_API_KEY, NCBI_API_KEY)."""
    return os.environ.get(name) or None
