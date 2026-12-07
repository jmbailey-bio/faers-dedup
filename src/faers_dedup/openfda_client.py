"""Fail-fast OpenFDA Drug Event API client with strict NOT_FOUND vs error semantics."""

from __future__ import annotations

import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any


class OpenFDAClient:
    """Polite, fail-fast OpenFDA client supporting optional api.data.gov keys."""

    BASE_URL = "https://api.fda.gov/drug/event.json"

    def __init__(
        self,
        api_key: str | None = None,
        min_interval_s: float = 0.28,
        timeout: int = 30,
        retries: int = 3,
    ) -> None:
        self.api_key = (api_key or os.environ.get("OPENFDA_API_KEY") or "").strip()
        self.min_interval_s = 0.14 if self.api_key else min_interval_s
        self.timeout = timeout
        self.retries = retries
        self._last_ts = 0.0

    def _sleep_if_needed(self) -> None:
        dt = time.time() - self._last_ts
        if dt < self.min_interval_s:
            time.sleep(self.min_interval_s - dt)
        self._last_ts = time.time()

    def query(self, search: str = "", limit: int = 1, skip: int = 0) -> dict[str, Any]:
        params = [f"limit={int(limit)}"]
        if skip > 0:
            params.append(f"skip={int(skip)}")
        if search:
            encoded = "+".join(urllib.parse.quote(part, safe=':"') for part in search.split("+"))
            params.insert(0, f"search={encoded}")
        if self.api_key:
            params.append(f"api_key={urllib.parse.quote(self.api_key)}")
        url = f"{self.BASE_URL}?{'&'.join(params)}"

        last_err: Exception | None = None
        for attempt in range(self.retries + 1):
            self._sleep_if_needed()
            req = urllib.request.Request(url, headers={"User-Agent": "faers-dedup/0.1.0"})
            try:
                with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                    payload = json.loads(resp.read().decode("utf-8"))
                    if "error" in payload:
                        raise RuntimeError(f"OpenFDA API error payload: {payload['error']}")
                    if not isinstance(payload.get("meta"), dict):
                        raise RuntimeError("OpenFDA response missing required 'meta' block")
                    return payload
            except urllib.error.HTTPError as exc:
                body = exc.read().decode("utf-8", errors="replace")
                if exc.code == 404:
                    try:
                        parsed = json.loads(body)
                        err = parsed.get("error", {})
                        if str(err.get("code", "")).upper() == "NOT_FOUND" and "no matches found" in str(err.get("message", "")).lower():
                            return {"meta": {"results": {"total": 0}}, "results": [], "_not_found": True}
                    except Exception:
                        pass
                    raise RuntimeError(f"OpenFDA HTTP 404 (non-empty error): {body[:240]}") from exc
                if exc.code in {429, 500, 502, 503, 504} and attempt < self.retries:
                    time.sleep(min(2.0 ** attempt, 15.0))
                    last_err = exc
                    continue
                raise RuntimeError(f"OpenFDA HTTP {exc.code}: {body[:240]}") from exc
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                if attempt < self.retries:
                    time.sleep(min(1.5 ** attempt, 10.0))
                    last_err = exc
                    continue
                raise RuntimeError(f"OpenFDA network failure: {exc}") from exc
        raise RuntimeError(f"OpenFDA exhausted retries: {last_err}")
