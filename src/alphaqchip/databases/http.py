"""Minimal HTTP layer with an on-disk response cache and an offline mode.

* stdlib only (``urllib``); a pluggable :class:`Transport` keeps tests offline
* cache key = URL + query parameters; request headers (API keys) are never
  part of the key and never written to disk
* ``ALPHAQCHIP_OFFLINE=1``: cache only, a miss raises :class:`OfflineCacheMissError`
  (fetch on a login node first, then run jobs on compute nodes)
* retries with exponential back-off on 429 / 5xx / connection errors
* header values with line breaks or other control characters are refused
  before sending, and credential headers never appear in error messages
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Protocol

from alphaqchip import __version__
from alphaqchip.core.redaction import redact, secret_items
from alphaqchip.hpc.paths import ProjectPaths

OFFLINE_ENV = "ALPHAQCHIP_OFFLINE"
CACHE_ENV = "ALPHAQCHIP_DB_CACHE"
USER_AGENT = f"alphaqchip/{__version__} (research software; python-urllib)"
RETRY_STATUSES = frozenset({429, 500, 502, 503, 504})
_CONTROL_CHARACTER = re.compile(r"[\x00-\x1f\x7f]")


class NetworkError(RuntimeError):
    """A request failed (after retries) or returned an error status."""

    def __init__(self, message: str, status: int | None = None) -> None:
        super().__init__(message)
        self.status = status


class OfflineCacheMissError(NetworkError):
    """Offline mode is on and the response is not cached."""


@dataclass(frozen=True)
class HttpResponse:
    url: str
    status: int
    content_type: str
    body: bytes
    retrieved_at: datetime
    from_cache: bool = False

    def text(self) -> str:
        return self.body.decode("utf-8", errors="replace")

    def json(self) -> Any:
        return json.loads(self.body)


class Transport(Protocol):
    def get(
        self, url: str, headers: Mapping[str, str], timeout: float
    ) -> tuple[int, str, bytes]: ...


def ssl_context() -> ssl.SSLContext:
    """Verified TLS context: ``SSL_CERT_FILE`` if set, else the certifi bundle.

    Some Python builds (e.g. python.org installers on macOS) ship without access
    to the system CA store. Verification is never disabled.
    """
    cafile = os.environ.get("SSL_CERT_FILE")
    if cafile:
        return ssl.create_default_context(cafile=cafile)
    try:
        import certifi
    except ImportError:
        return ssl.create_default_context()
    return ssl.create_default_context(cafile=certifi.where())


class UrllibTransport:
    def get(self, url: str, headers: Mapping[str, str], timeout: float) -> tuple[int, str, bytes]:
        request = urllib.request.Request(url, headers=dict(headers), method="GET")
        try:
            with urllib.request.urlopen(
                request, timeout=timeout, context=ssl_context()
            ) as response:
                return response.status, response.headers.get("Content-Type", ""), response.read()
        except urllib.error.HTTPError as exc:
            return exc.code, exc.headers.get("Content-Type", "") if exc.headers else "", exc.read()


def check_header_values(headers: Mapping[str, str]) -> None:
    """Refuse header values with line breaks or other control characters.

    ``http.client`` would reject them with a ValueError that quotes the value,
    which for an API key means printing the credential.
    """
    for name, value in headers.items():
        if _CONTROL_CHARACTER.search(value):
            raise NetworkError(
                f"request header {name!r} contains a line break or another control "
                "character (value not shown)"
            )


def offline() -> bool:
    return os.environ.get(OFFLINE_ENV, "").strip().lower() in {"1", "true", "yes"}


def build_url(url: str, params: Mapping[str, Any] | None = None) -> str:
    if not params:
        return url
    clean = {k: v for k, v in params.items() if v is not None}
    return f"{url}?{urllib.parse.urlencode(clean, safe=',')}"


class ResponseCache:
    """JSON files keyed by the SHA-256 of the full request URL (headers excluded)."""

    def __init__(self, root: str | Path | None = None) -> None:
        if root is None:
            env = os.environ.get(CACHE_ENV)
            root = (
                Path(env) if env else ProjectPaths.from_environment().data / "cache" / "databases"
            )
        self.root = Path(root)

    def _path(self, url: str) -> Path:
        key = hashlib.sha256(url.encode()).hexdigest()
        return self.root / key[:2] / f"{key}.json"

    def get(self, url: str) -> HttpResponse | None:
        path = self._path(url)
        if not path.is_file():
            return None
        data = json.loads(path.read_text())
        return HttpResponse(
            url=data["url"],
            status=int(data["status"]),
            content_type=data.get("content_type", ""),
            body=data["body"].encode("utf-8"),
            retrieved_at=datetime.fromisoformat(data["retrieved_at"]),
            from_cache=True,
        )

    def put(self, response: HttpResponse) -> Path:
        path = self._path(response.url)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(
            json.dumps(
                {
                    "url": response.url,
                    "status": response.status,
                    "content_type": response.content_type,
                    "retrieved_at": response.retrieved_at.isoformat(),
                    "body": response.text(),
                }
            )
        )
        os.replace(tmp, path)
        return path


@dataclass
class HttpClient:
    """GET with cache, offline mode and retries. ``transport`` is injectable for tests."""

    cache: ResponseCache | None = None
    transport: Transport | None = None
    timeout: float = 30.0
    retries: int = 3
    backoff_s: float = 1.0
    min_interval_s: float = 0.0  # polite rate limiting (e.g. PubChem asks for <= 5 req/s)
    _last_request: float = 0.0

    def get(
        self,
        url: str,
        params: Mapping[str, Any] | None = None,
        *,
        headers: Mapping[str, str] | None = None,
        refresh: bool = False,
        cache_errors: bool = False,
    ) -> HttpResponse:
        full = build_url(url, params)
        if self.cache is not None and not refresh:
            cached = self.cache.get(full)
            if cached is not None:
                return cached
        if offline():
            raise OfflineCacheMissError(
                f"offline mode ({OFFLINE_ENV}=1) and no cached response for {full}; "
                "run the same command once with network access to populate the cache"
            )
        transport = self.transport or UrllibTransport()
        supplied = dict(headers or {})
        check_header_values(supplied)
        request_headers = {"User-Agent": USER_AGENT, "Accept": "application/json", **supplied}
        sensitive = secret_items(supplied)
        last_error: str = ""
        for attempt in range(self.retries + 1):
            wait = self.min_interval_s - (time.monotonic() - self._last_request)
            if wait > 0:
                time.sleep(wait)
            self._last_request = time.monotonic()
            try:
                status, content_type, body = transport.get(full, request_headers, self.timeout)
            except ValueError as exc:
                # e.g. http.client's "Invalid header value b'...'": not chained, because the
                # original exception quotes the header value
                raise NetworkError(
                    f"GET {full} was not sent: {type(exc).__name__}: {redact(str(exc), sensitive)}"
                ) from None
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                status, content_type, body = 0, "", b""
                last_error = redact(f"{type(exc).__name__}: {exc}", sensitive)
            if status in RETRY_STATUSES or status == 0:
                last_error = last_error or f"HTTP {status}"
                if attempt < self.retries:
                    time.sleep(self.backoff_s * 2**attempt)
                    continue
                raise NetworkError(f"GET {full} failed: {last_error}", status or None)
            response = HttpResponse(full, status, content_type, body, datetime.now(UTC))
            if status >= 400:
                if cache_errors and self.cache is not None and status == 404:
                    self.cache.put(response)
                detail = redact(response.text(), sensitive)[:200]
                raise NetworkError(f"GET {full} returned HTTP {status}: {detail}", status)
            if self.cache is not None:
                self.cache.put(response)
            return response
        raise NetworkError(f"GET {full} failed: {last_error}")
