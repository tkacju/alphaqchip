"""Live reachability checks for the external databases (``alphaqchip db check``).

Every check sends one or two small requests that bypass the cache, so "ok"
means the service answered just now. Failures are reported, never raised, so
one outage does not hide the state of the other services.
"""

from __future__ import annotations

import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import partial
from typing import Literal

from alphaqchip.databases.http import HttpClient, NetworkError
from alphaqchip.databases.materials_project import (
    API_KEY_ENV,
    MaterialsProjectClient,
    legacy_material_id,
)
from alphaqchip.databases.optimade import KNOWN_PROVIDERS, REGISTRY_URL, OptimadeClient
from alphaqchip.databases.pubchem import PubChemClient

Status = Literal["ok", "failed", "skipped"]


@dataclass(frozen=True)
class ServiceCheck:
    service: str
    name: str
    status: Status
    detail: str
    seconds: float


class _SkippedError(Exception):
    pass


def _http(timeout: float) -> HttpClient:
    return HttpClient(cache=None, timeout=timeout, retries=1)


def _failure_text(exc: Exception) -> str:
    text = " ".join(str(exc).split())
    if isinstance(exc, NetworkError):  # drop "GET <long URL> failed:/returned"
        for marker in (" failed: ", " returned "):
            if marker in text:
                text = text.split(marker, 1)[1]
                break
    return text if len(text) <= 100 else f"{text[:97]}..."


def _timed(service: str, name: str, probe: Callable[[], str]) -> ServiceCheck:
    start = time.monotonic()
    try:
        detail = probe()
    except _SkippedError as exc:
        return ServiceCheck(service, name, "skipped", str(exc), time.monotonic() - start)
    except Exception as exc:  # reported, not raised: one outage must not hide the others
        return ServiceCheck(service, name, "failed", _failure_text(exc), time.monotonic() - start)
    return ServiceCheck(service, name, "ok", detail, time.monotonic() - start)


def check_optimade(
    provider: str, *, http: HttpClient | None = None, timeout: float = 15.0
) -> ServiceCheck:
    """``/v1/info`` plus a one-result structure query that must return an entry.

    The query is the provider's ``check_filter`` (silicon compounds, present in
    every general database); an empty answer counts as a failure.
    """
    client = OptimadeClient(provider, http=http or _http(timeout))
    query = client.info_record.check_filter if client.info_record else 'elements HAS "Si"'

    def probe() -> str:
        info = client.info()
        version = (info.get("meta") or {}).get("api_version") or "?"
        found = client.structures(
            query,
            response_fields=("chemical_formula_reduced",),
            page_limit=1,
            max_results=1,
            refresh=True,
        )
        if not found:
            raise LookupError(f"answered, but {query} returned no entries")
        return f"OPTIMADE {version}; query ok, e.g. {found[0][0].id} ({found[0][0].formula})"

    return _timed(f"optimade:{provider}", client.database_name, probe)


def check_registry(*, http: HttpClient | None = None, timeout: float = 15.0) -> ServiceCheck:
    def probe() -> str:
        data = (http or _http(timeout)).get(REGISTRY_URL, refresh=True).json().get("data", [])
        return f"{len(data)} providers listed"

    return _timed("optimade-registry", "OPTIMADE provider registry", probe)


def check_materials_project_api(
    *, http: HttpClient | None = None, timeout: float = 15.0
) -> ServiceCheck:
    def probe() -> str:
        client = MaterialsProjectClient(http=http or _http(timeout))
        if not client.has_key:
            raise _SkippedError(f"{API_KEY_ENV} not set (OPTIMADE needs no key)")
        docs = client.summary(["mp-149"], fields=("material_id", "formula_pretty"), refresh=True)
        if not docs:
            raise LookupError("key accepted, but no document for mp-149")
        doc = docs[0][0]
        material_id = str(doc.get("material_id"))
        legacy = legacy_material_id(material_id)
        same = f" = {legacy}" if legacy else ""
        return f"key accepted; mp-149 returned as {material_id}{same} ({doc.get('formula_pretty')})"

    return _timed("mp-api", "Materials Project API (key)", probe)


def check_pubchem(*, http: HttpClient | None = None, timeout: float = 15.0) -> ServiceCheck:
    def probe() -> str:
        compound, _ = PubChemClient(http=http or _http(timeout)).compound("water", refresh=True)
        return f"query ok, e.g. water = CID {compound.cid} ({compound.formula})"

    return _timed("pubchem", "PubChem", probe)


def check_all(
    providers: Sequence[str] | None = None, *, timeout: float = 15.0, workers: int = 8
) -> list[ServiceCheck]:
    """Registry, every OPTIMADE provider (default: all known), MP API and PubChem."""
    probes: list[Callable[[], ServiceCheck]] = [partial(check_registry, timeout=timeout)]
    probes += [partial(check_optimade, p, timeout=timeout) for p in providers or KNOWN_PROVIDERS]
    probes += [
        partial(check_materials_project_api, timeout=timeout),
        partial(check_pubchem, timeout=timeout),
    ]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(lambda probe: probe(), probes))
