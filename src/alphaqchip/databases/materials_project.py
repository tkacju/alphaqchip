"""Materials Project native API (needs a free API key in ``MP_API_KEY``).

Used for properties OPTIMADE does not carry: band gap, formation energy,
energy above hull, density, symmetry. The endpoint path
``/materials/summary/`` was confirmed to exist on 2026-10-04 (HTTP 401 without
a key); field names follow the MP API documentation. Run
``alphaqchip db mp-summary mp-149`` once with a key to confirm them.

The key travels only in the ``X-API-KEY`` request header: it is never logged,
never part of a cache key and never written to disk.

Band gaps from semi-local DFT are systematically too small; they are labelled
with the functional and should be used as descriptors, not as truth.
"""

from __future__ import annotations

import os
from collections.abc import Sequence
from typing import Any

from alphaqchip.databases.http import HttpClient, ResponseCache
from alphaqchip.databases.records import DatabaseRecord

API_KEY_ENV = "MP_API_KEY"
BASE_URL = "https://api.materialsproject.org"
DEFAULT_SUMMARY_FIELDS = (
    "material_id",
    "formula_pretty",
    "nsites",
    "volume",
    "density",
    "band_gap",
    "is_gap_direct",
    "energy_above_hull",
    "formation_energy_per_atom",
    "is_stable",
    "theoretical",
    "symmetry",
    "last_updated",
)


class MissingAPIKeyError(RuntimeError):
    pass


class MaterialsProjectClient:
    def __init__(self, api_key: str | None = None, *, http: HttpClient | None = None) -> None:
        self._api_key = api_key if api_key is not None else os.environ.get(API_KEY_ENV)
        self.http = http or HttpClient(cache=ResponseCache())

    @property
    def has_key(self) -> bool:
        return bool(self._api_key)

    def summary(
        self,
        material_ids: Sequence[str],
        *,
        fields: Sequence[str] = DEFAULT_SUMMARY_FIELDS,
        refresh: bool = False,
    ) -> list[tuple[dict[str, Any], DatabaseRecord]]:
        response = self.http.get(
            f"{BASE_URL}/materials/summary/",
            {"material_ids": ",".join(material_ids), "_fields": ",".join(fields)},
            headers=self._headers(),
            refresh=refresh,
        )
        out = []
        for doc in response.json().get("data", []):
            record = DatabaseRecord(
                provider="mp-api",
                database="Materials Project",
                entry_id=str(doc.get("material_id")),
                url=response.url,
                retrieved_at=response.retrieved_at,
                from_cache=response.from_cache,
                level_of_theory="DFT (Materials Project summary; functional per property)",
                entry_last_modified=str(doc.get("last_updated"))
                if doc.get("last_updated")
                else None,
                licence="Materials Project terms of use (verify; commonly CC BY 4.0)",
                payload=doc,
            )
            out.append((doc, record))
        return out

    def _headers(self) -> dict[str, str]:
        if not self._api_key:
            raise MissingAPIKeyError(
                f"set {API_KEY_ENV} (free key: https://materialsproject.org/api). Structures are "
                "available without a key through OPTIMADE: alphaqchip db structure mp:<id>"
            )
        return {"X-API-KEY": self._api_key}
