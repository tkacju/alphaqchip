"""Materials Project native API (needs a free API key in ``MP_API_KEY``).

Used for properties OPTIMADE does not carry: band gap, formation energy,
energy above hull, density, symmetry. The endpoint path
``/materials/summary/`` and all :data:`DEFAULT_SUMMARY_FIELDS` were confirmed
with a key on 2026-10-04 (mp-149). The API returns the new alphabetical IDs
(``mp-149`` comes back as ``mp-aaaaaaft``); OPTIMADE still uses ``mp-149``.
Values are unitless in the JSON: volume Å³, density g/cm³, band gap eV,
formation energy and energy above hull eV/atom.

The key travels only in the ``X-API-KEY`` request header: it is never logged,
never part of a cache key and never written to disk. Surrounding whitespace (a
line break pasted along with the key) is stripped; a key with inner whitespace
or non-ASCII characters is refused without being shown.

Band gaps from semi-local DFT are systematically too small; they are labelled
with the functional and should be used as descriptors, not as truth.
"""

from __future__ import annotations

import os
import re
from collections.abc import Sequence
from typing import Any

from alphaqchip.databases.http import HttpClient, NetworkError, ResponseCache
from alphaqchip.databases.records import DatabaseRecord

API_KEY_ENV = "MP_API_KEY"
BASE_URL = "https://api.materialsproject.org"
KEY_PAGE = "https://materialsproject.org/api"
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


_KEY_CHARACTERS = re.compile(r"[!-~]+")  # printable ASCII, no whitespace


class APIKeyError(RuntimeError):
    """No usable API key; messages never contain the key."""


class MissingAPIKeyError(APIKeyError):
    pass


class MalformedAPIKeyError(APIKeyError):
    pass


class RejectedAPIKeyError(APIKeyError):
    pass


class MaterialsProjectClient:
    def __init__(self, api_key: str | None = None, *, http: HttpClient | None = None) -> None:
        key = api_key if api_key is not None else os.environ.get(API_KEY_ENV)
        self._api_key = key.strip() if key else None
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
        try:
            response = self.http.get(
                f"{BASE_URL}/materials/summary/",
                {"material_ids": ",".join(material_ids), "_fields": ",".join(fields)},
                headers=self._headers(),
                refresh=refresh,
            )
        except NetworkError as exc:
            if exc.status == 401:
                raise RejectedAPIKeyError(
                    f"Materials Project rejected the API key (HTTP 401). Use the key shown now on "
                    f"{KEY_PAGE}: after regenerating, only the newest key works, and a terminal "
                    f"opened before the change still holds the old {API_KEY_ENV}"
                ) from exc
            raise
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
                f"set {API_KEY_ENV} (free key: {KEY_PAGE}). Structures are "
                "available without a key through OPTIMADE: alphaqchip db structure mp:<id>"
            )
        if not _KEY_CHARACTERS.fullmatch(self._api_key):
            raise MalformedAPIKeyError(
                f"{API_KEY_ENV} contains spaces, line breaks or non-ASCII characters (value not "
                "shown); set it again to the key alone"
            )
        return {"X-API-KEY": self._api_key}
