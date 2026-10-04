"""Materials Project native API (needs a free API key in ``MP_API_KEY``).

Used for properties OPTIMADE does not carry: band gap, formation energy,
energy above hull, density, symmetry. The endpoint path
``/materials/summary/`` and all :data:`DEFAULT_SUMMARY_FIELDS` were confirmed
with a key on 2026-10-04 (mp-149). The API returns the new alphabetical IDs
(``mp-149`` comes back as ``mp-aaaaaaft``); OPTIMADE still uses ``mp-149``.
Values are unitless in the JSON; :func:`summary_view` attaches the units from
:data:`SUMMARY_UNITS` and the old-style ID from :func:`legacy_material_id`.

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
from collections.abc import Mapping, Sequence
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

#: Units of numeric summary fields. The API JSON carries none; these follow the
#: MP documentation and were checked for mp-149 on 2026-10-04 (2 x 28.0855 u in
#: the 40.3295 Å³ cell gives the reported 2.3128 g/cm³).
SUMMARY_UNITS: dict[str, str] = {
    "volume": "angstrom**3",  # per cell
    "density": "g/cm**3",
    "band_gap": "eV",
    "formation_energy_per_atom": "eV/atom",
    "energy_above_hull": "eV/atom",
    "symmetry.symprec": "angstrom",  # spglib distance tolerance
    "symmetry.angle_tolerance": "degree",
}
#: Numbers that are counts or identifiers, not quantities.
COUNT_FIELDS = frozenset({"nsites", "nelements", "symmetry.number"})
_ALPHABETICAL_ID = re.compile(r"(?P<prefix>[a-z]+)-(?P<letters>[a-z]+)")


_KEY_CHARACTERS = re.compile(r"[!-~]+")  # printable ASCII, no whitespace


class APIKeyError(RuntimeError):
    """No usable API key; messages never contain the key."""


class MissingAPIKeyError(APIKeyError):
    pass


class MalformedAPIKeyError(APIKeyError):
    pass


class RejectedAPIKeyError(APIKeyError):
    pass


def legacy_material_id(material_id: str) -> str | None:
    """Old numeric form of a new alphabetical ID: ``mp-aaaaaaft`` -> ``mp-149``.

    The letters write the old number in base 26 with a = 0, padded with ``a``
    (checked against the live API for mp-149 on 2026-10-04). Returns ``None``
    for IDs that are not alphabetical, e.g. ``mp-149`` itself.
    """
    match = _ALPHABETICAL_ID.fullmatch(material_id)
    if match is None:
        return None
    number = 0
    for letter in match["letters"]:
        number = number * 26 + ord(letter) - ord("a")
    return f"{match['prefix']}-{number}"


def with_units(doc: Mapping[str, Any], _prefix: str = "") -> dict[str, Any]:
    """Copy of an API document in which every number is ``{"value", "unit"}``.

    Counts and identifiers (:data:`COUNT_FIELDS`) stay plain numbers. A number
    whose unit is not in :data:`SUMMARY_UNITS` gets ``"unit": None`` and a note
    instead of passing as dimensionless.
    """
    out: dict[str, Any] = {}
    for key, value in doc.items():
        path = f"{_prefix}{key}"
        if isinstance(value, Mapping):
            out[key] = with_units(value, f"{path}.")
        elif isinstance(value, bool) or not isinstance(value, int | float) or path in COUNT_FIELDS:
            out[key] = value
        elif path in SUMMARY_UNITS:
            out[key] = {"value": value, "unit": SUMMARY_UNITS[path]}
        else:
            out[key] = {"value": value, "unit": None, "note": "unit not catalogued in alphaqchip"}
    return out


def summary_view(doc: Mapping[str, Any], record: DatabaseRecord) -> dict[str, Any]:
    """Summary document with units on every number, both ID forms and the source."""
    view = with_units(doc)
    material_id = str(doc.get("material_id", ""))
    ordered = [k for k in DEFAULT_SUMMARY_FIELDS if k in view and k != "material_id"]
    ordered += [k for k in view if k not in DEFAULT_SUMMARY_FIELDS]
    return {
        "material_id": material_id,
        "legacy_material_id": legacy_material_id(material_id),
        **{k: view[k] for k in ordered},
        "source": record.reference,
        "database_version": record.database_version,
        "level_of_theory": record.level_of_theory,
        "licence": record.licence,
        "from_cache": record.from_cache,
    }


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
        body = response.json()
        api_version = (body.get("meta") or {}).get("api_version")
        out = []
        for doc in body.get("data", []):
            record = DatabaseRecord(
                provider="mp-api",
                database="Materials Project",
                entry_id=str(doc.get("material_id")),
                url=response.url,
                retrieved_at=response.retrieved_at,
                from_cache=response.from_cache,
                level_of_theory="DFT (Materials Project summary; functional per property)",
                database_version=f"Materials Project API {api_version}" if api_version else None,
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
