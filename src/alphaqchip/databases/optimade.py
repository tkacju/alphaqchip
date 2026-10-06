"""OPTIMADE client: one standard REST API for many structure databases (no key).

Known base URLs were taken from the official provider registry
(https://providers.optimade.org/v1/links) on 2026-10-04;
:func:`discover_providers` re-reads the registry at runtime.

Only standard structure fields are parsed; provider-specific extras (e.g.
``_mp_stability`` from Materials Project) are kept verbatim in
``OptimadeStructure.extra``.
"""

from __future__ import annotations

import re
import urllib.parse
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.databases.http import HttpClient, NetworkError, ResponseCache
from alphaqchip.databases.records import DatabaseRecord

REGISTRY_URL = "https://providers.optimade.org/v1/links"
API_PREFIX = "/v1"

DataKind = Literal["computed", "experimental", "mixed"]


@dataclass(frozen=True)
class ProviderInfo:
    name: str
    base_url: str
    kind: DataKind
    level_of_theory: str
    licence: str
    extra_fields: tuple[str, ...] = ()
    max_page_limit: int | None = None
    check_filter: str = 'elements HAS "Si"'  # used by `alphaqchip db check`
    notes: str = ""


#: Child databases from the OPTIMADE registry; status from `alphaqchip db check` on 2026-10-04.
KNOWN_PROVIDERS: dict[str, ProviderInfo] = {
    "mp": ProviderInfo(
        "Materials Project",
        "https://optimade.materialsproject.org",
        "computed",
        "DFT, GGA/GGA+U and r2SCAN relaxations (Materials Project)",
        "Materials Project terms of use (verify; commonly CC BY 4.0)",
        ("_mp_stability", "_mp_chemical_system"),
    ),
    "alexandria-pbe": ProviderInfo(
        "Alexandria (PBE)",
        "https://alexandria.icams.rub.de/pbe",
        "computed",
        "DFT, PBE",
        "see alexandria.icams.rub.de (verify)",
        notes="structure queries returned HTTP 500 on 2026-10-04 while /info answered",
    ),
    "alexandria-pbesol": ProviderInfo(
        "Alexandria (PBEsol)",
        "https://alexandria.icams.rub.de/pbesol",
        "computed",
        "DFT, PBEsol",
        "see alexandria.icams.rub.de (verify)",
    ),
    "cod": ProviderInfo(
        "Crystallography Open Database",
        "https://www.crystallography.net/cod/optimade",
        "experimental",
        "experiment (diffraction)",
        "CC0 / public domain (verified 2026-10-04)",
        max_page_limit=10,  # COD rejects page_limit > 10 (HTTP 403, observed 2026-10-04)
    ),
    "nomad": ProviderInfo(
        "NOMAD",
        "https://nomad-lab.eu/prod/v1/optimade",
        "mixed",
        "uploaded calculations (mixed)",
        "per upload (verify)",
    ),
    "oqmd": ProviderInfo(
        "OQMD",
        "https://oqmd.org/optimade",
        "computed",
        "DFT, PBE (OQMD)",
        "see oqmd.org (verify)",
        notes="slow: about 11 s for a one-result query on 2026-10-04 (HTTP 502 earlier that day)",
    ),
    "jarvis": ProviderInfo(
        "JARVIS-DFT",
        "https://jarvis.nist.gov/optimade/jarvisdft",
        "computed",
        "DFT, OptB88vdW (JARVIS)",
        "see jarvis.nist.gov (verify)",
        check_filter='chemical_formula_reduced="Si"',
        notes="`elements HAS` filters and unfiltered queries return nothing, and `elements` "
        "lists one entry per site (2026-10-04); filter on chemical_formula_reduced instead",
    ),
    "aflow": ProviderInfo(
        "AFLOW",
        "https://aflow.org/API/optimade",
        "computed",
        "DFT, PBE (AFLOW)",
        "see aflow.org (verify)",
    ),
    "twodmatpedia": ProviderInfo(
        "2DMatpedia",
        "http://optimade.2dmatpedia.org",
        "computed",
        "DFT, PBE (2DMatpedia)",
        "see 2dmatpedia.org (verify)",
    ),
}

#: Providers still listed in the registry whose OPTIMADE endpoint no longer works.
RETIRED_PROVIDERS: dict[str, str] = {
    "cmr": "CMR's OPTIMADE host redirects every request to optimade.org (observed 2026-10-04) "
    "although the provider registry still lists it; download C2DB / QPOD from "
    "https://cmr.fysik.dtu.dk instead",
}

DEFAULT_FIELDS = (
    "chemical_formula_reduced",
    "elements",
    "nsites",
    "lattice_vectors",
    "cartesian_site_positions",
    "species_at_sites",
    "species",
    "dimension_types",
    "last_modified",
)


def _species_symbols(species: Any) -> dict[str, str]:
    """name -> symbol for ordered species (one chemical symbol, no vacancy)."""
    out: dict[str, str] = {}
    for sp in species or []:
        symbols = [s for s in sp.get("chemical_symbols", []) if s not in ("vacancy", "X")]
        if sp.get("name") and len(symbols) == 1:
            out[str(sp["name"])] = str(symbols[0])
    return out


class OptimadeStructure(BaseModel):
    model_config = ConfigDict(frozen=True)

    provider: str
    id: str
    formula: str | None = None
    elements: list[str] = Field(default_factory=list)
    nsites: int | None = None
    lattice_vectors: list[list[float]] | None = None
    cartesian_site_positions: list[list[float]] | None = None
    species_at_sites: list[str] | None = None
    species_symbols: dict[str, str] = Field(
        default_factory=dict,
        description="species name -> chemical symbol, from the OPTIMADE 'species' field "
        "(names such as 'C_2_555' in COD are site labels, not symbols)",
    )
    dimension_types: list[int] | None = None
    last_modified: str | None = None
    extra: dict[str, Any] = Field(default_factory=dict)

    @property
    def is_3d_periodic(self) -> bool:
        return self.dimension_types is not None and sum(self.dimension_types) == 3

    @property
    def volume_angstrom3(self) -> float | None:
        if self.lattice_vectors is None or not self.is_3d_periodic:
            return None
        return float(abs(np.linalg.det(np.asarray(self.lattice_vectors, dtype=float))))

    @property
    def atom_number_density_per_m3(self) -> float | None:
        volume = self.volume_angstrom3
        n = self.nsites if self.nsites is not None else len(self.species_at_sites or [])
        if volume is None or not n:
            return None
        return n / (volume * 1e-30)

    @property
    def site_symbols(self) -> list[str]:
        """Chemical symbol of every site (species names mapped through ``species``; without
        that field, the leading element symbol of the name)."""
        out = []
        for name in self.species_at_sites or []:
            symbol = self.species_symbols.get(name)
            if symbol is None:
                match = re.match(r"[A-Z][a-z]?", name)
                if match is None:
                    raise ValueError(f"{self.id}: cannot read an element from species {name!r}")
                symbol = match.group(0)
            out.append(symbol)
        return out

    @property
    def composition(self) -> dict[str, int]:
        return dict(Counter(self.site_symbols))

    @property
    def atomic_fractions(self) -> dict[str, float]:
        counts = self.composition
        total = sum(counts.values())
        return {el: n / total for el, n in sorted(counts.items())} if total else {}

    def xyz_text(self, comment: str | None = None) -> str:
        """Extended-XYZ text (lattice + positions); no external dependency."""
        if self.cartesian_site_positions is None or self.species_at_sites is None:
            raise ValueError(f"{self.id}: no site positions in the response")
        header = comment or f"{self.provider}:{self.id} {self.formula or ''}".strip()
        props = "Properties=species:S:1:pos:R:3"
        if self.lattice_vectors is not None:
            flat = " ".join(f"{x:.8f}" for row in self.lattice_vectors for x in row)
            pbc = " ".join("T" if d else "F" for d in (self.dimension_types or [1, 1, 1]))
            header = f'Lattice="{flat}" {props} pbc="{pbc}" comment="{header}"'
        lines = [str(len(self.species_at_sites)), header]
        lines += [
            f"{s} {x:.8f} {y:.8f} {z:.8f}"
            for s, (x, y, z) in zip(self.site_symbols, self.cartesian_site_positions, strict=True)
        ]
        return "\n".join(lines) + "\n"


def _allowed_page_limit(exc: NetworkError) -> int | None:
    """Parse "maximum value of 'page_limit' exceeded: 50 > 10" style errors."""
    if exc.status not in {400, 403} or "page_limit" not in str(exc):
        return None
    match = re.search(r">\s*(\d+)", str(exc))
    return int(match.group(1)) if match else 10


def discover_providers(http: HttpClient | None = None) -> dict[str, str]:
    """Child database base URLs from the OPTIMADE provider registry."""
    http = http or HttpClient(cache=ResponseCache())
    registry = http.get(REGISTRY_URL).json()
    found: dict[str, str] = {}
    for entry in registry.get("data", []):
        index_url = entry.get("attributes", {}).get("base_url")
        if not index_url:
            continue
        try:
            links = http.get(f"{index_url.rstrip('/')}{API_PREFIX}/links").json()
        except Exception:  # an unreachable index must not break discovery of the others
            continue
        for child in links.get("data", []):
            attrs = child.get("attributes", {})
            if attrs.get("link_type") == "child" and attrs.get("base_url"):
                found[child["id"]] = attrs["base_url"].rstrip("/")
    return found


class OptimadeClient:
    def __init__(
        self,
        provider: str = "mp",
        *,
        base_url: str | None = None,
        http: HttpClient | None = None,
    ) -> None:
        info = KNOWN_PROVIDERS.get(provider)
        if base_url is None and provider in RETIRED_PROVIDERS:
            raise KeyError(
                f"OPTIMADE provider {provider!r} is retired: {RETIRED_PROVIDERS[provider]}"
            )
        if base_url is None:
            if info is None:
                known = ", ".join(sorted(KNOWN_PROVIDERS))
                raise KeyError(
                    f"unknown OPTIMADE provider {provider!r}; known: {known} (or pass base_url)"
                )
            base_url = info.base_url
        self.provider = provider
        self.info_record = info
        self.base_url = base_url.rstrip("/")
        self.http = http or HttpClient(cache=ResponseCache())

    @property
    def database_name(self) -> str:
        return self.info_record.name if self.info_record else self.provider

    def entry_url(self, entry_id: str) -> str:
        """Canonical single-entry URL (used in provenance references)."""
        return f"{self.base_url}{API_PREFIX}/structures/{urllib.parse.quote(entry_id, safe='')}"

    def info(self) -> dict[str, Any]:
        data: dict[str, Any] = self.http.get(f"{self.base_url}{API_PREFIX}/info").json()
        return data

    def _fields(self, response_fields: Sequence[str] | None) -> str:
        fields = list(response_fields or DEFAULT_FIELDS)
        if self.info_record is not None:
            fields += [f for f in self.info_record.extra_fields if f not in fields]
        return ",".join(fields)

    def _parse(
        self, entry: dict[str, Any], url: str, meta: dict[str, Any], response: Any
    ) -> tuple[OptimadeStructure, DatabaseRecord]:
        attrs = dict(entry.get("attributes", {}))
        standard = {k: attrs.pop(k) for k in list(attrs) if k in DEFAULT_FIELDS}
        structure = OptimadeStructure(
            provider=self.provider,
            id=str(entry["id"]),
            formula=standard.get("chemical_formula_reduced"),
            # sorted unique: some providers (JARVIS) list one element per site
            elements=sorted(set(standard.get("elements") or [])),
            nsites=standard.get("nsites"),
            lattice_vectors=standard.get("lattice_vectors"),
            cartesian_site_positions=standard.get("cartesian_site_positions"),
            species_at_sites=standard.get("species_at_sites"),
            species_symbols=_species_symbols(standard.get("species")),
            dimension_types=standard.get("dimension_types"),
            last_modified=standard.get("last_modified"),
            extra=attrs,
        )
        implementation = meta.get("implementation") or {}
        record = DatabaseRecord(
            provider=self.provider,
            database=self.database_name,
            entry_id=structure.id,
            url=self.entry_url(structure.id),
            retrieved_at=response.retrieved_at,
            from_cache=response.from_cache,
            level_of_theory=self.info_record.level_of_theory if self.info_record else None,
            database_version=f"OPTIMADE {meta.get('api_version', '?')}; "
            f"{implementation.get('name', '?')} {implementation.get('version', '')}".strip(),
            entry_last_modified=structure.last_modified,
            licence=self.info_record.licence if self.info_record else None,
            payload={"attributes": entry.get("attributes", {}), "query_url": url},
        )
        return structure, record

    def structures(
        self,
        filter: str,
        *,
        response_fields: Sequence[str] | None = None,
        page_limit: int = 50,
        max_results: int = 200,
        refresh: bool = False,
    ) -> list[tuple[OptimadeStructure, DatabaseRecord]]:
        """Run an OPTIMADE filter, following pagination up to ``max_results``."""
        url: str | None = f"{self.base_url}{API_PREFIX}/structures"
        limit = min(page_limit, max_results)
        if self.info_record is not None and self.info_record.max_page_limit is not None:
            limit = min(limit, self.info_record.max_page_limit)
        params: dict[str, Any] | None = {
            "filter": filter,
            "response_fields": self._fields(response_fields),
            "page_limit": limit,
        }
        out: list[tuple[OptimadeStructure, DatabaseRecord]] = []
        while url and len(out) < max_results:
            try:
                response = self.http.get(url, params, refresh=refresh)
            except NetworkError as exc:
                smaller = _allowed_page_limit(exc)
                if params is None or smaller is None or smaller >= params["page_limit"]:
                    raise
                params = {**params, "page_limit": smaller}  # provider-specific maximum
                continue
            body = response.json()
            meta = body.get("meta", {})
            for entry in body.get("data", []):
                out.append(self._parse(entry, response.url, meta, response))
                if len(out) >= max_results:
                    break
            next_link = (body.get("links") or {}).get("next")
            url = next_link.get("href") if isinstance(next_link, dict) else next_link
            params = None  # the next link carries its own query string
        return out

    def structure(
        self, entry_id: str, *, refresh: bool = False
    ) -> tuple[OptimadeStructure, DatabaseRecord]:
        results = self.structures(f'id="{entry_id}"', page_limit=1, max_results=1, refresh=refresh)
        if not results:
            raise KeyError(f"{self.provider}: no structure with id {entry_id!r}")
        return results[0]
