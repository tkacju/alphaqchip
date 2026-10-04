"""PubChem PUG REST client (no key): molecule identity and computed 3D conformers.

Property names follow PubChem's 2025 naming (``SMILES`` = full SMILES,
``ConnectivitySMILES`` = without stereo/isotopes), verified 2026-10-04.
3D conformers are computed by PubChem (force field), not experimental; PubChem
offers none for large molecules such as C60 (HTTP 404) - use crystal
structures (OPTIMADE / COD) for those. PubChem asks clients to stay below
5 requests per second; the client waits 0.25 s between live requests.
"""

from __future__ import annotations

import re
import urllib.parse
from typing import Any

from pydantic import BaseModel, ConfigDict

from alphaqchip.databases.http import HttpClient, NetworkError, ResponseCache
from alphaqchip.databases.records import DatabaseRecord
from alphaqchip.quantum_chemistry.interfaces import Geometry

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PROPERTIES = (
    "MolecularFormula",
    "MolecularWeight",
    "SMILES",
    "ConnectivitySMILES",
    "InChIKey",
    "IUPACName",
    "Charge",
)
LICENCE = "PubChem / NCBI usage policies; depositor terms may apply (verify)"

_FORMULA = re.compile(r"([A-Z][a-z]?)(\d*)")


class ConformerNotAvailableError(LookupError):
    pass


class PubChemCompound(BaseModel):
    model_config = ConfigDict(frozen=True)
    cid: int
    formula: str
    molecular_weight: float | None = None
    smiles: str | None = None
    connectivity_smiles: str | None = None
    inchikey: str | None = None
    iupac_name: str | None = None
    charge: int | None = None

    @property
    def composition(self) -> dict[str, float]:
        return parse_formula(self.formula)


def parse_formula(formula: str) -> dict[str, float]:
    """Element counts of a Hill formula such as 'C60' or 'C8H10N4O2' (charge suffixes ignored)."""
    core = re.sub(r"[+-]\d*$", "", formula.strip())
    counts: dict[str, float] = {}
    for element, number in _FORMULA.findall(core):
        counts[element] = counts.get(element, 0.0) + float(number or 1)
    if not counts:
        raise ValueError(f"cannot parse formula {formula!r}")
    return counts


def parse_sdf_v2000(text: str) -> tuple[list[str], list[tuple[float, float, float]]]:
    """Atoms of the first molecule in a V2000 SDF/MOL block."""
    lines = text.splitlines()
    if len(lines) < 4 or "V2000" not in lines[3]:
        raise ValueError("not a V2000 molfile")
    n_atoms = int(lines[3][:3])
    symbols, positions = [], []
    for line in lines[4 : 4 + n_atoms]:
        x, y, z = float(line[0:10]), float(line[10:20]), float(line[20:30])
        symbols.append(line[31:34].strip())
        positions.append((x, y, z))
    return symbols, positions


class PubChemClient:
    def __init__(self, *, http: HttpClient | None = None) -> None:
        self.http = http or HttpClient(cache=ResponseCache(), min_interval_s=0.25)

    def _namespace(self, identifier: str | int) -> str:
        text = str(identifier).strip()
        if text.isdigit():
            return f"cid/{text}"
        return f"name/{urllib.parse.quote(text, safe='')}"

    def compound(
        self, identifier: str | int, *, refresh: bool = False
    ) -> tuple[PubChemCompound, DatabaseRecord]:
        url = f"{PUG}/compound/{self._namespace(identifier)}/property/{','.join(PROPERTIES)}/JSON"
        response = self.http.get(url, refresh=refresh)
        rows: list[dict[str, Any]] = response.json().get("PropertyTable", {}).get("Properties", [])
        if not rows:
            raise LookupError(f"PubChem returned no compound for {identifier!r}")
        row = rows[0]
        compound = PubChemCompound(
            cid=int(row["CID"]),
            formula=str(row.get("MolecularFormula", "")),
            molecular_weight=float(row["MolecularWeight"]) if row.get("MolecularWeight") else None,
            smiles=row.get("SMILES"),
            connectivity_smiles=row.get("ConnectivitySMILES"),
            inchikey=row.get("InChIKey"),
            iupac_name=row.get("IUPACName"),
            charge=int(row["Charge"]) if row.get("Charge") is not None else None,
        )
        return compound, self._record(
            str(compound.cid), response, "identity / computed descriptors", row
        )

    def conformer_3d(self, cid: int, *, refresh: bool = False) -> tuple[Geometry, DatabaseRecord]:
        url = f"{PUG}/compound/cid/{cid}/record/SDF"
        try:
            response = self.http.get(url, {"record_type": "3d"}, refresh=refresh, cache_errors=True)
        except NetworkError as exc:
            if exc.status == 404:
                raise ConformerNotAvailableError(
                    f"PubChem has no 3D conformer for CID {cid} (large or unsupported molecule); "
                    "use a crystal structure (alphaqchip db structures ...) instead"
                ) from exc
            raise
        symbols, positions = parse_sdf_v2000(response.text())
        geometry = Geometry(symbols=symbols, positions_angstrom=positions)
        return geometry, self._record(
            str(cid), response, "computed 3D conformer (PubChem3D, force field)", {}
        )

    def _record(
        self, entry_id: str, response: Any, level: str, payload: dict[str, Any]
    ) -> DatabaseRecord:
        return DatabaseRecord(
            provider="pubchem",
            database="PubChem",
            entry_id=f"CID {entry_id}",
            url=response.url,
            retrieved_at=response.retrieved_at,
            from_cache=response.from_cache,
            level_of_theory=level,
            licence=LICENCE,
            payload=payload,
        )
