"""Molecular materials, including endohedral fullerenes (first detailed family).

Representation of e.g. ``15N@12C60``: ``endohedral_element='N'``,
``endohedral_mass_number=15``, ``cage='C60'`` and ``isotopes={'C': {12: 0.9999,
13: 0.0001}}``. Enrichment is explicit data, the label is cosmetic.
"""

from __future__ import annotations

import re
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from alphaqchip.candidates.base import MaterialBase
from alphaqchip.core.estimate import LengthEstimate
from alphaqchip.materials.isotopes import UnknownIsotopeError, isotope

#: Cosmetic threshold below which a cage is labelled isotopically enriched (12C).
ENRICHED_LABEL_THRESHOLD_13C = 1e-3


class Functionalization(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    group: str
    count: int = Field(default=1, ge=1)
    notes: str | None = None


class NeighborSpec(BaseModel):
    """A neighbouring molecule or object that shapes the local environment."""

    model_config = ConfigDict(frozen=True, extra="forbid")
    label: str
    material: str | None = Field(
        default=None, description="Key into Candidate.materials, if modelled."
    )
    distance: LengthEstimate | None = None
    notes: str | None = None


class _MolecularCommon(MaterialBase):
    host_matrix: str | None = None
    linker: str | None = None
    substrate: str | None = None
    functionalization: tuple[Functionalization, ...] = ()
    orientation_euler_zyz_deg: tuple[float, float, float] | None = None
    neighbors: tuple[NeighborSpec, ...] = ()
    structure_file: str | None = Field(
        default=None, description="Path relative to $ALPHAQCHIP_DATA (xyz/extxyz/cif)."
    )


class MoleculeSpec(_MolecularCommon):
    kind: Literal["molecule"] = "molecule"
    formula: str
    smiles: str | None = None


_CAGE = re.compile(r"^C(?P<n>\d+)$")


class EndohedralFullereneSpec(_MolecularCommon):
    kind: Literal["endohedral_fullerene"] = "endohedral_fullerene"
    endohedral_element: str
    endohedral_mass_number: int
    cage: str = "C60"

    @field_validator("cage")
    @classmethod
    def _check_cage(cls, value: str) -> str:
        if _CAGE.match(value) is None:
            raise ValueError(f"cage must look like 'C60', got {value!r}")
        return value

    @property
    def cage_carbon_count(self) -> int:
        match = _CAGE.match(self.cage)
        assert match is not None  # validated
        return int(match.group("n"))

    @property
    def endohedral_label(self) -> str:
        return f"{self.endohedral_mass_number}{self.endohedral_element}"

    @property
    def carbon13_fraction(self) -> float:
        return self.isotope_fraction("C", 13)

    @property
    def formula_label(self) -> str:
        cage = self.cage
        if self.carbon13_fraction < ENRICHED_LABEL_THRESHOLD_13C:
            cage = f"12{cage}"
        return f"{self.endohedral_label}@{cage}"

    @property
    def endohedral_nuclear_spin(self) -> float | None:
        """Nuclear spin I of the endohedral isotope from the isotope table (None if unknown)."""
        try:
            return isotope(self.endohedral_element, self.endohedral_mass_number).spin
        except UnknownIsotopeError:
            return None
