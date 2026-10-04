"""Crystalline hosts (bulk or 2D)."""

from __future__ import annotations

from typing import Literal

from pydantic import Field

from alphaqchip.candidates.base import MaterialBase
from alphaqchip.core.estimate import NumberDensityEstimate


class CrystalHostSpec(MaterialBase):
    kind: Literal["crystal"] = "crystal"
    host: str = Field(description="e.g. 'diamond', '4H-SiC', 'Si', 'hBN'")
    polytype: str | None = None
    dimensionality: Literal[2, 3] = 3
    atom_number_density: NumberDensityEstimate | None = Field(
        default=None, description="Atoms per volume; needed for nuclear-spin-bath descriptors."
    )

    @property
    def isotopically_engineered(self) -> bool:
        return bool(self.isotopes)
