"""Shared base for material / component specifications.

A *material spec* describes what a physical component is made of (molecule,
crystal host, point defect, photonic or electronic element). Spin and coherence
properties live on :class:`alphaqchip.core.models.Component`, because one
material (e.g. a 15N@C60 molecule) can host several components (an electron
spin and a nuclear spin).
"""

from __future__ import annotations

import re

from pydantic import BaseModel, ConfigDict, Field, field_validator

from alphaqchip.materials.isotopes import UnknownIsotopeError, natural_abundances

_ELEMENT = re.compile(r"^[A-Z][a-z]?$")


class MaterialBase(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str
    composition: dict[str, float] = Field(
        default_factory=dict,
        description="Element -> stoichiometric count (molecules) or atomic fraction (crystals).",
    )
    isotopes: dict[str, dict[int, float]] = Field(
        default_factory=dict,
        description="Element -> {mass number: fraction}. Unlisted elements: natural abundance.",
    )
    charge_state: int | None = None
    notes: str | None = None

    @field_validator("composition")
    @classmethod
    def _check_composition(cls, value: dict[str, float]) -> dict[str, float]:
        for element, amount in value.items():
            if not _ELEMENT.match(element):
                raise ValueError(f"invalid element symbol {element!r}")
            if amount < 0:
                raise ValueError(f"negative amount for {element}")
        return value

    @field_validator("isotopes")
    @classmethod
    def _check_isotopes(cls, value: dict[str, dict[int, float]]) -> dict[str, dict[int, float]]:
        for element, fractions in value.items():
            if not _ELEMENT.match(element):
                raise ValueError(f"invalid element symbol {element!r}")
            if any(not 0.0 <= f <= 1.0 for f in fractions.values()):
                raise ValueError(f"isotope fractions for {element} must lie in [0, 1]")
            total = sum(fractions.values())
            if abs(total - 1.0) > 1e-6:
                raise ValueError(f"isotope fractions for {element} sum to {total}, expected 1")
        return value

    def isotope_fractions(self, element: str) -> dict[int, float]:
        """Explicit isotope fractions, falling back to natural abundance."""
        if element in self.isotopes:
            return dict(self.isotopes[element])
        try:
            return natural_abundances(element)
        except UnknownIsotopeError:
            return {}

    def isotope_fraction(self, element: str, mass_number: int) -> float:
        return self.isotope_fractions(element).get(mass_number, 0.0)
