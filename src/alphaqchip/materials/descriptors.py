"""Cheap composition descriptors (exact bookkeeping on given compositions).

Used by toy physics hooks (spin-bath scaling), by feasibility filters and as
features for surrogate models. Nothing here is fitted.
"""

from __future__ import annotations

from typing import Any

from alphaqchip.candidates import CrystalHostSpec, EndohedralFullereneSpec, MoleculeSpec
from alphaqchip.candidates.base import MaterialBase
from alphaqchip.materials.isotopes import ISOTOPES


def spinful_fraction(material: MaterialBase, element: str) -> float:
    """Fraction of an element's atoms that carry a nuclear spin (I > 0)."""
    total = 0.0
    for mass_number, fraction in material.isotope_fractions(element).items():
        iso = ISOTOPES.get((element, mass_number))
        if iso is not None and iso.has_nuclear_spin:
            total += fraction
    return total


def expected_nuclear_spins_per_molecule(material: MoleculeSpec | EndohedralFullereneSpec) -> float:
    """Expected number of nuclear spins in the molecule's composition (cage + ligands).

    For an endohedral fullerene the cage carbons are counted from the cage
    formula; the endohedral nucleus is a component of its own and excluded.
    """
    counts: dict[str, float] = dict(material.composition)
    if isinstance(material, EndohedralFullereneSpec):
        counts["C"] = float(material.cage_carbon_count)
        counts.pop(material.endohedral_element, None)
    return sum(n * spinful_fraction(material, element) for element, n in counts.items())


def nuclear_spin_density(material: CrystalHostSpec) -> float:
    """Nuclear spins per m^3 for a crystal with atomic-fraction composition."""
    if material.atom_number_density is None:
        raise ValueError(f"{material.name}: atom_number_density is required")
    n_atoms = material.atom_number_density.magnitude("1/m**3")
    total_fraction = sum(material.composition.values()) or 1.0
    spinful = sum(
        (fraction / total_fraction) * spinful_fraction(material, element)
        for element, fraction in material.composition.items()
    )
    return n_atoms * spinful


def material_descriptors(material: Any) -> dict[str, float]:
    """Flat numeric descriptors for featurisation (missing values omitted)."""
    out: dict[str, float] = {}
    if isinstance(material, MaterialBase):
        for element in material.composition:
            out[f"spinful_fraction.{element}"] = spinful_fraction(material, element)
        if material.charge_state is not None:
            out["charge_state"] = float(material.charge_state)
    if isinstance(material, MoleculeSpec | EndohedralFullereneSpec):
        out["expected_nuclear_spins"] = expected_nuclear_spins_per_molecule(material)
    if isinstance(material, EndohedralFullereneSpec):
        out["cage_carbon13_fraction"] = material.carbon13_fraction
        out["cage_carbons"] = float(material.cage_carbon_count)
    if isinstance(material, CrystalHostSpec) and material.atom_number_density is not None:
        out["nuclear_spin_density_per_nm3"] = nuclear_spin_density(material) * 1e-27
    return out
