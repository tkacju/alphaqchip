"""Generic molecular spin qubits (transition-metal complexes, radicals, ...).

A nuclear memory needs ``memory_isotope`` from the isotope table, or explicit
``nuclear.spin`` and ``nuclear.gyromagnetic_ratio`` with provenance.
"""

from __future__ import annotations

from pydantic import Field

from alphaqchip.architectures.base import BuildInfo, _Params, nuclear_constant, register_builder
from alphaqchip.architectures.spin_site import SiteMaterials, SpinSiteParams, build_spin_site
from alphaqchip.candidates import MoleculeSpec
from alphaqchip.candidates.molecule import Functionalization
from alphaqchip.core.enums import ArchitectureFamily
from alphaqchip.core.models import Candidate
from alphaqchip.materials.isotopes import ISOTOPE_REFERENCE, parse_isotope_label

BUILDER = "molecular_spin_site"


class MoleculeBlock(_Params):
    name: str
    formula: str
    smiles: str | None = None
    composition: dict[str, float] = Field(default_factory=dict)
    isotope_fractions: dict[str, dict[int, float]] = Field(default_factory=dict)
    charge_state: int | None = None
    host_matrix: str | None = None
    linker: str | None = None
    substrate: str | None = None
    functionalization: tuple[Functionalization, ...] = ()
    memory_isotope: str | None = None


class MolecularSpinParams(SpinSiteParams):
    molecule: MoleculeBlock


@register_builder(
    BUILDER,
    ArchitectureFamily.MOLECULAR_SPIN,
    MolecularSpinParams,
    "Molecular spin qubit: electron spin (+ optional nuclear memory) per cell, inter-cell link",
)
def build_molecular_spin_site(params: MolecularSpinParams, info: BuildInfo) -> Candidate:
    mol = params.molecule
    spec = MoleculeSpec(
        name=mol.name,
        formula=mol.formula,
        smiles=mol.smiles,
        composition=mol.composition,
        isotopes=mol.isotope_fractions,
        charge_state=mol.charge_state,
        host_matrix=mol.host_matrix,
        linker=mol.linker,
        substrate=mol.substrate,
        functionalization=mol.functionalization,
    )
    nuclear_spin = nuclear_gamma = None
    nuclear_label = ""
    if params.nuclear is not None and mol.memory_isotope is not None:
        iso = parse_isotope_label(mol.memory_isotope)
        nuclear_spin = iso.spin
        nuclear_gamma = nuclear_constant(iso.gamma_hz_per_t, ISOTOPE_REFERENCE)
        nuclear_label = f"{iso.label} nuclear spin"
    materials = SiteMaterials(
        materials={"molecule": spec},
        electron_material="molecule",
        nuclear_material="molecule",
        electron_label=f"{mol.name} electron spin",
        nuclear_label=nuclear_label,
        nuclear_spin=nuclear_spin,
        nuclear_gamma=nuclear_gamma,
    )
    return build_spin_site(
        params, info, family=ArchitectureFamily.MOLECULAR_SPIN, builder=BUILDER, materials=materials
    )
