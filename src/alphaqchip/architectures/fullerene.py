"""Endohedral fullerene family (e.g. 14N@C60, 15N@C60, 31P@C60, 15N@12C60).

The nuclear spin quantum number and gyromagnetic ratio of the endohedral
isotope are taken from the isotope table (real data); everything else comes
from the architecture config (toy for the shipped seeds).
"""

from __future__ import annotations

from pydantic import Field

from alphaqchip.architectures.base import BuildInfo, _Params, nuclear_constant, register_builder
from alphaqchip.architectures.spin_site import (
    SiteBlock,
    SiteMaterials,
    SpinSiteParams,
    build_spin_site,
)
from alphaqchip.candidates import EndohedralFullereneSpec
from alphaqchip.candidates.molecule import Functionalization, NeighborSpec
from alphaqchip.core.enums import ArchitectureFamily
from alphaqchip.core.models import Candidate
from alphaqchip.materials.isotopes import ISOTOPE_REFERENCE, isotope, natural_abundances

BUILDER = "endohedral_fullerene_site"


class EndohedralSpecies(_Params):
    element: str
    mass_number: int


class FullereneMaterialBlock(_Params):
    endohedral: EndohedralSpecies
    cage: str = "C60"
    cage_carbon13_fraction: float | None = Field(
        default=None, ge=0.0, le=1.0, description="None: natural abundance"
    )
    charge_state: int = 0
    host_matrix: str | None = None
    linker: str | None = None
    substrate: str | None = None
    functionalization: tuple[Functionalization, ...] = ()
    orientation_euler_zyz_deg: tuple[float, float, float] | None = None
    neighbors: tuple[NeighborSpec, ...] = ()
    enrichment_cost_exponent: float | None = Field(
        default=None,
        ge=0,
        description="TOY hook: material cost x (natural 13C fraction / cage 13C fraction)^exponent",
    )


class FullereneSiteBlock(SiteBlock, FullereneMaterialBlock):
    pass


class FullereneSiteParams(SpinSiteParams, FullereneMaterialBlock):
    pass


def fullerene_material(block: FullereneMaterialBlock) -> EndohedralFullereneSpec:
    n_cage = int(block.cage.lstrip("C"))
    isotopes = {}
    if block.cage_carbon13_fraction is not None:
        f13 = block.cage_carbon13_fraction
        isotopes["C"] = {12: 1.0 - f13, 13: f13}
    species = block.endohedral
    isotopes[species.element] = {species.mass_number: 1.0}
    spec = EndohedralFullereneSpec(
        name="",
        composition={"C": float(n_cage), species.element: 1.0},
        isotopes=isotopes,
        charge_state=block.charge_state,
        endohedral_element=species.element,
        endohedral_mass_number=species.mass_number,
        cage=block.cage,
        host_matrix=block.host_matrix,
        linker=block.linker,
        substrate=block.substrate,
        functionalization=block.functionalization,
        orientation_euler_zyz_deg=block.orientation_euler_zyz_deg,
        neighbors=block.neighbors,
    )
    return spec.model_copy(update={"name": spec.formula_label})


def fullerene_site_materials(block: FullereneMaterialBlock, *, has_nuclear: bool) -> SiteMaterials:
    material = fullerene_material(block)
    species = block.endohedral
    iso = isotope(species.element, species.mass_number)
    if has_nuclear and not iso.has_nuclear_spin:
        raise ValueError(f"{iso.label} has no nuclear spin; remove the nuclear memory block")
    return SiteMaterials(
        materials={"molecule": material},
        electron_material="molecule",
        nuclear_material="molecule",
        electron_label=f"{material.formula_label} electron spin",
        nuclear_label=f"{iso.label} nuclear spin",
        nuclear_spin=iso.spin if iso.has_nuclear_spin else None,
        nuclear_gamma=nuclear_constant(iso.gamma_hz_per_t, ISOTOPE_REFERENCE)
        if iso.has_nuclear_spin
        else None,
    )


def apply_enrichment_cost(params: FullereneSiteParams) -> FullereneSiteParams:
    """Scale the material cost with 13C depletion (TOY hook, only if configured)."""
    k = params.enrichment_cost_exponent
    cost = params.cost_inputs.material_cost_per_cell
    if k is None or cost is None or params.cage_carbon13_fraction is None:
        return params
    natural = natural_abundances("C")[13]
    factor = (natural / max(params.cage_carbon13_fraction, 1e-9)) ** k
    scaled = cost.model_copy(update={"value": cost.value * max(factor, 1.0)})
    return params.model_copy(
        update={
            "cost_inputs": params.cost_inputs.model_copy(update={"material_cost_per_cell": scaled})
        }
    )


@register_builder(
    BUILDER,
    ArchitectureFamily.ENDOHEDRAL_FULLERENE,
    FullereneSiteParams,
    "Endohedral fullerene: electron spin + endohedral nuclear memory per cell, inter-cell link",
)
def build_endohedral_fullerene_site(params: FullereneSiteParams, info: BuildInfo) -> Candidate:
    materials = fullerene_site_materials(params, has_nuclear=params.nuclear is not None)
    params = apply_enrichment_cost(params)
    return build_spin_site(
        params,
        info,
        family=ArchitectureFamily.ENDOHEDRAL_FULLERENE,
        builder=BUILDER,
        materials=materials,
    )
