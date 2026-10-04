"""Shared material construction for point defects in crystalline hosts (diamond, SiC)."""

from __future__ import annotations

from pydantic import Field

from alphaqchip.architectures.base import _Params, nuclear_constant
from alphaqchip.architectures.spin_site import SiteMaterials
from alphaqchip.candidates import CrystalHostSpec, PointDefectSpec
from alphaqchip.core.estimate import LengthEstimate, NumberDensityEstimate
from alphaqchip.materials.isotopes import ISOTOPE_REFERENCE, parse_isotope_label


class HostBlock(_Params):
    atom_number_density: NumberDensityEstimate | None = None
    isotope_fractions: dict[str, dict[int, float]] = Field(
        default_factory=dict, description="Element -> {mass number: fraction}; unlisted: natural."
    )


class DefectBlock(_Params):
    label: str = Field(description="e.g. 'NV-', 'V_Si-', 'VV0'")
    site: str | None = None
    charge_state: int | None = None
    depth_below_surface: LengthEstimate | None = None
    creation_method: str | None = None
    zero_phonon_line: LengthEstimate | None = None
    memory_isotope: str | None = Field(
        default=None, description="Nuclear memory, e.g. '13C', '15N', '29Si'"
    )


def defect_site_materials(
    *,
    host_name: str,
    polytype: str | None,
    composition: dict[str, float],
    host: HostBlock,
    defect: DefectBlock,
    has_nuclear: bool,
) -> SiteMaterials:
    crystal = CrystalHostSpec(
        name=host_name,
        host=host_name,
        polytype=polytype,
        composition=composition,
        isotopes=host.isotope_fractions,
        atom_number_density=host.atom_number_density,
    )
    point = PointDefectSpec(
        name=f"{defect.label} in {host_name}",
        host="host",
        defect=defect.label,
        site=defect.site,
        charge_state=defect.charge_state,
        depth_below_surface=defect.depth_below_surface,
        creation_method=defect.creation_method,
        zero_phonon_line=defect.zero_phonon_line,
    )
    nuclear_spin = nuclear_gamma = None
    nuclear_label = ""
    if has_nuclear:
        if defect.memory_isotope is None:
            raise ValueError("a nuclear memory needs defect.memory_isotope (e.g. '13C')")
        iso = parse_isotope_label(defect.memory_isotope)
        if not iso.has_nuclear_spin:
            raise ValueError(f"{iso.label} has no nuclear spin")
        nuclear_spin = iso.spin
        nuclear_gamma = nuclear_constant(iso.gamma_hz_per_t, ISOTOPE_REFERENCE)
        nuclear_label = f"{iso.label} nuclear spin near {defect.label}"
    return SiteMaterials(
        materials={"host": crystal, "defect": point},
        electron_material="defect",
        nuclear_material="defect",
        electron_label=f"{defect.label} electron spin ({host_name})",
        nuclear_label=nuclear_label,
        nuclear_spin=nuclear_spin,
        nuclear_gamma=nuclear_gamma,
    )
