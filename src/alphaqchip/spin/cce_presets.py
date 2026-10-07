"""CCE presets: host structure (database record) + central spin for known spin centres.

* ``nv``:    NV- in diamond (COD 9008564), ms = -1 <-> 0, 500 G along [111]
* ``n_c60``: N@C60 in crystalline C60 (Materials Project mp-667273), S = 3/2 central
             transition, 0.35 T, nitrogen at the cage centre

``preset_for(candidate)`` finds the preset of a design's processor spin, so a
discovery campaign can compute the bath limit of any design on these hosts. New
hosts need a structure in ``data/examples/structures`` and a central spin.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

from alphaqchip.materials.isotopes import isotope, natural_abundances
from alphaqchip.spin.cce import CceSpec, CentralSpin, Structure, qubit_states, revival_times

STRUCTURES = Path(__file__).resolve().parents[3] / "data" / "examples" / "structures"
C13_NATURAL = natural_abundances("C")[13]
GAMMA_13C = isotope("C", 13).gamma_hz_per_t


def nv_spec(
    c13: float = C13_NATURAL,
    seeds: tuple[int, ...] = tuple(range(1, 9)),
    r_bath: float = 40.0,
    r_dipole: float = 8.0,
) -> CceSpec:
    diamond = Structure.load(STRUCTURES / "diamond_cod-9008564.json")
    alpha, beta = qubit_states(1.0, -1.0, 0.0)
    center = CentralSpin(
        spin=1.0,
        g=2.0030,  # Felton et al., PRB 79, 075203 (2009)
        alpha=alpha,
        beta=beta,
        D_hz=2.872e9,  # Felton 2009
        label="NV- (ms = -1 <-> 0)",
    )
    return CceSpec(
        structure=diamond,
        center=center,
        isotopes={"C": {"13C": c13}},
        field_gauss=(0.0, 0.0, 500.0),
        times_ms=revival_times(2.0, 200, 0.05, GAMMA_13C),
        seeds=seeds,
        r_bath=r_bath,
        r_dipole=r_dipole,
        remove=(("C", (0.0, 0.0, 0.0)),),
        zdir=(1.0, 1.0, 1.0),
    )


def n_c60_spec(
    c13: float = C13_NATURAL,
    seeds: tuple[int, ...] = tuple(range(1, 9)),
    r_bath: float = 40.0,
    r_dipole: float = 8.0,
) -> CceSpec:
    crystal = Structure.load(STRUCTURES / "c60_mp-667273.json")
    crystal = crystal.shifted(crystal.molecule_center())  # nitrogen at the cage centre
    alpha, beta = qubit_states(1.5, 0.5, -0.5)
    center = CentralSpin(
        spin=1.5,
        g=2.00210,  # Stephen et al., arXiv:2601.14321: 2.002 099 09(3)
        alpha=alpha,
        beta=beta,
        label="N@C60 (S = 3/2, mS = +1/2 <-> -1/2)",
    )
    return CceSpec(
        structure=crystal,
        center=center,
        isotopes={"C": {"13C": c13}},
        field_gauss=(0.0, 0.0, 3500.0),
        times_ms=revival_times(4.0, 200, 0.35, GAMMA_13C),
        seeds=seeds,
        r_bath=r_bath,
        r_dipole=r_dipole,
    )


PRESETS: dict[str, Callable[..., CceSpec]] = {"nv": nv_spec, "n_c60": n_c60_spec}


def preset_for(candidate: Any) -> tuple[str, float] | None:
    """(preset name, 13C fraction) for the processor spin of ``candidate``, if known."""
    cell = candidate.cell
    comp = candidate.component(cell.ancilla_component or cell.data_component)
    material = candidate.materials[comp.material]
    kind = getattr(material, "kind", "")
    if (
        kind == "endohedral_fullerene"
        and material.cage == "C60"
        and material.endohedral_element == "N"
    ):
        return "n_c60", material.isotope_fraction("C", 13)
    if kind == "point_defect" and material.defect.upper().startswith("NV"):
        host = candidate.materials[material.host]
        if getattr(host, "host", "").lower() == "diamond":
            return "nv", host.isotope_fraction("C", 13)
    return None
