"""ASE adapter: structures and collision initial conditions.

:func:`ideal_c60_positions` needs only numpy (idealised truncated icosahedron,
all bonds equal - a geometry *template*, not a relaxed structure). Functions
returning ``ase.Atoms`` require ``pip install -e ".[atomistics]"``.
"""

from __future__ import annotations

from itertools import product
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.atomistics.interfaces import CollisionCondition
from alphaqchip.core.constants import ATOMIC_MASS_UNIT, BOLTZMANN_K, ELECTRON_VOLT

FloatArray = npt.NDArray[np.float64]

GOLDEN = (1.0 + np.sqrt(5.0)) / 2.0


def _even_permutations(v: tuple[float, float, float]) -> list[tuple[float, float, float]]:
    return [(v[0], v[1], v[2]), (v[1], v[2], v[0]), (v[2], v[0], v[1])]


def ideal_c60_positions(bond_length_angstrom: float = 1.42) -> FloatArray:
    """60 vertices of a truncated icosahedron with edge length ``bond_length``, centred at 0.

    Vertices (edge length 2): even permutations of (0, ±1, ±3φ), (±1, ±(2+φ), ±2φ),
    (±φ, ±2, ±(2φ+1)). Real C60 has two bond lengths (~1.40 and ~1.45 Å); this
    template uses one.
    """
    bases = [(0.0, 1.0, 3 * GOLDEN), (1.0, 2 + GOLDEN, 2 * GOLDEN), (GOLDEN, 2.0, 2 * GOLDEN + 1)]
    points: set[tuple[float, float, float]] = set()
    for base in bases:
        for perm in _even_permutations(base):
            for sx, sy, sz in product((-1.0, 1.0), repeat=3):
                points.add(
                    (round(sx * perm[0], 12), round(sy * perm[1], 12), round(sz * perm[2], 12))
                )
    coords = np.array(sorted(points), dtype=float)
    if coords.shape != (60, 3):
        raise RuntimeError(f"expected 60 vertices, got {coords.shape[0]}")
    return coords * (bond_length_angstrom / 2.0)


def _require_ase() -> Any:
    try:
        import ase
    except ImportError as exc:
        raise ImportError('ASE is optional: pip install -e ".[atomistics]"') from exc
    return ase


def projectile_speed_angstrom_per_fs(energy_eV: float, mass_amu: float) -> float:
    """Non-relativistic speed v = sqrt(2E/m) in Angstrom/fs."""
    v_m_per_s = np.sqrt(2.0 * energy_eV * ELECTRON_VOLT / (mass_amu * ATOMIC_MASS_UNIT))
    return float(v_m_per_s * 1e10 / 1e15)


def rotation_matrix_zyz(euler_deg: tuple[float, float, float]) -> FloatArray:
    from alphaqchip.spin.tensors import rotation_zyz

    return rotation_zyz(*euler_deg)


def c60_atoms(bond_length_angstrom: float = 1.42) -> Any:
    ase = _require_ase()
    return ase.Atoms("C60", positions=ideal_c60_positions(bond_length_angstrom))


def endohedral_atoms(element: str = "N", bond_length_angstrom: float = 1.42) -> Any:
    ase = _require_ase()
    cage = c60_atoms(bond_length_angstrom)
    return cage + ase.Atoms(element, positions=[[0.0, 0.0, 0.0]])


def thermalize(atoms: Any, temperature_K: float, rng: np.random.Generator) -> None:
    """Maxwell-Boltzmann momenta (``thermalize_momenta`` from ASE 3.27, older name before)."""
    from ase.md import velocitydistribution as vd

    function = getattr(vd, "thermalize_momenta", None)
    if function is not None:
        function(atoms, temperature_K, rng=rng)
    else:
        vd.MaxwellBoltzmannDistribution(atoms, temperature_K=temperature_K, rng=rng)


def collision_system(condition: CollisionCondition, cage: Any | None = None) -> Any:
    """ASE ``Atoms`` with cage (rotated, optionally thermalised) and projectile set up for MD.

    The projectile starts ``initial_separation`` from the cage centre along the
    incidence direction, displaced laterally by the impact parameter, moving
    towards the cage with the kinetic energy of the condition. Masses use the
    projectile isotope. No potential is attached.
    """
    ase = _require_ase()
    from ase.md import velocitydistribution as vd

    if cage is None:
        cage = c60_atoms()
    cage = cage.copy()
    cage.positions = (
        cage.positions @ rotation_matrix_zyz(condition.cage_orientation_euler_zyz_deg).T
    )
    cage.positions -= cage.get_center_of_mass()
    if condition.vibrational_state == "thermal" and condition.cage_temperature_K > 0:
        thermalize(cage, condition.cage_temperature_K, np.random.default_rng(condition.seed))
        vd.Stationary(cage)
        vd.ZeroRotation(cage)
    direction = condition.direction
    lateral = np.cross(direction, [0.0, 0.0, 1.0] if abs(direction[2]) < 0.9 else [1.0, 0.0, 0.0])
    lateral /= np.linalg.norm(lateral)
    start = (
        -direction * condition.initial_separation_angstrom
        + lateral * condition.impact_parameter_angstrom
    )
    projectile = ase.Atoms(condition.projectile_element, positions=[start])
    projectile.set_masses([float(condition.projectile_mass_number)])
    speed = projectile_speed_angstrom_per_fs(
        condition.impact_energy_eV, float(condition.projectile_mass_number)
    )
    from ase import units

    projectile.set_velocities([direction * speed * units.Angstrom / units.fs])
    system = cage + projectile
    system.info["collision_condition"] = condition.model_dump(mode="json")
    system.info["note"] = (
        "no calculator attached; charge state not represented by any potential yet"
    )
    return system


def thermal_speed_scale(temperature_K: float, mass_amu: float) -> float:
    """sqrt(kT/m) in m/s (sanity checks of thermalised cages)."""
    return float(np.sqrt(BOLTZMANN_K * temperature_K / (mass_amu * ATOMIC_MASS_UNIT)))


__all__ = [
    "c60_atoms",
    "collision_system",
    "endohedral_atoms",
    "ideal_c60_positions",
    "projectile_speed_angstrom_per_fs",
    "thermal_speed_scale",
]
