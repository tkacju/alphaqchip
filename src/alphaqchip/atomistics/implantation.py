"""Implantation simulator: N projectile + C60 cage with ASE molecular dynamics.

Potential = a base ASE calculator (on the cluster: the trained NequIP model;
for tests: :func:`toy_potential`) plus :class:`ZBLCorrection`, a switched ZBL
repulsion for close pairs. The switch radii (full ZBL below 0.5 Angstrom, none
above 0.8 Angstrom) come from the all-electron DFT check
(``scripts/short_range_check.py``): ZBL is within 5 % of PBE below 0.5
Angstrom, and the DFT training set starts at 0.8 Angstrom.

The time step adapts so the fastest atom moves at most ``max_step_angstrom``
per step. The outcome is classified from the final geometry
(:func:`classify_outcome`). The projectile's charge state (N+) is not
represented by any potential: results describe a neutral N atom.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar

import numpy as np
import numpy.typing as npt

from alphaqchip.atomistics.ase_adapter import collision_system
from alphaqchip.atomistics.c60 import c60_positions
from alphaqchip.atomistics.interfaces import CollisionCondition, CollisionOutcome, CollisionResult
from alphaqchip.atomistics.short_range import (
    _ZBL_C,
    _ZBL_D,
    COULOMB_EV_ANGSTROM,
    smooth_switch,
)
from alphaqchip.core.constants import BOHR_RADIUS
from alphaqchip.core.enums import FidelityLevel, SourceType
from alphaqchip.core.provenance import Provenance

FloatArray = npt.NDArray[np.float64]
TERSOFF_1988 = "J. Tersoff, Phys. Rev. Lett. 61, 2879 (1988): empirical potential for carbon"


def _zbl_and_derivative(
    r: FloatArray, z1: FloatArray, z2: FloatArray
) -> tuple[FloatArray, FloatArray]:
    """ZBL pair energy (eV) and dE/dr (eV/Angstrom) for arrays of pairs."""
    a = 0.8854 * BOHR_RADIUS * 1e10 / (z1**0.23 + z2**0.23)  # universal screening length (A)
    x = r / a
    expo = np.exp(-np.outer(x, _ZBL_D))  # (pairs, 4)
    phi = expo @ _ZBL_C
    dphi = -(expo * _ZBL_D) @ _ZBL_C
    prefactor = COULOMB_EV_ANGSTROM * z1 * z2
    energy = prefactor * phi / r
    return energy, prefactor * (dphi / (a * r) - phi / r**2)


def _switch_derivative(r: FloatArray, r_inner: float, r_outer: float) -> FloatArray:
    t = np.clip((r - r_inner) / (r_outer - r_inner), 0.0, 1.0)
    return -(30 * t**2 - 60 * t**3 + 30 * t**4) / (r_outer - r_inner)


def _ase_calculator_base() -> Any:
    from ase.calculators.calculator import Calculator

    return Calculator


class ZBLCorrection(_ase_calculator_base()):  # type: ignore[misc]
    """E = sum over pairs of S(r) E_ZBL(r): full ZBL below r_inner, nothing above r_outer."""

    implemented_properties: ClassVar[list[str]] = ["energy", "forces"]

    def __init__(self, r_inner: float = 0.5, r_outer: float = 0.8, **kwargs: Any) -> None:
        super().__init__(**kwargs)
        if not 0 < r_inner < r_outer:
            raise ValueError("need 0 < r_inner < r_outer")
        self.r_inner, self.r_outer = r_inner, r_outer

    def calculate(
        self, atoms: Any = None, properties: Any = None, system_changes: Any = None
    ) -> None:
        from ase.calculators.calculator import all_changes
        from ase.neighborlist import neighbor_list

        super().calculate(atoms, properties or ["energy"], system_changes or all_changes)
        i, j, d, vec = neighbor_list("ijdD", self.atoms, self.r_outer)
        forces = np.zeros((len(self.atoms), 3))
        energy = 0.0
        if len(i):
            z = self.atoms.get_atomic_numbers().astype(float)
            e_zbl, de_zbl = _zbl_and_derivative(d, z[i], z[j])
            s = smooth_switch(d, self.r_inner, self.r_outer)
            ds = _switch_derivative(d, self.r_inner, self.r_outer)
            energy = 0.5 * float(np.sum(s * e_zbl))  # each pair appears twice
            du = s * de_zbl + ds * e_zbl
            np.add.at(forces, i, (du / d)[:, None] * vec)
        self.results = {"energy": energy, "free_energy": energy, "forces": forces}


class SubsetCalculator(_ase_calculator_base()):  # type: ignore[misc]
    """Evaluate ``calculator`` on the atoms of ``elements`` only (other atoms feel nothing)."""

    implemented_properties: ClassVar[list[str]] = ["energy", "forces"]

    def __init__(self, calculator: Any, elements: Iterable[str], **kwargs: Any) -> None:
        super().__init__(**kwargs)
        self.inner, self.elements = calculator, set(elements)

    def calculate(
        self, atoms: Any = None, properties: Any = None, system_changes: Any = None
    ) -> None:
        from ase.calculators.calculator import all_changes

        super().calculate(atoms, properties or ["energy"], system_changes or all_changes)
        mask = np.array([s in self.elements for s in self.atoms.get_chemical_symbols()])
        subset = self.atoms[mask]
        subset.calc = self.inner
        forces = np.zeros((len(self.atoms), 3))
        forces[mask] = subset.get_forces()
        energy = float(subset.get_potential_energy())
        self.results = {"energy": energy, "free_energy": energy, "forces": forces}


def _safe_tersoff() -> Any:
    """ASE's Tersoff with the bond-order derivative defined at zeta = 0.

    ASE evaluates (beta zeta)^(n-1) even for an atom with a single neighbour
    (zeta = 0, n < 1), which raises ZeroDivisionError once a collision knocks atoms
    loose. With no third neighbour the derivative multiplies d(zeta) = 0, so 0 is exact.
    """
    from ase.calculators.tersoff import Tersoff

    class SafeTersoff(Tersoff):
        def _calc_bij_d(self, zeta: float, beta: float, n: float) -> float:
            if zeta == 0.0:
                return 0.0
            return float(super()._calc_bij_d(zeta, beta, n))

    return SafeTersoff


def toy_potential() -> Any:
    """TOY: Tersoff carbon (cage) only; N interacts through the ZBL correction alone,
    so there is no N-C chemistry. Exercises the machinery, not the physics."""
    from ase.calculators.tersoff import TersoffParameters

    carbon = TersoffParameters(
        m=3.0, gamma=1.0, lambda3=0.0, c=38049.0, d=4.3484, h=-0.57058, n=0.72751,
        beta=1.5724e-7, lambda2=2.2119, B=346.7, R=1.95, D=0.15, lambda1=3.4879, A=1393.6,
    )  # fmt: skip
    return SubsetCalculator(_safe_tersoff()({("C", "C", "C"): carbon}), {"C"})


def incidence_angles(site_direction: FloatArray) -> tuple[float, float]:
    """(polar, azimuth) in degrees so a projectile starts on the side of ``site_direction``
    (a unit vector from the cage centre) and flies towards the centre through that site."""
    u = np.asarray(site_direction, dtype=float)
    u = u / np.linalg.norm(u)
    polar = float(np.degrees(np.arccos(np.clip(u[2], -1.0, 1.0))))
    azimuth = float(np.degrees(np.arctan2(u[1], u[0])) % 360.0)
    return polar, azimuth


@dataclass(frozen=True)
class OutcomeThresholds:
    bond_cutoff: float = 2.0  # C-C bond of a hot cage (Angstrom)
    nc_bond: float = 1.8  # N bonded to the cage
    inside_fraction: float = 0.8  # N inside if closer than this x cage radius
    escape_margin: float = 3.0  # N scattered if beyond cage radius + margin, moving out
    fragment_cluster: int = 55  # largest carbon cluster below this: fragmented


def _clusters(positions: FloatArray, cutoff: float) -> list[list[int]]:
    d = np.linalg.norm(positions[:, None] - positions[None], axis=-1)
    adjacency = d < cutoff
    seen, clusters = np.zeros(len(positions), dtype=bool), []
    for start in range(len(positions)):
        if seen[start]:
            continue
        stack, members, seen[start] = [start], [], True
        while stack:
            a = stack.pop()
            members.append(a)
            for b in np.where(adjacency[a] & ~seen)[0]:
                seen[b] = True
                stack.append(int(b))
        clusters.append(sorted(members))
    return sorted(clusters, key=len, reverse=True)


def classify_outcome(
    positions: FloatArray,
    velocities: FloatArray,
    projectile: int,
    cage: list[int],
    thresholds: OutcomeThresholds | None = None,
    initial_bonds: int = 90,
) -> tuple[CollisionOutcome, dict[str, float]]:
    """Outcome from the final geometry; ``details`` holds the quantities used."""
    t = thresholds or OutcomeThresholds()
    carbon = positions[cage]
    clusters = _clusters(carbon, t.bond_cutoff)
    main = clusters[0]
    centre = carbon[main].mean(axis=0)
    radius = float(np.linalg.norm(carbon[main] - centre, axis=1).mean())
    d = np.linalg.norm(carbon[:, None] - carbon[None], axis=-1)
    bonds = int(np.sum(np.triu(d < t.bond_cutoff, k=1)))
    offset = positions[projectile] - centre
    distance = float(np.linalg.norm(offset))
    radial_velocity = float(
        (velocities[projectile] - velocities[cage].mean(axis=0)) @ offset / max(distance, 1e-9)
    )
    min_nc = float(np.linalg.norm(carbon - positions[projectile], axis=1).min())
    details = {
        "largest_cluster": float(len(main)),
        "carbon_bonds": float(bonds),
        "broken_bonds": float(max(initial_bonds - bonds, 0)),
        "cage_radius": radius,
        "projectile_distance": distance,
        "projectile_radial_velocity": radial_velocity,
        "min_nc_distance": min_nc,
    }
    if len(main) < t.fragment_cluster:
        return CollisionOutcome.FRAGMENTED, details
    if len(main) < len(cage) or bonds < initial_bonds:
        return CollisionOutcome.CAGE_DAMAGED, details
    if distance < t.inside_fraction * radius:
        return CollisionOutcome.ENCAPSULATED, details
    if min_nc < t.nc_bond:
        return CollisionOutcome.EXOHEDRAL_BOUND, details
    if distance > radius + t.escape_margin and radial_velocity > 0:
        return CollisionOutcome.SCATTERED, details
    return CollisionOutcome.UNKNOWN, details


@dataclass
class ASEImplantationSimulator:
    """:class:`~alphaqchip.atomistics.interfaces.ImplantationSimulator` with ASE velocity Verlet."""

    calculator_factory: Callable[[], Any] | None
    label: str
    fidelity: FidelityLevel
    is_toy: bool
    r_inner: float = 0.5
    r_outer: float = 0.8
    max_step_angstrom: float = 0.02
    dt_max_fs: float = 0.5
    max_time_fs: float = 400.0
    cage_positions: FloatArray | None = None
    thresholds: OutcomeThresholds = field(default_factory=OutcomeThresholds)
    trajectory_dir: Path | None = None
    name: str = "ase_md"

    def simulate(self, condition: CollisionCondition) -> CollisionResult:
        from ase import Atoms, units
        from ase.calculators.mixing import SumCalculator
        from ase.md.verlet import VelocityVerlet

        cage = Atoms(
            "C60", positions=c60_positions() if self.cage_positions is None else self.cage_positions
        )
        atoms = collision_system(condition, cage=cage)
        projectile, cage_idx = len(atoms) - 1, list(range(len(atoms) - 1))
        zbl = ZBLCorrection(self.r_inner, self.r_outer)
        if self.calculator_factory is None:  # ZBL only (tests, hard-core toy)
            atoms.calc = zbl
        else:
            atoms.calc = SumCalculator([self.calculator_factory(), zbl])
        mass = atoms.get_masses()[projectile]

        def kinetic(index: int) -> float:
            v = atoms.get_velocities()[index]
            return float(0.5 * mass * v @ v)

        ke0, e0 = kinetic(projectile), atoms.get_total_energy()
        dyn = VelocityVerlet(atoms, timestep=self.dt_max_fs * units.fs)
        trajectory = None
        if self.trajectory_dir is not None:
            from ase.io import Trajectory

            self.trajectory_dir.mkdir(parents=True, exist_ok=True)
            path = (
                self.trajectory_dir
                / f"collision_{condition.seed}_{condition.impact_energy_eV:g}eV.traj"
            )
            trajectory = Trajectory(str(path), "w", atoms)
            dyn.attach(trajectory.write, interval=20)
        elapsed, steps = 0.0, 0
        while elapsed < self.max_time_fs:
            vmax = float(np.max(np.linalg.norm(atoms.get_velocities(), axis=1))) * units.fs
            dt = min(self.dt_max_fs, self.max_step_angstrom / max(vmax, 1e-12))
            dyn.dt = dt * units.fs
            dyn.run(1)
            elapsed, steps = elapsed + dt, steps + 1
            if steps % 50 == 0:
                outcome, _ = classify_outcome(
                    atoms.positions, atoms.get_velocities(), projectile, cage_idx, self.thresholds
                )
                if outcome is CollisionOutcome.SCATTERED and elapsed > 50.0:
                    break
        if trajectory is not None:
            trajectory.close()
        outcome, details = classify_outcome(
            atoms.positions, atoms.get_velocities(), projectile, cage_idx, self.thresholds
        )
        drift = float(atoms.get_total_energy() - e0)
        notes = (
            f"{self.label} + switched ZBL ({self.r_inner}-{self.r_outer} A); neutral N "
            f"(charge state not represented); {steps} steps, {elapsed:.0f} fs, "
            f"energy drift {drift:+.3g} eV"
        )
        provenance = (
            Provenance.toy(notes)
            if self.is_toy
            else Provenance(
                source_type=SourceType.SIMULATION,
                fidelity=self.fidelity,
                simulator=f"ASE velocity Verlet + {self.label}",
                notes=notes,
            )
        )
        return CollisionResult(
            condition=condition,
            outcome=outcome,
            final_projectile_distance_angstrom=details["projectile_distance"],
            energy_transfer_eV=ke0 - kinetic(projectile),
            broken_bonds=int(details["broken_bonds"]),
            trajectory_file=None if trajectory is None else str(path),
            provenance=provenance,
        )
