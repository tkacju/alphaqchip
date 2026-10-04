"""Typed interfaces for implantation / encapsulation simulations (N+ + C60 -> N@C60).

Scope warning (also in docs/roadmap.md): a ground-state machine-learned
interatomic potential cannot describe charge transfer, neutralisation of the
N+ projectile, or electronic excitation during a keV-scale collision. Such
trajectories need a short-range repulsive correction (ZBL, see
:mod:`alphaqchip.atomistics.short_range`), training data that sample close
contacts, and an explicit statement of which charge state the potential
represents. ``CollisionCondition.charge_state`` is therefore carried as data,
but no implemented model uses it yet.
"""

from __future__ import annotations

from enum import StrEnum
from typing import Literal, Protocol, runtime_checkable

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, model_validator

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.core.provenance import Provenance


class CollisionCondition(BaseModel):
    """Initial conditions of one projectile-cage collision (all angles in degrees)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    projectile_element: str = "N"
    projectile_mass_number: int = 15
    charge_state: int = Field(default=1, description="Projectile charge (e.g. +1 for N+).")
    target: str = Field(default="C60", description="Cage identifier / structure name.")
    impact_energy_eV: float = Field(
        gt=0, description="Kinetic energy in the lab frame (cage at rest)."
    )
    impact_parameter_angstrom: float = Field(ge=0)
    polar_angle_deg: float = Field(
        default=0.0, ge=0, le=180, description="Incidence direction polar angle."
    )
    azimuth_deg: float = Field(default=0.0, ge=0, lt=360)
    cage_orientation_euler_zyz_deg: tuple[float, float, float] = (0.0, 0.0, 0.0)
    cage_temperature_K: float = Field(default=300.0, ge=0)
    vibrational_state: Literal["frozen", "thermal", "mode_resolved"] = "thermal"
    mode_amplitudes: dict[int, float] | None = Field(
        default=None, description="Normal-mode index -> amplitude (Angstrom), for mode_resolved."
    )
    initial_separation_angstrom: float = Field(default=12.0, gt=0)
    seed: int = 0

    @model_validator(mode="after")
    def _check(self) -> CollisionCondition:
        if self.vibrational_state == "mode_resolved" and not self.mode_amplitudes:
            raise ValueError("vibrational_state='mode_resolved' needs mode_amplitudes")
        if self.impact_parameter_angstrom >= self.initial_separation_angstrom:
            raise ValueError("impact parameter must be smaller than the initial separation")
        return self

    @property
    def direction(self) -> np.ndarray:
        """Unit vector of the projectile velocity (towards the cage centre)."""
        theta, phi = np.deg2rad(self.polar_angle_deg), np.deg2rad(self.azimuth_deg)
        return -np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


class CollisionOutcome(StrEnum):
    ENCAPSULATED = "encapsulated"  # endohedral complex formed, cage intact
    SCATTERED = "scattered"
    CAGE_DAMAGED = "cage_damaged"  # vacancy / opened cage
    FRAGMENTED = "fragmented"
    EXOHEDRAL_BOUND = "exohedral_bound"
    UNKNOWN = "unknown"


class CollisionResult(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    condition: CollisionCondition
    outcome: CollisionOutcome
    final_projectile_distance_angstrom: float | None = None
    energy_transfer_eV: float | None = None
    broken_bonds: int | None = None
    trajectory_file: str | None = None
    provenance: Provenance


@runtime_checkable
class ImplantationSimulator(Protocol):
    name: str
    fidelity: FidelityLevel

    def simulate(self, condition: CollisionCondition) -> CollisionResult: ...


class StubImplantationSimulator:
    """Placeholder that refuses to fabricate outcomes."""

    name = "stub"
    fidelity = FidelityLevel.F0_EMPIRICAL

    def simulate(self, condition: CollisionCondition) -> CollisionResult:
        raise NotImplementedError(
            "No implantation model is integrated yet. Planned: NequIP/MACE + ZBL blended potential "
            "with ASE molecular dynamics (see docs/roadmap.md, 'Implantation')."
        )


def collision_grid(
    energies_eV: list[float],
    impact_parameters_angstrom: list[float],
    *,
    polar_angles_deg: tuple[float, ...] = (0.0,),
    orientations: int = 1,
    base: CollisionCondition | None = None,
    seed: int = 0,
) -> list[CollisionCondition]:
    """Cartesian grid of conditions (random cage orientations), e.g. for a SLURM array."""
    rng = np.random.default_rng(seed)
    template = base or CollisionCondition(
        impact_energy_eV=energies_eV[0], impact_parameter_angstrom=0.0
    )
    out: list[CollisionCondition] = []
    for e in energies_eV:
        for b in impact_parameters_angstrom:
            for theta in polar_angles_deg:
                for k in range(orientations):
                    euler = (
                        (0.0, 0.0, 0.0)
                        if orientations == 1
                        else tuple(
                            float(x)
                            for x in (
                                rng.uniform(0, 360),
                                np.rad2deg(np.arccos(rng.uniform(-1, 1))),
                                rng.uniform(0, 360),
                            )
                        )
                    )
                    out.append(
                        template.model_copy(
                            update={
                                "impact_energy_eV": e,
                                "impact_parameter_angstrom": b,
                                "polar_angle_deg": theta,
                                "cage_orientation_euler_zyz_deg": euler,
                                "seed": seed + len(out) + k,
                            }
                        )
                    )
    return [CollisionCondition.model_validate(c.model_dump()) for c in out]
