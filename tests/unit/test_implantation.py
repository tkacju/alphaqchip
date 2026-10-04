"""Implantation simulator: switched ZBL correction, aiming, outcome classification, MD."""

import numpy as np
import pytest

from alphaqchip.atomistics.c60 import c60_positions
from alphaqchip.atomistics.interfaces import CollisionCondition, CollisionOutcome
from alphaqchip.atomistics.short_range import smooth_switch, zbl_energy
from alphaqchip.core.enums import FidelityLevel

pytest.importorskip("ase")

from ase import Atoms

from alphaqchip.atomistics.implantation import (
    ASEImplantationSimulator,
    ZBLCorrection,
    classify_outcome,
    incidence_angles,
)
from alphaqchip.atomistics.nc60_configurations import cage_sites


def test_zbl_correction_energy_and_forces() -> None:
    for r in (0.4, 0.6, 0.79, 0.9):
        pair = Atoms("CN", positions=[[0, 0, 0], [0, 0, r]])
        pair.calc = ZBLCorrection(0.5, 0.8)
        expected = float(zbl_energy(r, 6, 7) * smooth_switch(r, 0.5, 0.8))
        assert pair.get_potential_energy() == pytest.approx(expected, rel=1e-12, abs=1e-12)
    cluster = Atoms("C4N", positions=np.random.default_rng(2).uniform(0, 1.2, (5, 3)))
    cluster.calc = ZBLCorrection(0.5, 0.8)
    forces, h = cluster.get_forces(), 1e-5
    for i, k in ((0, 0), (2, 1), (4, 2)):
        shifted = cluster.positions.copy()
        shifted[i, k] += h
        cluster.positions = shifted
        e_plus = cluster.get_potential_energy()
        shifted[i, k] -= 2 * h
        cluster.positions = shifted
        e_minus = cluster.get_potential_energy()
        shifted[i, k] += h
        cluster.positions = shifted
        assert forces[i, k] == pytest.approx(-(e_plus - e_minus) / (2 * h), rel=1e-5, abs=1e-6)


def test_incidence_angles_aim_through_the_site() -> None:
    site = cage_sites(c60_positions())["hexagon"]
    polar, azimuth = incidence_angles(site.direction)
    condition = CollisionCondition(
        impact_energy_eV=10.0, impact_parameter_angstrom=0.0, polar_angle_deg=polar,
        azimuth_deg=azimuth,
    )  # fmt: skip
    assert np.allclose(condition.direction, -site.direction)  # flies in through the site


def _cage() -> np.ndarray:
    return c60_positions()


def _classify(n_position: np.ndarray, n_velocity=(0.0, 0.0, 0.0), cage=None):  # type: ignore[no-untyped-def]
    carbon = _cage() if cage is None else cage
    positions = np.vstack([carbon, n_position])
    velocities = np.zeros_like(positions)
    velocities[-1] = n_velocity
    return classify_outcome(positions, velocities, 60, list(range(60)))[0]


def test_outcome_classification() -> None:
    cage = _cage()
    top = cage[0] / np.linalg.norm(cage[0])
    assert _classify(np.zeros(3)) is CollisionOutcome.ENCAPSULATED
    assert _classify(cage[0] + 1.5 * top) is CollisionOutcome.EXOHEDRAL_BOUND
    assert _classify(12.0 * top, n_velocity=top) is CollisionOutcome.SCATTERED
    assert _classify(12.0 * top, n_velocity=-top) is CollisionOutcome.UNKNOWN  # still coming in
    knocked = cage.copy()
    knocked[0] += 6.0 * top
    assert _classify(np.zeros(3), cage=knocked) is CollisionOutcome.CAGE_DAMAGED
    shattered = cage.copy()
    shattered[:10] *= 4.0
    assert _classify(np.zeros(3), cage=shattered) is CollisionOutcome.FRAGMENTED


def test_zbl_only_md_bounce_conserves_energy() -> None:
    site = cage_sites(_cage())["atom"]
    polar, azimuth = incidence_angles(site.direction)
    condition = CollisionCondition(
        impact_energy_eV=5.0, impact_parameter_angstrom=0.0, polar_angle_deg=polar,
        azimuth_deg=azimuth, initial_separation_angstrom=5.5, vibrational_state="frozen",
        cage_temperature_K=0.0,
    )  # fmt: skip
    sim = ASEImplantationSimulator(
        None, label="ZBL only", fidelity=FidelityLevel.F0_EMPIRICAL, is_toy=True,
        max_time_fs=120.0, max_step_angstrom=0.01,
    )  # fmt: skip
    result = sim.simulate(condition)
    # Without a cage potential the struck carbon is free: a head-on elastic binary
    # collision hands it 4 m1 m2 / (m1 + m2)^2 of the energy (N 15 u, C 12 u: 98.8 %),
    # N keeps moving inwards slowly, and the carbon leaves the cage.
    assert result.outcome is CollisionOutcome.CAGE_DAMAGED
    kinematic = 4 * 15 * 12 / (15 + 12) ** 2
    assert result.energy_transfer_eV == pytest.approx(5.0 * kinematic, rel=0.02)
    assert result.provenance.contains_toy and "neutral N" in (result.provenance.notes or "")
    drift = float(result.provenance.notes.split("energy drift ")[1].split(" eV")[0])  # type: ignore[union-attr]
    assert abs(drift) < 0.01 * condition.impact_energy_eV


@pytest.mark.slow
def test_toy_potential_atom_hit_damages_cage() -> None:
    from alphaqchip.atomistics.implantation import toy_potential

    site = cage_sites(_cage())["atom"]
    polar, azimuth = incidence_angles(site.direction)
    condition = CollisionCondition(
        impact_energy_eV=40.0, impact_parameter_angstrom=0.0, polar_angle_deg=polar,
        azimuth_deg=azimuth, initial_separation_angstrom=6.0, vibrational_state="frozen",
        cage_temperature_K=0.0,
    )  # fmt: skip
    sim = ASEImplantationSimulator(
        toy_potential, label="TOY Tersoff", fidelity=FidelityLevel.F0_EMPIRICAL, is_toy=True,
        max_time_fs=150.0, max_step_angstrom=0.03,
    )  # fmt: skip
    result = sim.simulate(condition)
    assert result.outcome is CollisionOutcome.CAGE_DAMAGED and result.broken_bonds
