import numpy as np
import pytest
from pydantic import ValidationError

from alphaqchip.atomistics.ase_adapter import ideal_c60_positions, projectile_speed_angstrom_per_fs
from alphaqchip.atomistics.datasets import split_indices
from alphaqchip.atomistics.interfaces import (
    CollisionCondition,
    StubImplantationSimulator,
    collision_grid,
)
from alphaqchip.atomistics.short_range import (
    COULOMB_EV_ANGSTROM,
    smooth_switch,
    zbl_energy,
    zbl_phi,
)
from alphaqchip.phonons.interfaces import vacf_dos
from alphaqchip.quantum_chemistry.interfaces import Geometry, SpinParameterRequest
from alphaqchip.quantum_chemistry.orca_adapter import OrcaBackend


def test_ideal_c60_geometry() -> None:
    pos = ideal_c60_positions(1.42)
    assert pos.shape == (60, 3)
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    neighbours = (np.abs(d - 1.42) < 1e-6).sum(axis=1)
    assert (neighbours == 3).all()
    radius = np.linalg.norm(pos, axis=1)
    assert np.allclose(radius, radius[0]) and radius[0] == pytest.approx(3.52, abs=0.02)


def test_collision_condition_validation() -> None:
    c = CollisionCondition(impact_energy_eV=50.0, impact_parameter_angstrom=0.5)
    assert np.linalg.norm(c.direction) == pytest.approx(1.0)
    with pytest.raises(ValidationError):
        CollisionCondition(impact_energy_eV=-1.0, impact_parameter_angstrom=0.0)
    with pytest.raises(ValidationError):
        CollisionCondition(impact_energy_eV=10.0, impact_parameter_angstrom=20.0)
    with pytest.raises(ValidationError):
        CollisionCondition(
            impact_energy_eV=10.0, impact_parameter_angstrom=0.0, vibrational_state="mode_resolved"
        )
    grid = collision_grid([20.0, 60.0], [0.0, 1.0], orientations=3)
    assert len(grid) == 12 and len({c.seed for c in grid}) == 12
    with pytest.raises(NotImplementedError):
        StubImplantationSimulator().simulate(c)


def test_projectile_speed() -> None:
    # 1 eV proton-mass particle: v = sqrt(2 E / m) = 1.384e4 m/s = 0.1384 Angstrom/fs
    assert projectile_speed_angstrom_per_fs(1.0, 1.007276) == pytest.approx(0.1384, rel=1e-3)


def test_zbl_limits_and_switch() -> None:
    assert float(zbl_phi(0.0)) == pytest.approx(1.0, abs=1e-3)
    r = np.array([1e-4, 0.01, 0.1, 0.5, 1.0])
    e = zbl_energy(r, 7, 6)
    assert np.all(np.diff(e) < 0)  # purely repulsive, monotonic
    # r -> 0: bare Coulomb repulsion Z1 Z2 e^2 / (4 pi eps0 r)
    assert float(e[0]) * 1e-4 == pytest.approx(COULOMB_EV_ANGSTROM * 42, rel=2e-3)
    s = smooth_switch(np.array([0.5, 1.0, 1.5, 2.0, 2.5]), 1.0, 2.0)
    np.testing.assert_allclose(s[[0, 1, 3, 4]], [1, 1, 0, 0])
    assert 0 < s[2] < 1


def test_vacf_dos_finds_oscillator_frequency() -> None:
    dt, f = 1e-15, 10e12  # 10 THz oscillator
    t = np.arange(4000) * dt
    v = np.cos(2 * np.pi * f * t)[:, None, None] * np.ones((1, 2, 3))
    freqs, dos = vacf_dos(v, dt)
    assert freqs[np.argmax(dos)] == pytest.approx(10.0, rel=0.01)


def test_dataset_split_is_deterministic() -> None:
    a, b = split_indices(100, seed=1), split_indices(100, seed=1)
    assert a == b
    assert len(a["train"]) == 80 and not set(a["train"]) & set(a["test"])


def test_dataset_audit_detects_missing_species(tmp_path) -> None:
    pytest.importorskip("ase")
    from ase import Atoms
    from ase.io import write

    from alphaqchip.atomistics.datasets import audit_extxyz

    frames = []
    for k in range(3):
        atoms = Atoms("C60", positions=ideal_c60_positions(1.42 + 0.01 * k))
        atoms.info["energy"] = -500.0 - k
        atoms.arrays["forces"] = np.zeros((60, 3))
        frames.append(atoms)
    path = tmp_path / "c60.extxyz"
    write(path, frames, format="extxyz")
    audit = audit_extxyz(path, required_species=("N",), close_contact_angstrom=1.0)
    assert audit.n_frames == 3 and audit.species_counts == {"C": 180}
    assert any("'N' absent" in w for w in audit.warnings)
    assert any("no close contacts" in w for w in audit.warnings)


def test_collision_system_with_ase() -> None:
    pytest.importorskip("ase")
    from alphaqchip.atomistics.ase_adapter import collision_system

    cond = CollisionCondition(
        impact_energy_eV=30.0, impact_parameter_angstrom=0.0, cage_temperature_K=300.0
    )
    atoms = collision_system(cond)
    assert len(atoms) == 61 and atoms.get_chemical_symbols()[-1] == "N"
    ke = atoms[-1:].get_kinetic_energy()
    assert ke == pytest.approx(30.0, rel=1e-6)


def test_orca_input_template() -> None:
    req = SpinParameterRequest(
        name="n_atom",
        geometry=Geometry(symbols=["N"], positions_angstrom=[(0.0, 0.0, 0.0)]),
        multiplicity=4,
        method="B3LYP",
        basis="EPR-III",
        hyperfine_nuclei=("N",),
    )
    text = OrcaBackend().render_input(req)
    assert "* xyz 0 4" in text and "%eprnmr" in text and "Nuclei = all N" in text
