"""N + C60 data pipeline: cage geometry, configurations, DFT inputs/collection, ZBL check."""

import json
from pathlib import Path

import numpy as np
import pytest

from alphaqchip.atomistics.ase_adapter import ideal_c60_positions
from alphaqchip.atomistics.c60 import (
    BOND_56,
    BOND_66,
    bond_lengths,
    c60_positions,
    cage_radius,
    molecules_in_crystal,
)
from alphaqchip.atomistics.short_range import zbl_comparison, zbl_valid_radius


# ------------------------------------------------------------------ geometry
def test_two_bond_length_cage_is_exact() -> None:
    pos = c60_positions(1.401, 1.458)
    bonds = bond_lengths(pos)
    assert len(bonds) == 90
    assert np.sum(np.isclose(bonds, 1.401, atol=1e-9)) == 30  # 6:6, one per icosahedron edge
    assert np.sum(np.isclose(bonds, 1.458, atol=1e-9)) == 60  # 5:6, pentagon edges
    assert BOND_66.provenance.reference and BOND_56.unit == "angstrom"
    same = np.array(sorted(map(tuple, c60_positions(1.42, 1.42))))
    ideal = np.array(sorted(map(tuple, np.round(ideal_c60_positions(1.42), 12))))
    assert np.allclose(same, ideal)  # equal bonds reproduce the template
    assert cage_radius(pos) == pytest.approx(3.562, abs=1e-3)


def test_molecule_unwrapped_across_periodic_boundary() -> None:
    cage = c60_positions() + np.array([9.5, 0.0, 0.0])  # straddles x = 10 in a 10 A cell
    cell = np.diag([10.0, 30.0, 30.0])
    wrapped = cage.copy()
    wrapped[:, 0] %= 10.0
    molecules = molecules_in_crystal(cell, wrapped, ["C"] * 60)
    assert len(molecules) == 1 and len(molecules[0][0]) == 60
    assert len(bond_lengths(molecules[0][1])) == 90


# ------------------------------------------------------------ configurations
def test_configuration_set_covers_paths_and_respects_contact_limit(tmp_path: Path) -> None:
    pytest.importorskip("ase")
    from alphaqchip.atomistics.nc60_configurations import (
        cage_sites,
        generate_configurations,
        write_configuration_set,
    )

    sites = cage_sites(c60_positions())
    radii = [sites[k].wall_radius for k in ("hexagon", "pentagon", "bond_56", "atom")]
    assert radii == sorted(radii)  # ring centres lie inside bond midpoints and atoms
    frames = generate_configurations(n_endohedral=3, n_exohedral=3, rattled_copies=0, seed=1)
    kinds = {a.info["config_type"] for a in frames}
    assert kinds == {"approach", "endohedral", "exohedral", "reference"}
    with_n = [a for a in frames if a.info["config_type"] != "reference"]
    assert min(a.info["min_nc_distance"] for a in with_n) >= 0.8
    hexagon = [a for a in frames if a.info.get("site") == "hexagon"]
    assert any(abs(a.info["offset_from_wall"]) < 1e-9 for a in hexagon)  # barrier point kept
    assert all(a.pbc.all() for a in frames)
    summary = write_configuration_set(tmp_path, n_endohedral=2, n_exohedral=2, rattled_copies=0)
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["labels"]["method"] == "unknown" and summary["frames"] > 50


# ------------------------------------------------------------- DFT labels
def _settings():  # type: ignore[no-untyped-def]
    from alphaqchip.atomistics.dft_labels import QESettings

    return QESettings(pseudopotentials={"C": "C.UPF", "N": "N.UPF"})


def test_qe_inputs_set_spin_and_dispersion(tmp_path: Path) -> None:
    pytest.importorskip("ase")
    from alphaqchip.atomistics.dft_labels import QESettings, write_qe_inputs
    from alphaqchip.atomistics.nc60_configurations import generate_configurations

    frames = generate_configurations(n_endohedral=1, n_exohedral=0, rattled_copies=0)
    frames = [frames[0], frames[-2], frames[-1]]  # N + C60, empty cage, N atom
    paths = write_qe_inputs(frames, tmp_path, _settings())
    n_c60, cage, atom = (p.read_text() for p in paths)
    assert "nspin            = 2" in n_c60 and "starting_magnetization(2) = 0.6" in n_c60
    assert "nspin            = 1" in cage and "starting_magnetization" not in cage
    assert "vdw_corr         = 'dft-d3'" in n_c60 and "K_POINTS gamma" in atom
    assert "conv_thr         = 6.1e-08" in n_c60  # 1e-9 per atom x 61 atoms
    index = json.loads((tmp_path / "index.json").read_text())
    assert len(index["frames"]) == 3 and index["settings"]["ecutwfc_ry"] == 60.0
    with pytest.raises(ValueError, match="no pseudopotential"):
        write_qe_inputs(frames, tmp_path / "x", QESettings(pseudopotentials={"C": "C.UPF"}))


def test_collect_labels_keeps_failures_and_writes_dft_manifest(tmp_path: Path) -> None:
    pytest.importorskip("ase")
    from ase.calculators.singlepoint import SinglePointCalculator

    from alphaqchip.atomistics.dft_labels import collect_labels, write_qe_inputs
    from alphaqchip.atomistics.nc60_configurations import generate_configurations

    frames = generate_configurations(n_endohedral=1, n_exohedral=1, rattled_copies=0)[:3]
    write_qe_inputs(frames, tmp_path / "qe", _settings())

    def reader(path: Path):  # type: ignore[no-untyped-def]
        i = int(path.stem.split("_")[1])
        if i == 1:
            return None, "not_converged", "7.3.1"
        atoms = frames[i].copy()
        atoms.calc = SinglePointCalculator(atoms, energy=-1.0, forces=np.zeros((len(atoms), 3)))
        return atoms, "ok", "7.3.1"

    summary = collect_labels(tmp_path / "qe", tmp_path / "out", _settings(), reader=reader)
    assert summary == {"labelled": 2, "failed": 1, "qe_versions": ["7.3.1"]}
    manifest = json.loads((tmp_path / "out" / "manifest.json").read_text())
    assert manifest["labels"]["method"] == "dft" and "7.3.1" in manifest["labels"]["code"]
    assert manifest["labels"]["functional"] == "PBE-D3(BJ)"
    assert (
        json.loads((tmp_path / "out" / "failed.json").read_text())[0]["status"] == "not_converged"
    )


# ------------------------------------------------------------- short range
def test_zbl_valid_radius() -> None:
    rows = zbl_comparison([0.3, 0.4, 0.5, 0.6], [1.0, 1.0, 1.0, 1.0], 7, 6)
    assert [r["r_angstrom"] for r in rows] == [0.3, 0.4, 0.5, 0.6]
    synthetic = [
        {"r_angstrom": 0.4, "ratio": 1.01},
        {"r_angstrom": 0.5, "ratio": 0.97},
        {"r_angstrom": 0.6, "ratio": 0.82},
        {"r_angstrom": 0.7, "ratio": 0.98},  # agreement later does not extend the range
    ]
    assert zbl_valid_radius(synthetic, 0.05) == 0.5
    assert zbl_valid_radius(synthetic, 0.20) == 0.7


@pytest.mark.optional
def test_dimer_curve_h2() -> None:
    pytest.importorskip("pyscf")
    from alphaqchip.quantum_chemistry.pyscf_adapter import dimer_curve

    curve = dimer_curve(
        ("H", "H"), [0.5, 0.74, 1.0], multiplicity=1, atom_multiplicities=(2, 2), basis="def2-svp"
    )
    assert all(curve.converged)
    assert int(np.argmin(curve.interaction_eV)) == 1  # minimum near the H2 bond length
    assert -5.0 < min(curve.interaction_eV) < -4.0  # PBE binds H2 by ~4.5 eV


def test_pseudopotential_verification(tmp_path: Path) -> None:
    import hashlib

    from alphaqchip.atomistics.dft_labels import SSSP_EFFICIENCY, verify_pseudopotentials

    assert SSSP_EFFICIENCY["N"]["cutoff_rho_ry"] == 480.0  # the job uses the larger (N) cutoff
    (tmp_path / "C.UPF").write_text("carbon")
    (tmp_path / "N.UPF").write_text("nitrogen, edited")
    expected = {
        "C": {"filename": "C.UPF", "md5": hashlib.md5(b"carbon").hexdigest()},
        "N": {"filename": "N.UPF", "md5": hashlib.md5(b"nitrogen").hexdigest()},
        "O": {"filename": "O.UPF", "md5": "0"},
    }
    problems = verify_pseudopotentials(tmp_path, expected)
    assert problems == ["N: N.UPF MD5 differs from SSSP", f"O: {tmp_path / 'O.UPF'} missing"]


def test_qe_dimer_comparison_uses_relative_curves(tmp_path: Path) -> None:
    pytest.importorskip("ase")
    import importlib.util

    from ase.calculators.singlepoint import SinglePointCalculator

    spec = importlib.util.spec_from_file_location(
        "qe_dimer_validation", Path(__file__).parents[2] / "scripts" / "qe_dimer_validation.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    paths = module.write_inputs(tmp_path / "qe")
    assert len(paths) == len(module.DISTANCES)
    assert "vdw_corr" not in paths[0].read_text()  # plain PBE, as the all-electron curve
    ae = {0.6: 68.0, 0.8: 9.8, 1.2: -8.5, 1.4: -6.6}
    (tmp_path / "ae.json").write_text(
        json.dumps({"N-C": {"rows": [{"r_angstrom": r, "dft_eV": e} for r, e in ae.items()]}})
    )

    def reader(path: Path):  # type: ignore[no-untyped-def]
        i = int(path.stem.split("_")[1])
        r = module.DISTANCES[i]
        from ase import Atoms

        dimer = Atoms("NC", positions=[[0, 0, 0], [0, 0, r]])
        energy = -500.0 + ae.get(r, 0.0) + (0.3 if r == 0.6 else 0.0)  # offset cancels
        dimer.calc = SinglePointCalculator(dimer, energy=energy)
        return dimer, "ok", "7.3.1"

    rows = module.compare(tmp_path / "qe", tmp_path / "ae.json", reader=reader)
    by_r = {row["r_angstrom"]: row for row in rows}
    assert set(by_r) == {0.6, 0.8, 1.2, 1.4}
    assert by_r[0.8]["difference_eV"] == pytest.approx(0.0, abs=1e-9)
    assert by_r[0.6]["difference_eV"] == pytest.approx(0.3)
