"""TOY N + C60 dataset for pipeline smoke tests (labels: ASE EMT, not physics).

ASE's EMT calculator carries parameters for C and N that ASE documents as not
meant for serious use. The energies and forces here exercise data handling,
NequIP/MACE training and ASE inference end to end; they carry no physical
meaning and must never be merged with DFT labels (the manifest's label source
makes :func:`~alphaqchip.atomistics.datasets.check_label_consistency` refuse it).

Every frame sits in a periodic vacuum box (default 20 Angstrom, as for a
plane-wave DFT calculation), so stresses are defined and compiled models can
be checked; with cutoffs <= 5 Angstrom periodic images do not interact.

Configurations:

* N@C60 with a thermal-like Gaussian rattle of every atom;
* exohedral N, 1.5-5 Angstrom outside the cage surface, random directions;
* N-C close contacts, 0.8-1.4 Angstrom from a cage atom (the region where a
  ZBL short-range term takes over).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.atomistics.ase_adapter import _require_ase, c60_atoms, endohedral_atoms
from alphaqchip.atomistics.datasets import DatasetManifest, LabelSource, split_indices
from alphaqchip.core.provenance import Provenance

TOY_LABELS = LabelSource(
    method="empirical_potential",
    code="ASE EMT",
    notes="TOY: ASE's EMT parameters for C and N are not meant for serious use",
)


def _unit_vectors(n: int, rng: np.random.Generator) -> np.ndarray:
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def toy_frames(
    n_endohedral: int = 20,
    n_exohedral: int = 30,
    n_contact: int = 10,
    *,
    rattle_angstrom: float = 0.05,
    box_angstrom: float = 20.0,
    seed: int = 0,
) -> list[Any]:
    """Labelled ASE ``Atoms`` (energy, forces in eV and eV/Angstrom from EMT)."""
    _require_ase()
    from ase.calculators.emt import EMT
    from ase.calculators.singlepoint import SinglePointCalculator

    rng = np.random.default_rng(seed)
    cage = c60_atoms()
    radius = float(np.linalg.norm(cage.positions, axis=1).mean())
    frames = []
    for _ in range(n_endohedral):
        atoms = endohedral_atoms("N")
        atoms.positions += rng.normal(scale=rattle_angstrom, size=atoms.positions.shape)
        atoms.info["config_type"] = "endohedral"
        frames.append(atoms)
    for direction, gap in zip(
        _unit_vectors(n_exohedral, rng), rng.uniform(1.5, 5.0, n_exohedral), strict=True
    ):
        atoms = c60_atoms()
        atoms.positions += rng.normal(scale=rattle_angstrom, size=atoms.positions.shape)
        atoms += endohedral_atoms("N")[-1:]
        atoms.positions[-1] = direction * (radius + gap)
        atoms.info["config_type"] = "exohedral"
        frames.append(atoms)
    for index, distance in zip(
        rng.integers(0, len(cage), n_contact), rng.uniform(0.8, 1.4, n_contact), strict=True
    ):
        atoms = c60_atoms()
        outward = atoms.positions[index] / np.linalg.norm(atoms.positions[index])
        atoms += endohedral_atoms("N")[-1:]
        atoms.positions[-1] = atoms.positions[index] + outward * distance
        atoms.info["config_type"] = "close_contact"
        frames.append(atoms)
    for atoms in frames:
        atoms.set_cell([box_angstrom] * 3)
        atoms.positions += box_angstrom / 2.0  # cage centre at the box centre
        atoms.pbc = True
        atoms.calc = EMT()
        energy, forces = atoms.get_potential_energy(), atoms.get_forces()
        atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces)
        atoms.info["label_source"] = "ASE EMT (TOY)"
    return frames


def write_toy_dataset(
    directory: str | Path,
    *,
    seed: int = 0,
    fractions: tuple[float, float, float] = (0.7, 0.15, 0.15),
    **frame_kwargs: Any,
) -> dict[str, Path]:
    """Write train/val/test extended-XYZ files and a manifest; returns their paths."""
    from ase.io import write

    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    frames = toy_frames(seed=seed, **frame_kwargs)
    split = split_indices(len(frames), fractions, seed=seed)
    paths = {}
    for name, indices in split.items():
        path = root / f"{name}.extxyz"
        write(path, [frames[i] for i in indices], format="extxyz")
        paths[name] = path
    manifest = DatasetManifest(
        name="toy_nc60_emt",
        files=[p.name for p in paths.values()],
        labels=TOY_LABELS,
        intended_use="pipeline smoke tests only (TOY / NOT PHYSICAL)",
        provenance=Provenance.toy("ASE EMT labels for N + C60; synthetic configurations"),
    )
    paths["manifest"] = root / "manifest.json"
    paths["manifest"].write_text(json.dumps(manifest.model_dump(mode="json"), indent=2))
    return paths
