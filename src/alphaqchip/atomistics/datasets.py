"""Atomistic datasets for ML potentials: manifests, audits and deterministic splits.

Before training (NequIP, MACE) every dataset gets a manifest stating who
produced the labels (DFT functional / code / version, or an ML potential) and
an audit that checks what the potential will be asked to do. For implantation
that means: are the projectile species present, and do the data sample close
contacts (minimum interatomic distances well below equilibrium bond lengths)?
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.provenance import Provenance

LARGE_FORCE_EV_PER_ANGSTROM = 50.0


class LabelSource(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    method: Literal[
        "dft", "high_level_qc", "ml_potential", "empirical_potential", "experiment", "unknown"
    ]
    code: str | None = None  # e.g. "VASP 6.4", "CP2K 2024.1", "MACE-MP-0"
    functional: str | None = None  # e.g. "PBE-D3(BJ)"
    basis_or_cutoff: str | None = None
    spin_polarized: bool | None = None
    charge: int | None = None
    notes: str | None = None


class DatasetManifest(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    name: str
    files: list[str] = Field(description="Paths relative to $ALPHAQCHIP_DATA.")
    labels: LabelSource
    energy_unit: str = "eV"
    force_unit: str = "eV/Angstrom"
    intended_use: str
    provenance: Provenance


class DatasetAudit(BaseModel):
    model_config = ConfigDict(frozen=True)
    path: str
    n_frames: int
    species_counts: dict[str, int]
    atoms_per_frame: list[int]
    periodic: bool
    has_energy: bool
    has_forces: bool
    energy_per_atom_eV: dict[str, float]
    energy_outlier_frames: list[int]
    max_force_eV_per_angstrom: float | None
    min_interatomic_distance_angstrom: float | None
    warnings: list[str]


def audit_extxyz(
    path: str | Path,
    *,
    required_species: tuple[str, ...] = (),
    close_contact_angstrom: float | None = None,
) -> DatasetAudit:
    """Audit an (ext)XYZ dataset with ASE (``pip install -e ".[atomistics]"``)."""
    try:
        from ase.io import read
    except ImportError as exc:
        raise ImportError('dataset audits need ASE: pip install -e ".[atomistics]"') from exc
    path = Path(path)
    warnings: list[str] = []
    if path.stat().st_size == 0:
        return DatasetAudit(
            path=str(path),
            n_frames=0,
            species_counts={},
            atoms_per_frame=[],
            periodic=False,
            has_energy=False,
            has_forces=False,
            energy_per_atom_eV={},
            energy_outlier_frames=[],
            max_force_eV_per_angstrom=None,
            min_interatomic_distance_angstrom=None,
            warnings=["file is empty"],
        )
    frames = read(path, index=":")
    species: Counter[str] = Counter()
    energies, forces_max, min_dist = [], [], []
    periodic = False
    for atoms in frames:
        species.update(atoms.get_chemical_symbols())
        periodic = periodic or bool(np.any(atoms.pbc))
        energy = _energy(atoms)
        if energy is not None:
            energies.append(energy / len(atoms))
        forces = _forces(atoms)
        if forces is not None:
            forces_max.append(float(np.max(np.linalg.norm(forces, axis=1))))
        if len(atoms) > 1:
            d = atoms.get_all_distances(mic=bool(np.any(atoms.pbc)))
            min_dist.append(float(np.min(d[np.triu_indices(len(atoms), 1)])))
    e = np.array(energies)
    outliers: list[int] = []
    stats: dict[str, float] = {}
    if e.size:
        med = float(np.median(e))
        mad = float(np.median(np.abs(e - med))) or 1e-12
        outliers = [int(i) for i in np.nonzero(np.abs(e - med) / (1.4826 * mad) > 8.0)[0]]
        stats = {"min": float(e.min()), "median": med, "max": float(e.max())}
        if outliers:
            warnings.append(
                f"{len(outliers)} frame(s) with energy per atom > 8 robust sigma from the median"
            )
    else:
        warnings.append("no energies found (training labels missing)")
    if not forces_max:
        warnings.append("no forces found")
    elif max(forces_max) > LARGE_FORCE_EV_PER_ANGSTROM:
        warnings.append(
            f"max |force| {max(forces_max):.3g} eV/Å > {LARGE_FORCE_EV_PER_ANGSTROM:g}: "
            "expected only for close-contact (implantation) frames; otherwise check units/labels"
        )
    for sp in required_species:
        if species.get(sp, 0) == 0:
            warnings.append(f"required species {sp!r} absent from the dataset")
    if close_contact_angstrom is not None and min_dist and min(min_dist) > close_contact_angstrom:
        warnings.append(
            f"no close contacts: minimum distance {min(min_dist):.2f} Å > "
            f"{close_contact_angstrom} Å; short-range (implantation) regime is not sampled"
        )
    return DatasetAudit(
        path=str(path),
        n_frames=len(frames),
        species_counts=dict(species),
        atoms_per_frame=sorted({len(a) for a in frames}),
        periodic=periodic,
        has_energy=bool(energies),
        has_forces=bool(forces_max),
        energy_per_atom_eV=stats,
        energy_outlier_frames=outliers,
        max_force_eV_per_angstrom=max(forces_max) if forces_max else None,
        min_interatomic_distance_angstrom=min(min_dist) if min_dist else None,
        warnings=warnings,
    )


def _energy(atoms: Any) -> float | None:
    for key in ("energy", "REF_energy", "dft_energy", "free_energy"):
        if key in atoms.info:
            return float(atoms.info[key])
    try:
        return float(atoms.get_potential_energy())
    except Exception:  # ASE raises various errors when no calculator/results exist
        return None


def _forces(atoms: Any) -> np.ndarray | None:
    for key in ("forces", "REF_forces", "dft_forces"):
        if key in atoms.arrays:
            return np.asarray(atoms.arrays[key])
    try:
        return np.asarray(atoms.get_forces())
    except Exception:  # no calculator results
        return None


def split_indices(
    n: int, fractions: tuple[float, float, float] = (0.8, 0.1, 0.1), seed: int = 0
) -> dict[str, list[int]]:
    """Deterministic train/validation/test split."""
    if abs(sum(fractions) - 1.0) > 1e-9:
        raise ValueError("fractions must sum to 1")
    order = np.random.default_rng(seed).permutation(n)
    n_train = round(fractions[0] * n)
    n_val = round(fractions[1] * n)
    return {
        "train": sorted(int(i) for i in order[:n_train]),
        "val": sorted(int(i) for i in order[n_train : n_train + n_val]),
        "test": sorted(int(i) for i in order[n_train + n_val :]),
    }


class LabelMismatchError(ValueError):
    """Training data from different label sources were about to be merged."""


def check_label_consistency(manifests: list[DatasetManifest], *, allow_mixed: bool = False) -> None:
    """Refuse to merge datasets whose labels come from different methods or DFT settings.

    Energies from different functionals, codes, pseudopotentials or Hubbard-U
    settings are not on a common scale; forces differ systematically too. Reuse
    external data (MPtrj, OMat24, Alexandria) for pre-training or foundation
    models, then fine-tune on one consistent label set - or re-label.
    """
    if allow_mixed or len(manifests) < 2:
        return
    keys = {
        (
            m.labels.method,
            m.labels.code,
            m.labels.functional,
            m.labels.basis_or_cutoff,
            m.labels.spin_polarized,
        )
        for m in manifests
    }
    if len(keys) > 1:
        names = ", ".join(m.name for m in manifests)
        raise LabelMismatchError(
            f"datasets {names} use different label sources {sorted(map(str, keys))}; "
            "fine-tune separately, re-label, or pass allow_mixed=True with per-source "
            "energy references"
        )


def element_subset(
    frames: list[Any], allowed: set[str], *, max_frames: int | None = None, seed: int = 0
) -> list[Any]:
    """Frames (ASE Atoms) whose species are all in ``allowed``; random subsample if requested."""
    selected = [a for a in frames if set(a.get_chemical_symbols()) <= allowed]
    if max_frames is not None and len(selected) > max_frames:
        order = np.random.default_rng(seed).permutation(len(selected))[:max_frames]
        selected = [selected[i] for i in sorted(order)]
    return selected


def subset_extxyz(
    src: str | Path,
    dst: str | Path,
    allowed: set[str],
    *,
    max_frames: int | None = None,
    seed: int = 0,
) -> int:
    """Write the element subset of an (ext)XYZ file, e.g. a converted MPtrj shard (needs ASE)."""
    try:
        from ase.io import read, write
    except ImportError as exc:
        raise ImportError('dataset subsets need ASE: pip install -e ".[atomistics]"') from exc
    loaded = read(src, index=":")
    frames_in = loaded if isinstance(loaded, list) else [loaded]
    frames = element_subset(frames_in, allowed, max_frames=max_frames, seed=seed)
    if frames:
        write(dst, frames, format="extxyz")
    return len(frames)
