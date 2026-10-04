#!/usr/bin/env python
"""N + C60 training data for NequIP: configurations -> DFT inputs -> labels -> training config.

Steps (docs/roadmap.md, "Exact next step: NequIP"), each writing into one data
directory (default ``$ALPHAQCHIP_DATA/atomistics/nc60``):

    configs       configurations.extxyz (unlabelled) + manifest + summary
    qe-inputs     qe_frames/frame_NNNN.pwi + index.json; prints the SLURM command
    collect       labelled/labelled.extxyz + manifest (DFT) + failed.json
    train-config  splits/{train,val,test}.extxyz, audits, nequip_config.yaml

The DFT runs themselves happen on the cluster (experiment ``dft_label_nc60``).
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np

DEFAULT_DATA = Path(os.environ.get("ALPHAQCHIP_DATA", "data")) / "atomistics" / "nc60"
#: SSSP 1.3.0 PBE efficiency file names (alphaqchip.atomistics.dft_labels.SSSP_EFFICIENCY)
DEFAULT_PSEUDO = "C=C.pbe-n-kjpaw_psl.1.0.0.UPF,N=N.pbe-n-radius_5.UPF"


def _cage(source: str) -> tuple[np.ndarray | None, str]:
    if source == "hedberg":
        return None, "Hedberg et al. 1991 gas-phase electron diffraction (r66 1.401, r56 1.458 A)"
    from alphaqchip.atomistics.c60 import molecules_in_crystal
    from alphaqchip.databases.optimade import OptimadeClient

    structure, record = OptimadeClient("mp").structure(source)
    molecules = molecules_in_crystal(
        structure.lattice_vectors or [], np.array(structure.cartesian_site_positions),
        structure.species_at_sites or [],
    )  # fmt: skip
    _, positions = next(m for m in molecules if len(m[0]) == 60)
    return positions, f"molecule from {record.reference}"


def cmd_configs(args: argparse.Namespace) -> None:
    from alphaqchip.atomistics.nc60_configurations import write_configuration_set

    cage, source = _cage(args.cage)
    summary = write_configuration_set(
        args.data, cage=cage, cage_source=source, rattled_copies=args.rattled_copies,
        min_nc_distance=args.min_nc_distance, seed=args.seed,
    )  # fmt: skip
    print(json.dumps(summary, indent=2))


def _settings(args: argparse.Namespace):  # type: ignore[no-untyped-def]
    from alphaqchip.atomistics.dft_labels import QESettings

    pseudo = dict(item.split("=", 1) for item in args.pseudo.split(","))
    return QESettings(
        pseudopotentials=pseudo, ecutwfc_ry=args.ecutwfc, ecutrho_ry=args.ecutrho,
        dispersion="none" if args.no_dispersion else "d3bj",
    )  # fmt: skip


def cmd_qe_inputs(args: argparse.Namespace) -> None:
    from ase.io import read

    from alphaqchip.atomistics.dft_labels import write_qe_inputs

    frames = read(Path(args.data) / "configurations.extxyz", ":")
    paths = write_qe_inputs(frames, Path(args.data) / "qe_frames", _settings(args))
    print(f"{len(paths)} pw.x inputs in {Path(args.data) / 'qe_frames'}")
    print("submit (after checking a few tasks' walltime):")
    print(
        "  alphaqchip --profile hpc slurm-generate experiment=dft_label_nc60 "
        f"slurm.array=0-{len(paths) - 1}%20"
    )


def cmd_verify_pseudo(args: argparse.Namespace) -> None:
    from alphaqchip.atomistics.dft_labels import verify_pseudopotentials

    directory = args.dir or os.environ.get("ESPRESSO_PSEUDO")
    if not directory:
        raise SystemExit("set ESPRESSO_PSEUDO or pass --dir")
    problems = verify_pseudopotentials(directory)
    if problems:
        raise SystemExit("pseudopotential check failed: " + "; ".join(problems))
    print(f"SSSP C and N files in {directory} match the expected MD5 sums")


def cmd_collect(args: argparse.Namespace) -> None:
    from alphaqchip.atomistics.dft_labels import collect_labels

    summary = collect_labels(
        Path(args.data) / "qe_frames", Path(args.data) / "labelled", _settings(args)
    )
    print(json.dumps(summary, indent=2))


def cmd_train_config(args: argparse.Namespace) -> None:
    from ase.io import read, write

    from alphaqchip.atomistics import nequip_adapter
    from alphaqchip.atomistics.datasets import audit_extxyz, split_indices

    root = Path(args.data)
    frames = read(root / "labelled" / "labelled.extxyz", ":")
    splits: dict[str, list[int]] = {"train": [], "val": [], "test": []}
    groups: dict[str, list[int]] = {}
    for i, atoms in enumerate(frames):
        groups.setdefault(str(atoms.info.get("config_type", "?")), []).append(i)
    for name, members in sorted(groups.items()):
        if name == "reference":  # isolated N and empty cage anchor the energy scale
            splits["train"] += members
            continue
        part = split_indices(len(members), (0.8, 0.1, 0.1), seed=args.seed)
        for key, local in part.items():
            splits[key] += [members[j] for j in local]
    out = root / "splits"
    out.mkdir(parents=True, exist_ok=True)
    for key, indices in splits.items():
        write(out / f"{key}.extxyz", [frames[i] for i in sorted(indices)], format="extxyz")
        audit = audit_extxyz(out / f"{key}.extxyz", required_species=("N", "C"))
        print(f"{key}: {audit.n_frames} frames, warnings: {audit.warnings or 'none'}")
    config = nequip_adapter.write_training_config(
        root / "nequip_config.yaml", train=out / "train.extxyz", val=out / "val.extxyz",
        test=out / "test.extxyz", species=["C", "N"], cutoff_angstrom=args.cutoff,
        max_epochs=args.epochs, num_layers=args.layers, num_features=args.features, l_max=2,
        zbl=False,  # switched ZBL is added at inference (scripts/short_range_check.py)
        model_dtype="float64",
    )  # fmt: skip
    print(f"NequIP config: {config}")
    print("train: alphaqchip --profile hpc slurm-generate experiment=nequip_fullerene")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", default=str(DEFAULT_DATA))
    sub = parser.add_subparsers(dest="step", required=True)
    p = sub.add_parser("configs")
    p.add_argument("--cage", default="hedberg", help="'hedberg' or a Materials Project id")
    p.add_argument("--rattled-copies", type=int, default=1)
    p.add_argument("--min-nc-distance", type=float, default=0.8)
    p.add_argument("--seed", type=int, default=0)
    p.set_defaults(func=cmd_configs)
    for name, func in (("qe-inputs", cmd_qe_inputs), ("collect", cmd_collect)):
        p = sub.add_parser(name)
        p.add_argument("--pseudo", default=DEFAULT_PSEUDO, help="element=file,...")
        p.add_argument("--ecutwfc", type=float, default=60.0)
        p.add_argument("--ecutrho", type=float, default=480.0)
        p.add_argument("--no-dispersion", action="store_true")
        p.set_defaults(func=func)
    p = sub.add_parser("verify-pseudo")
    p.add_argument("--dir", default=None, help="default: $ESPRESSO_PSEUDO")
    p.set_defaults(func=cmd_verify_pseudo)
    p = sub.add_parser("train-config")
    p.add_argument("--cutoff", type=float, default=5.0)
    p.add_argument("--epochs", type=int, default=1000)
    p.add_argument("--layers", type=int, default=4)
    p.add_argument("--features", type=int, default=64)
    p.add_argument("--seed", type=int, default=0)
    p.set_defaults(func=cmd_train_config)
    args = parser.parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
