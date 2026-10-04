#!/usr/bin/env python
"""NequIP pipeline smoke test on a TOY N + C60 dataset (labels: ASE EMT, not physics).

Checks the whole chain the HPC run will use - dataset files and manifest,
audit, training config for the installed NequIP, ``nequip-train``, loading the
checkpoint as an ASE calculator, accuracy against trivial baselines, NVE
molecular dynamics, ``nequip-compile`` (AOTInductor) and the compiled model -
on a laptop CPU in about a minute. The numbers say whether the machinery
works; they say nothing about N + C60 physics.

    python scripts/nequip_smoke_test.py --out "$ALPHAQCHIP_SCRATCH/nequip_smoke"

Writes ``smoke_report.json`` in the output directory; exits 1 if a stage fails
or the model does not beat the trivial baselines.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.atomistics import nequip_adapter
from alphaqchip.atomistics.ase_adapter import thermalize
from alphaqchip.atomistics.datasets import audit_extxyz
from alphaqchip.atomistics.toy_nc60 import write_toy_dataset

BANNER = "TOY / NOT PHYSICAL: ASE EMT labels for N + C60 (pipeline smoke test)"


def _run(cmd: list[str], log: Path) -> float:
    start = time.perf_counter()
    with log.open("w") as handle:
        result = subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=False)
    if result.returncode != 0:
        tail = "\n".join(log.read_text().splitlines()[-15:])
        raise RuntimeError(f"{cmd[0]} failed (exit {result.returncode}); log {log}:\n{tail}")
    return time.perf_counter() - start


def _score(calc: Any, frames: list[Any]) -> dict[str, float]:
    energy, forces = [], []
    for atoms in frames:
        copy = atoms.copy()
        copy.calc = calc
        energy.append(abs(copy.get_potential_energy() - atoms.get_potential_energy()) / len(atoms))
        forces.append(float(np.abs(copy.get_forces() - atoms.get_forces()).mean()))
    return {
        "energy_mae_eV_per_atom": float(np.mean(energy)),
        "force_mae_eV_per_A": float(np.mean(forces)),
    }


def _md(calc: Any, atoms: Any, steps: int) -> dict[str, float]:
    from ase import units
    from ase.md.verlet import VelocityVerlet

    atoms = atoms.copy()
    atoms.calc = calc
    thermalize(atoms, 300.0, np.random.default_rng(0))
    dynamics = VelocityVerlet(atoms, 0.5 * units.fs)
    e0, start = atoms.get_total_energy(), time.perf_counter()
    dynamics.run(steps)
    return {
        "steps": steps,
        "timestep_fs": 0.5,
        "total_energy_drift_eV": float(atoms.get_total_energy() - e0),
        "ms_per_step": (time.perf_counter() - start) / steps * 1e3,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    scratch = os.environ.get("ALPHAQCHIP_SCRATCH", "scratch")
    parser.add_argument("--out", default=str(Path(scratch) / "nequip_smoke"))
    parser.add_argument("--epochs", type=int, default=40)
    parser.add_argument("--md-steps", type=int, default=200)
    parser.add_argument(
        "--zbl", action="store_true", help="add the ZBL prior (hurts on EMT labels)"
    )
    parser.add_argument("--skip-compile", action="store_true")
    args = parser.parse_args(argv)
    if not nequip_adapter.is_available():
        print('NequIP is not installed: pip install -e ".[nequip]"', file=sys.stderr)
        return 2
    from ase.io import read

    out = Path(args.out).resolve()
    if out.exists():
        shutil.rmtree(out)
    report: dict[str, Any] = {"banner": BANNER, "nequip": nequip_adapter.version()}
    print(BANNER)

    paths = write_toy_dataset(out / "data", seed=0)
    audit = audit_extxyz(paths["train"], required_species=("N", "C"), close_contact_angstrom=1.0)
    report["dataset"] = {
        "frames": {k: len(read(paths[k], ":")) for k in ("train", "val", "test")},
        "min_distance_A": audit.min_interatomic_distance_angstrom,
        "audit_warnings": audit.warnings,
    }

    config = nequip_adapter.write_training_config(
        out / "config" / "smoke.yaml",
        train=paths["train"],
        val=paths["val"],
        test=paths["test"],
        species=["C", "N"],
        max_epochs=args.epochs,
        num_layers=2,
        num_features=16,
        accelerator="cpu",
        zbl=args.zbl,
    )
    train_dir = out / "train"
    command = nequip_adapter.training_command(config, [f"hydra.run.dir={train_dir}"])
    report["train_seconds"] = _run(command, out / "train.log")
    checkpoint = train_dir / "best.ckpt"

    test_frames, train_frames = read(paths["test"], ":"), read(paths["train"], ":")
    mean_energy = np.mean([a.get_potential_energy() / len(a) for a in train_frames])
    report["baselines"] = {
        "mean_energy_mae_eV_per_atom": float(
            np.mean(
                [abs(mean_energy * len(a) - a.get_potential_energy()) / len(a) for a in test_frames]
            )
        ),
        "zero_force_mae_eV_per_A": float(
            np.mean([np.abs(a.get_forces()).mean() for a in test_frames])
        ),
    }
    models = {"checkpoint": checkpoint}
    if not args.skip_compile:
        compiled = out / "nc60_toy.nequip.pt2"
        compile_cmd = [
            "nequip-compile", "--mode", "aotinductor", "--device", "cpu", "--target", "ase",
            str(checkpoint), str(compiled),
        ]  # fmt: skip
        report["compile_seconds"] = _run(compile_cmd, out / "compile.log")
        models["compiled"] = compiled
    for label, path in models.items():
        start = time.perf_counter()
        calc = nequip_adapter.load_calculator(path, device="cpu")
        report[label] = {
            "load_seconds": time.perf_counter() - start,
            **_score(calc, test_frames),
            "md": _md(calc, test_frames[0], args.md_steps),
        }
    learned = (
        report["checkpoint"]["energy_mae_eV_per_atom"]
        < report["baselines"]["mean_energy_mae_eV_per_atom"]
        and report["checkpoint"]["force_mae_eV_per_A"]
        < report["baselines"]["zero_force_mae_eV_per_A"]
    )
    report["learned_beyond_baselines"] = learned
    (out / "smoke_report.json").write_text(json.dumps(report, indent=2, default=str))
    print(json.dumps(report, indent=2, default=str))
    return 0 if learned else 1


if __name__ == "__main__":
    raise SystemExit(main())
