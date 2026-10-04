#!/usr/bin/env python
"""N -> C60 collision scan with the ASE implantation simulator.

Aims the projectile at surface sites (hexagon, pentagon, 6:6 / 5:6 bond, atom)
over a grid of impact energies and impact parameters, runs velocity-Verlet MD
with a switched ZBL short-range correction, classifies each outcome and writes
one JSON line per collision.

    python scripts/implantation_scan.py --potential toy --energies 15,60 --out toy_scan.jsonl
    python scripts/implantation_scan.py --potential model.nequip.pt2 \
        --label-manifest "$ALPHAQCHIP_DATA/atomistics/nc60/labelled/manifest.json" \
        --index "$SLURM_ARRAY_TASK_ID" --out "scan_$SLURM_ARRAY_TASK_ID.jsonl"

Results are TOY unless the potential was trained on DFT labels (stated by the
dataset manifest). ``toy`` = Tersoff carbon + ZBL-only N: no N-C chemistry.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

from alphaqchip.atomistics.c60 import c60_positions
from alphaqchip.atomistics.implantation import (
    ASEImplantationSimulator,
    incidence_angles,
    toy_potential,
)
from alphaqchip.atomistics.interfaces import CollisionCondition
from alphaqchip.atomistics.nc60_configurations import cage_sites
from alphaqchip.core.enums import FidelityLevel


def _floats(text: str) -> list[float]:
    return [float(x) for x in text.split(",") if x]


def build_grid(args: argparse.Namespace) -> list[tuple[str, CollisionCondition]]:
    sites = cage_sites(c60_positions())
    grid = []
    for site in args.sites.split(","):
        polar, azimuth = incidence_angles(sites[site].direction)
        for energy in _floats(args.energies):
            for b in _floats(args.impact):
                condition = CollisionCondition(
                    impact_energy_eV=energy, impact_parameter_angstrom=b,
                    polar_angle_deg=polar, azimuth_deg=azimuth,
                    initial_separation_angstrom=args.separation,
                    cage_temperature_K=args.temperature,
                    vibrational_state="thermal" if args.temperature > 0 else "frozen",
                    seed=args.seed,
                )  # fmt: skip
                grid.append((site, condition))
    return grid


def simulator(args: argparse.Namespace) -> ASEImplantationSimulator:
    common: dict[str, Any] = {"max_time_fs": args.max_time, "max_step_angstrom": args.max_step}
    if args.potential == "toy":
        return ASEImplantationSimulator(
            toy_potential, label="TOY Tersoff carbon (no N-C chemistry)",
            fidelity=FidelityLevel.F0_EMPIRICAL, is_toy=True, **common,
        )  # fmt: skip
    from alphaqchip.atomistics import nequip_adapter

    is_toy = True
    if args.label_manifest:
        manifest = json.loads(Path(args.label_manifest).read_text())
        is_toy = manifest["labels"]["method"] != "dft" or manifest["provenance"]["contains_toy"]
    else:
        print("no --label-manifest: results are marked TOY (training labels unknown)")
    path = args.potential
    return ASEImplantationSimulator(
        lambda: nequip_adapter.load_calculator(path, device=args.device),
        label=f"NequIP {nequip_adapter.version()} ({Path(path).name})",
        fidelity=FidelityLevel.F2_ML_POTENTIAL, is_toy=is_toy, **common,
    )  # fmt: skip


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--potential", default="toy", help="'toy' or a NequIP model file")
    parser.add_argument("--label-manifest", default=None)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--sites", default="hexagon,pentagon,atom")
    parser.add_argument("--energies", default="15,60", help="eV, comma separated")
    parser.add_argument("--impact", default="0", help="impact parameters (Angstrom)")
    parser.add_argument("--separation", type=float, default=8.0)
    parser.add_argument("--temperature", type=float, default=0.0, help="cage temperature (K)")
    parser.add_argument("--max-time", type=float, default=200.0, help="fs")
    parser.add_argument("--max-step", type=float, default=0.03, help="Angstrom per step")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--index", type=int, default=None, help="run one grid point (arrays)")
    parser.add_argument("--out", default="implantation_scan.jsonl")
    args = parser.parse_args(argv)

    grid = build_grid(args)
    if args.index is not None:
        grid = [grid[args.index]]
    sim = simulator(args)
    with Path(args.out).open("w") as handle:
        for site, condition in grid:
            start = time.perf_counter()
            result = sim.simulate(condition)
            row = {
                "site": site,
                "energy_eV": condition.impact_energy_eV,
                "impact_parameter_A": condition.impact_parameter_angstrom,
                "outcome": result.outcome.value,
                "energy_transfer_eV": result.energy_transfer_eV,
                "broken_bonds": result.broken_bonds,
                "final_distance_A": result.final_projectile_distance_angstrom,
                "toy": result.provenance.contains_toy,
                "notes": result.provenance.notes,
                "walltime_s": time.perf_counter() - start,
            }
            handle.write(json.dumps(row) + "\n")
            print(
                f"{site:8s} {row['energy_eV']:6.1f} eV b={row['impact_parameter_A']:.1f} A"
                f" -> {result.outcome.value:16s} dE={result.energy_transfer_eV:6.2f} eV"
                f" broken={result.broken_bonds} ({row['walltime_s']:.0f} s)"
            )
    print("TOY / NOT PHYSICAL" if sim.is_toy else "potential trained on DFT labels (F2)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
