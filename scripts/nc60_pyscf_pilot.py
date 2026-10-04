#!/usr/bin/env python
"""Open-shell DFT pilot for N + C60 with PySCF (laptop): SCF recipe, spin state, barriers.

The parent project's earlier UKS attempt on N@C60 did not converge. This pilot
tests a recipe before the cluster labelling run: density fitting, a fragment
guess (closed-shell C60 density + quartet N atom density, block-diagonal), DIIS
with a small level shift, and Newton (second-order) SCF as a fallback.

Points (rigid Hedberg-1991 cage, no relaxation, so barriers are upper bounds):
N at the cage centre, in the hexagon and pentagon planes (the wall crossings of
implantation), and 2 A outside a hexagon. Interaction energies are
E(N + C60) - E(C60) - E(N quartet) without counterpoise correction (def2-SVP
BSSE of a few 0.1 eV is expected). Results are appended to a JSON file after
every point.

    OMP_NUM_THREADS=4 python scripts/nc60_pyscf_pilot.py --out pilot.json
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.atomistics.c60 import c60_positions
from alphaqchip.atomistics.nc60_configurations import cage_sites

HARTREE_EV = 27.211386245988


def _scf(mol: Any, *, unrestricted: bool, dm0: Any, args: argparse.Namespace) -> dict[str, Any]:
    from pyscf import dft

    mf = (dft.UKS if unrestricted else dft.RKS)(mol).density_fit(auxbasis=args.auxbasis)
    mf.xc, mf.grids.level = args.xc, args.grid_level
    mf.max_cycle, mf.level_shift, mf.conv_tol = args.max_cycle, 0.1, 1e-7
    start = time.perf_counter()
    energy = mf.kernel(dm0=dm0)
    method = "DIIS"
    if not mf.converged:  # second-order SCF from where DIIS stopped
        mf = mf.newton()
        energy = mf.kernel(dm0=mf.make_rdm1())
        method = "DIIS -> Newton"
    out = {
        "energy_hartree": float(energy),
        "converged": bool(mf.converged),
        "scf": method,
        "seconds": time.perf_counter() - start,
        "dm": mf.make_rdm1(),
    }
    if unrestricted:
        out["spin_square"] = float(mf.spin_square()[0])
    return out


def main(argv: list[str] | None = None) -> int:
    from pyscf import gto, lib

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default="nc60_pyscf_pilot.json")
    parser.add_argument("--basis", default="def2-svp")
    parser.add_argument("--auxbasis", default="def2-universal-jkfit")
    parser.add_argument("--xc", default="pbe")
    parser.add_argument("--grid-level", type=int, default=2)
    parser.add_argument("--max-cycle", type=int, default=60)
    parser.add_argument("--max-memory", type=int, default=5000, help="MB")
    args = parser.parse_args(argv)
    out = Path(args.out)
    report: dict[str, Any] = {
        "method": f"{args.xc.upper()}/{args.basis}, DF {args.auxbasis}, grid level "
        f"{args.grid_level}, rigid cage (Hedberg 1991), no counterpoise",
        "threads": lib.num_threads(),
        "points": {},
    }

    def save() -> None:
        out.write_text(json.dumps(report, indent=2))

    def molecule(n_position: np.ndarray | None, spin: int) -> Any:
        cage = [("C", tuple(p)) for p in c60_positions()]
        atoms = cage if n_position is None else [*cage, ("N", tuple(n_position))]
        return gto.M(atom=atoms, basis=args.basis, spin=spin, verbose=0,
                     max_memory=args.max_memory)  # fmt: skip

    c60 = _scf(molecule(None, 0), unrestricted=False, dm0=None, args=args)
    atom = _scf(
        gto.M(atom="N 0 0 0", basis=args.basis, spin=3, verbose=0),
        unrestricted=True, dm0=None, args=args,
    )  # fmt: skip
    report["references"] = {
        "C60": {k: v for k, v in c60.items() if k != "dm"},
        "N_quartet": {k: v for k, v in atom.items() if k != "dm"},
    }
    save()
    print(f"C60 {c60['energy_hartree']:.6f} Ha ({c60['seconds']:.0f} s)")
    print(f"N quartet {atom['energy_hartree']:.6f} Ha")

    sites = cage_sites(c60_positions())
    points = {
        "centre": np.zeros(3),
        "hexagon_plane": sites["hexagon"].direction * sites["hexagon"].wall_radius,
        "pentagon_plane": sites["pentagon"].direction * sites["pentagon"].wall_radius,
        "hexagon_outside_2A": sites["hexagon"].direction * (sites["hexagon"].wall_radius + 2.0),
    }
    n_ao_cage = c60["dm"].shape[0]
    for name, position in points.items():
        mol = molecule(position, spin=3)
        dm_a = np.zeros((mol.nao, mol.nao))
        dm_b = np.zeros_like(dm_a)
        dm_a[:n_ao_cage, :n_ao_cage] = dm_b[:n_ao_cage, :n_ao_cage] = c60["dm"] / 2.0
        dm_a[n_ao_cage:, n_ao_cage:] = atom["dm"][0]
        dm_b[n_ao_cage:, n_ao_cage:] = atom["dm"][1]
        result = _scf(mol, unrestricted=True, dm0=(dm_a, dm_b), args=args)
        interaction = result["energy_hartree"] - c60["energy_hartree"] - atom["energy_hartree"]
        report["points"][name] = {
            "n_position_angstrom": [float(x) for x in position],
            "min_nc_distance_angstrom": float(
                np.min(np.linalg.norm(c60_positions() - position, axis=1))
            ),
            "interaction_eV": interaction * HARTREE_EV,
            **{k: v for k, v in result.items() if k != "dm"},
        }
        save()
        print(
            f"{name:20s} E_int = {interaction * HARTREE_EV:+8.3f} eV  <S^2> = "
            f"{result['spin_square']:.3f}  {result['scf']}  converged={result['converged']}  "
            f"({result['seconds']:.0f} s)"
        )
    return 0 if all(p["converged"] for p in report["points"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
