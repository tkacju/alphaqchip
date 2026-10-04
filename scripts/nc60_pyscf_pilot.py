#!/usr/bin/env python
"""Open-shell DFT pilot for N + C60 with PySCF (laptop): SCF recipe, spin state, barriers.

The parent project's earlier UKS attempt on N@C60 did not converge. This pilot
tests a recipe before the cluster labelling run: density fitting, a fragment
guess (closed-shell C60 density + N atom density, block-diagonal), DIIS with a
small level shift, and Newton (second-order) SCF as a fallback.

Points (rigid Hedberg-1991 cage, no relaxation, so barriers are upper bounds):
N at the cage centre, in the hexagon and pentagon planes (the wall crossings of
implantation), and 2 A outside a hexagon. Interaction energies are
E(N + C60) - E(C60) - E(N quartet) without counterpoise correction (def2-SVP
BSSE of a few 0.1 eV is expected).

Stages share a work directory, so the points can run as parallel processes
(PySCF wheels for macOS are single-threaded):

    python scripts/nc60_pyscf_pilot.py references --work DIR
    python scripts/nc60_pyscf_pilot.py point --work DIR --name centre   # one per point
    python scripts/nc60_pyscf_pilot.py collect --work DIR --out pilot.json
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


def _points() -> dict[str, np.ndarray]:
    sites = cage_sites(c60_positions())
    hexagon, pentagon = sites["hexagon"], sites["pentagon"]
    return {
        "centre": np.zeros(3),
        "hexagon_plane": hexagon.direction * hexagon.wall_radius,
        "pentagon_plane": pentagon.direction * pentagon.wall_radius,
        "hexagon_outside_2A": hexagon.direction * (hexagon.wall_radius + 2.0),
    }


def _molecule(args: argparse.Namespace, n_position: np.ndarray | None, spin: int) -> Any:
    from pyscf import gto

    cage = [("C", tuple(p)) for p in c60_positions()]
    atoms = cage if n_position is None else [*cage, ("N", tuple(n_position))]
    return gto.M(atom=atoms, basis=args.basis, spin=spin, verbose=0, max_memory=args.max_memory)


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
        "dm": np.asarray(mf.make_rdm1()),
    }
    if unrestricted:
        out["spin_square"] = float(mf.spin_square()[0])
    return out


def stage_references(args: argparse.Namespace) -> None:
    from pyscf import gto

    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    c60 = _scf(_molecule(args, None, 0), unrestricted=False, dm0=None, args=args)
    atom = _scf(
        gto.M(atom="N 0 0 0", basis=args.basis, spin=3, verbose=0),
        unrestricted=True, dm0=None, args=args,
    )  # fmt: skip
    np.save(work / "c60_dm.npy", c60.pop("dm"))
    np.save(work / "n_dm.npy", atom.pop("dm"))
    (work / "references.json").write_text(json.dumps({"C60": c60, "N_quartet": atom}, indent=2))
    print(
        f"C60 {c60['energy_hartree']:.6f} Ha ({c60['seconds']:.0f} s), converged {c60['converged']}"
    )
    print(f"N quartet {atom['energy_hartree']:.6f} Ha, <S^2> {atom['spin_square']:.3f}")


def _n_block(n_dm: np.ndarray, two_s: int) -> tuple[np.ndarray, np.ndarray]:
    """N atom alpha/beta densities with the spin density scaled from 3 to ``two_s`` electrons."""
    total, spin = n_dm[0] + n_dm[1], (n_dm[0] - n_dm[1]) * two_s / 3.0
    return (total + spin) / 2.0, (total - spin) / 2.0


def stage_point(args: argparse.Namespace) -> None:
    work = Path(args.work)
    refs = json.loads((work / "references.json").read_text())
    c60_dm, n_dm = np.load(work / "c60_dm.npy"), np.load(work / "n_dm.npy")
    position = _points()[args.name]
    mol = _molecule(args, position, spin=args.spin)
    n_cage = c60_dm.shape[0]
    dm_a, dm_b = np.zeros((mol.nao, mol.nao)), np.zeros((mol.nao, mol.nao))
    dm_a[:n_cage, :n_cage] = dm_b[:n_cage, :n_cage] = c60_dm / 2.0
    dm_a[n_cage:, n_cage:], dm_b[n_cage:, n_cage:] = _n_block(n_dm, args.spin)
    result = _scf(mol, unrestricted=True, dm0=(dm_a, dm_b), args=args)
    result.pop("dm")
    reference = refs["C60"]["energy_hartree"] + refs["N_quartet"]["energy_hartree"]
    record = {
        "name": args.name,
        "multiplicity": args.spin + 1,
        "n_position_angstrom": [float(x) for x in position],
        "min_nc_distance_angstrom": float(
            np.min(np.linalg.norm(c60_positions() - position, axis=1))
        ),
        "interaction_eV": (result["energy_hartree"] - reference) * HARTREE_EV,
        **result,
    }
    (work / f"point_{args.name}_m{args.spin + 1}.json").write_text(json.dumps(record, indent=2))
    print(
        f"{args.name} (2S+1={args.spin + 1}): E_int = {record['interaction_eV']:+.3f} eV, "
        f"<S^2> = {record['spin_square']:.3f}, {record['scf']}, converged {record['converged']}, "
        f"{record['seconds']:.0f} s"
    )


def stage_collect(args: argparse.Namespace) -> None:
    work = Path(args.work)
    report = {
        "method": f"{args.xc.upper()}/{args.basis}, DF {args.auxbasis}, grid level "
        f"{args.grid_level}, rigid cage (Hedberg 1991), no counterpoise",
        "references": json.loads((work / "references.json").read_text()),
        "points": [json.loads(p.read_text()) for p in sorted(work.glob("point_*.json"))],
    }
    Path(args.out).write_text(json.dumps(report, indent=2))
    for p in report["points"]:
        print(
            f"{p['name']:20s} 2S+1={p['multiplicity']}  E_int {p['interaction_eV']:+8.3f} eV  "
            f"<S^2> {p['spin_square']:.3f}  min N-C {p['min_nc_distance_angstrom']:.2f} A  "
            f"{p['scf']}  converged={p['converged']}"
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=["references", "point", "collect"])
    parser.add_argument("--work", required=True)
    parser.add_argument("--name", choices=sorted(_points()), default="centre")
    parser.add_argument("--spin", type=int, default=3, help="2S: 3 = quartet, 1 = doublet")
    parser.add_argument("--out", default="nc60_pyscf_pilot.json")
    parser.add_argument("--basis", default="def2-svp")
    parser.add_argument("--auxbasis", default="def2-universal-jkfit")
    parser.add_argument("--xc", default="pbe")
    parser.add_argument("--grid-level", type=int, default=2)
    parser.add_argument("--max-cycle", type=int, default=60)
    parser.add_argument("--max-memory", type=int, default=1500, help="MB per process")
    args = parser.parse_args(argv)
    stages = {"references": stage_references, "point": stage_point, "collect": stage_collect}
    stages[args.stage](args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
