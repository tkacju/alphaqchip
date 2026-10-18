#!/usr/bin/env python
"""Ab initio NV- hyperfine tensors (replaces the point-dipole model of Phases III-IV).

Subcommands:

* ``relax``  C3v-constrained relaxation of the NV core (nitrogen, the three carbons next to the
             vacancy and the three carbons bonded to the nitrogen) in a small cluster, all other
             atoms fixed at ideal lattice positions; UKS analytic gradients, BFGS on the five
             symmetric coordinates. Writes ``core_relaxation_<xc>.json``.
* ``scf``    a single point on a cluster of the given radius (optionally with the relaxed core),
             then full tensors of every lattice atom and the spin density on the DFT grid.
             Writes ``<tag>.json`` and ``<tag>_spin_grid.npz``.

Validation targets (``configs/evidence/nv_diamond.yaml``): Felton et al., PRB 79, 075203 (2009):
first-shell 13C A_par 198.2 / A_perp 120.8 MHz (principal axes); 14N A_par -2.14 / A_perp
-2.70 MHz (NV axis).

    PYTHONPATH=src python scripts/real_nv_hyperfine.py relax --radius 3.6
    PYTHONPATH=src python scripts/real_nv_hyperfine.py scf --radius 3.6 --tag c33_b3lyp_ideal
    PYTHONPATH=src python scripts/real_nv_hyperfine.py scf --radius 5.0 \
        --core results/real_physics/nv_dft/core_relaxation_b3lyp.json
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.quantum_chemistry import nv_cluster as nc

OUT = Path("results/real_physics/nv_dft")
BOHR_PER_ANG = nc.ANGSTROM_TO_BOHR


# --------------------------------------------------------------------- core groups
def core_groups(cl: nc.Cluster) -> dict[str, list[int]]:
    pos = cl.positions
    r = np.linalg.norm(pos, axis=1)
    n_idx = [k for k, s in enumerate(cl.symbols) if s == "N"]
    assert len(n_idx) == 1
    n = n_idx[0]
    first = [k for k, s in enumerate(cl.symbols) if s == "C" and abs(r[k] - nc.CC_BOND) < 0.05]
    dn = np.linalg.norm(pos - pos[n], axis=1)
    n_nb = [k for k, s in enumerate(cl.symbols) if s == "C" and abs(dn[k] - nc.CC_BOND) < 0.05]
    assert len(first) == 3, first
    assert len(n_nb) == 3, n_nb
    return {"N": [n], "C_vac": first, "C_N": n_nb}


def apply_core(cl: nc.Cluster, params: dict[str, list[float]]) -> nc.Cluster:
    """Displace the core groups by (radial in-plane, z) in Angstrom (N: z only). A capping
    hydrogen of a displaced atom moves with it (only the small clusters have such caps)."""
    groups = core_groups(cl)
    pos = cl.positions.copy()
    h_idx = [j for j, s in enumerate(cl.symbols) if s == "H"]
    for name, idx in groups.items():
        d_rho, d_z = params.get(name, [0.0, 0.0])
        for k in idx:
            rho = cl.positions[k, :2]
            nr = float(np.linalg.norm(rho))
            e_rho = np.r_[rho / nr, 0.0] if nr > 1e-6 else np.zeros(3)
            shift = d_rho * e_rho + d_z * np.array([0.0, 0.0, 1.0])
            pos[k] = pos[k] + shift
            for j in h_idx:
                if np.linalg.norm(cl.positions[j] - cl.positions[k]) < 1.2:
                    pos[j] = pos[j] + shift
    return nc.Cluster(list(cl.symbols), pos, cl.lattice.copy(), cl.radius)


def _vec_to_params(x: np.ndarray) -> dict[str, list[float]]:
    return {"N": [0.0, float(x[0])], "C_vac": [float(x[1]), float(x[2])],
            "C_N": [float(x[3]), float(x[4])]}


# --------------------------------------------------------------------- relax
def relax(args: argparse.Namespace) -> None:
    from scipy.optimize import minimize

    base = nc.nv_cluster(args.radius)
    groups = core_groups(base)
    history: list[dict[str, Any]] = []
    state: dict[str, Any] = {"dm": None}
    t0 = time.time()

    def energy_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        cl = apply_core(base, _vec_to_params(x))
        mol = nc.build_mol(cl, near_radius=4.5, max_memory=args.max_memory)
        res = nc.run_uks(mol, xc=args.xc, density_fit=True, conv_tol=1e-9, dm0=state["dm"],
                         verbose=0)
        state["dm"] = (res.dm_a, res.dm_b)
        g = res.mf.nuc_grad_method().kernel() * BOHR_PER_ANG  # Hartree / Angstrom
        grad = np.zeros(5)
        grad[0] = g[groups["N"][0], 2]
        for k in groups["C_vac"]:
            rho = cl.positions[k, :2] / np.linalg.norm(cl.positions[k, :2])
            grad[1] += g[k, :2] @ rho
            grad[2] += g[k, 2]
        for k in groups["C_N"]:
            rho = cl.positions[k, :2] / np.linalg.norm(cl.positions[k, :2])
            grad[3] += g[k, :2] @ rho
            grad[4] += g[k, 2]
        history.append({"x": x.tolist(), "energy": res.energy, "grad": grad.tolist(),
                        "converged": res.converged, "elapsed_s": time.time() - t0})
        print(f"E={res.energy:.8f} x={np.round(x, 4)} |g|={np.linalg.norm(grad):.2e} "
              f"t={time.time() - t0:.0f}s", flush=True)
        return res.energy, grad

    sol = minimize(energy_grad, np.zeros(5), jac=True, method="BFGS",
                   options={"gtol": args.gtol, "maxiter": 25})
    out = {
        "what": "C3v-constrained relaxation of the NV- core in an H-terminated cluster",
        "cluster": base.formula(), "radius_A": args.radius, "xc": args.xc,
        "coordinates": "N: z; C_vac (3 carbons next to the vacancy): radial, z; "
                       "C_N (3 carbons bonded to N): radial, z; Angstrom, NV frame",
        "params": _vec_to_params(sol.x), "energy_hartree": float(sol.fun),
        "gradient_norm": float(np.linalg.norm(sol.jac)), "iterations": int(sol.nit),
        "success": bool(sol.success), "message": str(sol.message), "history": history,
        "seconds": time.time() - t0,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"core_relaxation_{args.xc}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("params", "energy_hartree", "gradient_norm",
                                          "success")}, indent=1))


# --------------------------------------------------------------------- scf
def scf(args: argparse.Namespace) -> None:
    cl = nc.nv_cluster(args.radius)
    core = None
    if args.core:
        core = json.loads(Path(args.core).read_text())
        cl = apply_core(cl, core["params"])
    tag = args.tag or f"c{cl.n_carbon}_{args.xc}{'_relaxed' if core else '_ideal'}"
    OUT.mkdir(parents=True, exist_ok=True)
    mol = nc.build_mol(cl, near_radius=args.near_radius, near_basis=args.near_basis,
                       far_basis=args.far_basis, max_memory=args.max_memory)
    print(f"{tag}: {cl.formula()} nao={mol.nao}", flush=True)
    res = nc.run_uks(mol, xc=args.xc, density_fit=True, conv_tol=1e-8,
                     chkfile=str(OUT / f"{tag}.chk"), verbose=4)
    print(f"SCF converged={res.converged} E={res.energy:.8f} <S2>={res.s2:.4f} "
          f"{res.seconds:.0f}s", flush=True)
    tens = nc.atom_tensors(res, cl)
    grid = nc.spin_grid(res)
    np.savez_compressed(OUT / f"{tag}_spin_grid.npz", coords=grid.coords,
                        weighted_rho=grid.weighted_rho, two_s=grid.two_s,
                        atoms_nm=cl.positions / 10.0)
    groups = core_groups(cl)
    first = [t for t in tens if t.index in groups["C_vac"]]
    nitro = next(t for t in tens if t.index in groups["N"])
    pv = nc.principal_values(first[0].a())
    out = {
        "what": "ab initio hyperfine tensors of NV- (H = S.A.I, Hz, NV frame: z along the NV "
                "axis, x along [1-10]); 13C for carbon, 14N for nitrogen",
        "method": res.method, "cluster": cl.formula(), "radius_A": args.radius,
        "core_relaxation": core["params"] if core else None, "energy_hartree": res.energy,
        "converged": res.converged, "s2": res.s2, "scf_seconds": res.seconds,
        "spin_on_grid": grid.total(),
        "validation": {
            "first_shell_13C_principal_MHz": (pv / 1e6).tolist(),
            "first_shell_13C_A_iso_MHz": first[0].a_iso_hz / 1e6,
            "felton_2009_first_shell_MHz": {"A_par": 198.2, "A_perp": 120.8},
            "N14_Azz_MHz": nitro.a()[2, 2] / 1e6, "N14_Axx_MHz": nitro.a()[0, 0] / 1e6,
            "felton_2009_N14_MHz": {"A_par": -2.14, "A_perp": -2.70},
        },
        "sites": [{"index": t.index, "symbol": t.symbol, "position_nm": t.position_nm,
                   "a_iso_hz": t.a_iso_hz, "tensor_hz": t.tensor_hz,
                   "point_dipole_hz": t.point_dipole_hz} for t in tens],
    }
    (OUT / f"{tag}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out["validation"], indent=1), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("relax")
    r.add_argument("--radius", type=float, default=3.6)
    r.add_argument("--xc", default="b3lyp")
    r.add_argument("--gtol", type=float, default=5e-4)
    r.add_argument("--max-memory", type=int, default=2500)
    s = sub.add_parser("scf")
    s.add_argument("--radius", type=float, required=True)
    s.add_argument("--xc", default="b3lyp")
    s.add_argument("--core")
    s.add_argument("--tag")
    s.add_argument("--near-radius", type=float, default=4.5)
    s.add_argument("--near-basis", default="6-31g*")
    s.add_argument("--far-basis", default="6-31g")
    s.add_argument("--max-memory", type=int, default=3500)
    args = ap.parse_args()
    {"relax": relax, "scf": scf}[args.cmd](args)


if __name__ == "__main__":
    main()
