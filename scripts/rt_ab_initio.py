"""Phase 3 (ab initio): can a laptop-scale DFT calculation predict a measured spin parameter of
N@C60 well enough to screen derivatives?

**Observable.** The isotropic 14N hyperfine coupling of N@C60, measured at 15.7 MHz (the 15N
value 22 MHz of the evidence base, scaled by gamma_14/gamma_15). The free atom's measured
10.45 MHz is a secondary reference that this session has not verified.

**Calculation.** The Fermi-contact term from the spin density at the nucleus,

    A_iso = (2 mu0 / 3) g_e mu_B g_N mu_N rho_s(R_N) / (2S h),

computed directly from the UKS density, because PySCF here has no property module.

**Convergence checks:**
- nitrogen basis: cc-pCVDZ, cc-pCVTZ and cc-pCVQZ, contracted and uncontracted;
- carbon basis: def2-SVP, then cc-pVDZ;
- functional: B3LYP, then PBE0;
- integration grid: level 3, then level 5.

**Prior result.** The 2026-10-07 run (scripts/dft_hyperfine.py) gave:
- free atom: B3LYP 7.02, TPSSh 10.68, BHandHLYP 10.89 MHz, against the measured 10.4509;
- N@C60, BHandHLYP/def2-SVP: 11.9 MHz, against the measured 15.8 (cage enhancement x1.09
  against x1.51).

Its conclusion was "not validated for cages". This run extends it with core-valence nitrogen
bases up to uncontracted cc-pCVQZ, to test whether the basis is the cause.

**Scope.** The C60 geometry is the Ih cage with the measured gas-phase bond lengths (1.458 and
1.401 Angstrom; Hedberg et al., Science 254, 410 (1991); secondary, not verified here); it is not
optimised. No T1 or T2 is inferred. Periodic defect DFT (NV, divacancy) needs Quantum ESPRESSO or
GPAW, which are not installed.

Output: results/rt_program/ab_initio.json.

    PYTHONPATH=src python scripts/rt_ab_initio.py
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

OUT = Path("results/rt_program")
MU0 = 4e-7 * math.pi
MU_B = 9.2740100783e-24
MU_N = 5.0507837461e-27
G_E = 2.00231930436
G_14N = 0.403761
H = 6.62607015e-34
A0 = 5.29177210903e-11
#: MHz per (spin density in bohr^-3) per unpaired-electron normalisation 2S = 1
FC_14N_MHZ = (2 * MU0 / 3) * G_E * MU_B * G_14N * MU_N / H / A0**3 / 1e6


def c60_geometry(single: float = 1.458, double: float = 1.401) -> np.ndarray:
    """Ih C60 (Angstrom) from the truncated icosahedron with two bond lengths: start from the
    vertices of an icosahedron, place atoms on each edge at fraction f from its vertex, then
    scale so the pentagon (single) and hexagon-hexagon (double) bonds have the given lengths."""
    phi = (1 + 5**0.5) / 2
    ico = []
    for s1, s2 in itertools.product((-1, 1), (-1, 1)):
        ico += [(0, s1, s2 * phi), (s1, s2 * phi, 0), (s2 * phi, 0, s1)]
    ico = np.array(ico, dtype=float)
    edges = [
        (i, j)
        for i in range(12)
        for j in range(i + 1, 12)
        if abs(np.linalg.norm(ico[i] - ico[j]) - 2.0) < 1e-6
    ]
    # atoms at fraction f along each icosahedron edge (edge length 2): the hexagon-hexagon
    # (double) bond is 2 (1 - 2f), the pentagon (single) bond 2f; their ratio fixes f
    r = double / single
    f = 1.0 / (2.0 + r)
    pts = []
    for i, j in edges:
        pts.append(ico[i] + f * (ico[j] - ico[i]))
        pts.append(ico[j] + f * (ico[i] - ico[j]))
    return np.asarray(np.array(pts) * (single / (2.0 * f)))


def fermi_contact(mol: Any, dm: Any, atom: int) -> float:
    coords = mol.atom_coord(atom).reshape(1, 3)
    ao = mol.eval_gto("GTOval_sph", coords)
    rho_s = float((ao @ (dm[0] - dm[1]) @ ao.T).ravel()[0])
    two_s = mol.spin
    return FC_14N_MHZ * rho_s / two_s


def run(
    atoms: list[tuple[str, tuple[float, float, float]]],
    basis: dict[str, Any],
    xc: str,
    grid: int,
    spin: int,
) -> dict[str, Any]:
    from pyscf import dft, gto

    t0 = time.time()
    mol = gto.M(
        atom=atoms, basis=basis, spin=spin, charge=0, unit="Angstrom", verbose=0, max_memory=2000
    )  # the 8 GB laptop swaps at the default (2026-10-07 pilot)
    mf = dft.UKS(mol).density_fit()
    mf.xc = xc
    mf.grids.level = grid
    mf.conv_tol = 1e-9
    mf.max_cycle = 200
    e = mf.kernel()
    dm = mf.make_rdm1()
    n_idx = next(i for i in range(mol.natm) if mol.atom_symbol(i) == "N")
    s2, _ = mf.spin_square()
    return {
        "energy_hartree": float(e),
        "converged": bool(mf.converged),
        "nao": int(mol.nao),
        "A_iso_14N_MHz": fermi_contact(mol, dm, n_idx),
        "S2": float(s2),
        "walltime_s": time.time() - t0,
    }


def main() -> None:
    from pyscf import gto, lib

    lib.num_threads(8)
    OUT.mkdir(parents=True, exist_ok=True)
    res: dict[str, Any] = {"fc_conversion_MHz_per_au": FC_14N_MHZ, "free_atom": {}, "nc60": {}}
    unc = gto.uncontract(gto.basis.load("cc-pcvtz", "N"))
    unc_q = gto.uncontract(gto.basis.load("cc-pcvqz", "N"))
    n_bases = {
        "cc-pcvdz": "cc-pcvdz",
        "cc-pcvtz": "cc-pcvtz",
        "unc-cc-pcvtz": unc,
        "cc-pcvqz": "cc-pcvqz",
        "unc-cc-pcvqz": unc_q,
    }
    for (name, b), xc in itertools.product(n_bases.items(), ("b3lyp", "pbe0")):
        r = run([("N", (0.0, 0.0, 0.0))], {"N": b}, xc, 4, 3)
        res["free_atom"][f"{name}/{xc}"] = r
        print(
            f"N atom {name:14s} {xc:6s}: A_iso {r['A_iso_14N_MHz']:7.3f} MHz  "
            f"<S^2> {r['S2']:.4f}  ({r['walltime_s']:.0f}s)",
            flush=True,
        )
    cage = c60_geometry()
    atoms = [("N", (0.0, 0.0, 0.0))] + [("C", tuple(p)) for p in cage]
    plan = [
        ("def2-svp", "cc-pcvdz", "b3lyp", 3),
        ("def2-svp", "cc-pcvtz", "b3lyp", 3),
        ("def2-svp", "unc-cc-pcvtz", "b3lyp", 3),
        ("def2-svp", "unc-cc-pcvqz", "b3lyp", 3),
        ("def2-svp", "unc-cc-pcvtz", "b3lyp", 5),
        ("cc-pvdz", "unc-cc-pcvtz", "b3lyp", 3),
        ("def2-svp", "unc-cc-pcvtz", "pbe0", 3),
    ]
    for cb, nb, xc, grid in plan:
        r = run(atoms, {"C": cb, "N": n_bases[nb]}, xc, grid, 3)
        key = f"C:{cb}/N:{nb}/{xc}/grid{grid}"
        res["nc60"][key] = r
        print(
            f"N@C60 {key:40s}: A_iso {r['A_iso_14N_MHz']:7.3f} MHz  "
            f"<S^2> {r['S2']:.4f} conv {r['converged']} "
            f"nao {r['nao']} ({r['walltime_s']:.0f}s)",
            flush=True,
        )
        (OUT / "ab_initio.json").write_text(json.dumps(res, indent=1))
    for key, r in res["nc60"].items():
        nb, xc = key.split("/")[1][2:], key.split("/")[2]
        atom = res["free_atom"].get(f"{nb}/{xc}")
        if atom and abs(atom["A_iso_14N_MHz"]) > 1e-6:
            r["ratio_to_free_atom_same_basis"] = r["A_iso_14N_MHz"] / atom["A_iso_14N_MHz"]
    res["measured"] = {
        "N@C60_14N_MHz": 22.0 * 3.0777 / 4.3173,
        "source": "nc60.15N.hyperfine (22 MHz) x gamma14/gamma15",
        "free_atom_14N_MHz": 10.45,
        "free_atom_source": "secondary, not verified in this session",
        "ratio_measured": (22.0 * 3.0777 / 4.3173) / 10.45,
    }
    (OUT / "ab_initio.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
