#!/usr/bin/env python
"""Isotropic 14N hyperfine coupling by DFT (PySCF), validated against measurement.

Presets:
* ``n_atom``  free nitrogen atom (4S3/2 quartet)
* ``n_c60``   N@C60: the C60 cage from the Materials Project structure mp-667273
              (unwrapped molecule), nitrogen at the cage centre. The SCF starts
              from a fragment guess: closed-shell cage density + free-atom density.

Measured: N@C60 14N A_iso = 15.8 MHz (0.565 mT), about 50 % above the free atom
(Zhang et al., Chem. Phys. Lett. 2006, arXiv:physics/0609090; Toth et al., PRB 77,
214409 (2008)). The enhancement comes from compression of the nitrogen orbitals
by the cage; the contact density itself comes from core polarisation.

    python scripts/dft_hyperfine.py n_atom --xc bhandhlyp   # calibration, < 1 s
    python scripts/dft_hyperfine.py n_c60 --xc bhandhlyp    # ~1 h on a laptop core

Results go to $ALPHAQCHIP_RESULTS/dft (else ./results/dft) as <preset>_<xc>.json,
where discovery campaigns read them (calibrated with the free atom of the same xc).
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.materials.isotopes import isotope
from alphaqchip.quantum_chemistry.hyperfine import uks_hyperfine
from alphaqchip.spin.cce import Structure

ROOT = Path(__file__).resolve().parents[1]
GAMMA_14N = isotope("N", 14).gamma_hz_per_t
CORE_BASIS = "cc-pCVTZ"
CAGE_BASIS = "def2-SVP"


def cage_atoms() -> list[tuple[str, tuple[float, float, float]]]:
    crystal = Structure.load(ROOT / "data" / "examples" / "structures" / "c60_mp-667273.json")
    cage = crystal.unwrapped_molecule()
    cage -= cage.mean(axis=0)
    return [("C", (float(x), float(y), float(z))) for x, y, z in cage]


def run_n_atom(xc: str) -> dict[str, Any]:
    result, _ = uks_hyperfine(
        [("N", (0.0, 0.0, 0.0))],
        nucleus=0,
        gamma_hz_per_t=GAMMA_14N,
        spin=3,
        basis=CORE_BASIS,
        xc=xc,
        density_fit=False,
    )
    return {"system": "N atom (4S3/2)", **result.to_dict()}


def run_n_c60(xc: str, max_memory: int, verbose: int = 0) -> dict[str, Any]:
    from pyscf import dft, gto

    cage = cage_atoms()
    # fragment guess: free-atom UKS density (N first) + closed-shell cage density
    _, (na, nb) = uks_hyperfine(
        [("N", (0.0, 0.0, 0.0))],
        nucleus=0,
        gamma_hz_per_t=GAMMA_14N,
        spin=3,
        basis=CORE_BASIS,
        xc=xc,
        density_fit=False,
    )
    c60 = gto.M(atom=cage, basis=CAGE_BASIS, spin=0, verbose=verbose, max_memory=max_memory)
    rks = dft.RKS(c60).density_fit()
    rks.xc, rks.conv_tol = xc, 1e-8
    rks.kernel()
    dm_cage = rks.make_rdm1() / 2.0
    zero_a = np.zeros((na.shape[0], dm_cage.shape[0]))
    guess_a = np.block([[na, zero_a], [zero_a.T, dm_cage]])
    guess_b = np.block([[nb, zero_a], [zero_a.T, dm_cage]])
    atoms = [("N", (0.0, 0.0, 0.0)), *cage]
    result, _ = uks_hyperfine(
        atoms,
        nucleus=0,
        gamma_hz_per_t=GAMMA_14N,
        spin=3,
        basis={"N": CORE_BASIS, "C": CAGE_BASIS},
        xc=xc,
        guess_dm=(guess_a, guess_b),
        max_memory=max_memory,
        verbose=verbose,
    )
    return {
        "system": "N@C60 (cage mp-667273)",
        "cage_scf_converged": bool(rks.converged),
        **result.to_dict(),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("preset", choices=["n_atom", "n_c60"])
    parser.add_argument("--xc", default="b3lyp")
    parser.add_argument("--max-memory", type=int, default=6000, help="MB")
    parser.add_argument("--out", default=None)
    parser.add_argument("--verbose", type=int, default=0, help="PySCF log level (4: SCF cycles)")
    args = parser.parse_args(argv)
    if args.preset == "n_atom":
        result = run_n_atom(args.xc)
    else:
        result = run_n_c60(args.xc, args.max_memory, args.verbose)
    print(json.dumps(result, indent=2))
    results = Path(os.environ.get("ALPHAQCHIP_RESULTS", "results"))
    out = Path(args.out or results / "dft" / f"{args.preset}_{args.xc}.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2))
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
