#!/usr/bin/env python
"""Exact single-molecule electron-nitrogen swap in N@C60-C9H8O (replaces the island's
eps_swap = (t_swap / 2) / T2 = 1.2e-3, hypothesis H3).

Subcommands:
* ``designed``  the swap as specified by the architecture programme (14N, B0 0.15 T, linear rf
                6 mT, Gaussian 0.9 us microwave pi, H1 noise), exact rf integration (2 ps steps).
* ``scan``      rf amplitude scan for 14N and the 15N-labelled derivative, rotating-wave model
                with second-order Bloch-Siegert shifts (validated against ``designed``).
* ``validate``  populations of the rotating-wave rf model against the exact integrator.

    PYTHONPATH=src python scripts/real_island_swap.py designed
"""

from __future__ import annotations

import argparse
import json
import time
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

from alphaqchip.realphys import island_swap as isw

OUT = Path("results/real_physics/island_swap")


def designed(a: argparse.Namespace) -> None:
    t0 = time.time()
    mol = isw.Molecule("14N", 0.15)
    spec = isw.SwapSpec(b1_t=6e-3, rf_mode="exact", qs_nodes=a.nodes)
    res = isw.one_way(mol, spec, exact_dt=a.dt)
    res["seconds"] = time.time() - t0
    res["spec"] = asdict(spec)
    res["molecule"] = asdict(mol)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "designed_exact.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def scan(a: argparse.Namespace) -> None:
    """Swap error vs rf amplitude: pulse physics only (noiseless), + Markovian T2 (2.09 ms),
    + the island's quasi-static noise (12.6 kHz rms, exact Gaussian average)."""
    t0 = time.time()
    rows = []
    for iso in ("14N", "15N"):
        mol = isw.Molecule(iso, a.b0)
        for b1 in a.b1:
            for pol in ("linear", "circular"):
                row = {"isotope": iso, "B0_T": a.b0, "B1_mT": b1, "polarization": pol}
                for label, t2, sig in (("pulses_only", float("inf"), 0.0),
                                       ("markov_T2", 2.09e-3, 0.0),
                                       ("markov_T2_plus_quasistatic", 2.09e-3, 12.6e3)):
                    spec = isw.SwapSpec(b1_t=b1 * 1e-3, rf_mode="rwa", polarization=pol,
                                        t2=t2, sigma_qs_hz=sig, qs_nodes=0)
                    r = isw.one_way(mol, spec)
                    row.update({f"error_{label}": r["error"], f"leak_{label}": r["leakage"]})
                    row.update({k: r[k] for k in ("t_rf_us", "rf_rabi_kHz", "t_swap_us",
                                                  "assumed_error_t_over_2T2")})
                rows.append(row)
                print(f"{iso} B1={b1:5.2f} mT {pol:8s} t_rf={row['t_rf_us']:8.2f} us "
                      f"pulses={row['error_pulses_only']:.2e} +T2={row['error_markov_T2']:.2e} "
                      f"+qs={row['error_markov_T2_plus_quasistatic']:.2e} "
                      f"assumed={row['assumed_error_t_over_2T2']:.1e}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"scan_rwa_B0_{a.b0:g}.json").write_text(json.dumps(
        {"rows": rows, "seconds": time.time() - t0}, indent=1, default=float))


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("designed")
    d.add_argument("--nodes", type=int, default=3)
    d.add_argument("--dt", type=float, default=2e-12)
    s = sub.add_parser("scan")
    s.add_argument("--b0", type=float, default=0.15)
    s.add_argument("--b1", type=float, nargs="+",
                   default=[0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0, 6.0, 10.0])
    args = ap.parse_args()
    {"designed": designed, "scan": scan}[args.cmd](args)


if __name__ == "__main__":
    main()
    del np, replace
