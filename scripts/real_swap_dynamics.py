#!/usr/bin/env python
"""Exact spin dynamics of the electron-nuclear transfer (replaces the exp(-2 t_rf / T2e)
decomposition of Gate 0 and the island's t_swap / (2 T2) swap assumption).

Subcommands:
* ``calibrate``  grid over the four parameters Brown et al. (2011) do not report (selective-pulse
                 length, electron T2 during the transfer, microwave and rf B1 spreads), compared
                 with the measured pair-averaged two-way state fidelities and the BB1 +X fidelity.
* ``budget``     the error budget of the calibrated model (one mechanism removed at a time).
* ``single``     one-way swap error of a single 15N@C60 molecule vs rf pi time, T2e and pulses.

    PYTHONPATH=src python scripts/real_swap_dynamics.py calibrate --workers 4
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.realphys import transfer as tr

OUT = Path("results/real_physics/swap")
MEAS = {"X": (0.898 + 0.895) / 2, "Y": (0.893 + 0.899) / 2, "Z": (0.956 + 0.940) / 2,
        "BB1_X": tr.BROWN_BB1_PLUS_X}
SIGMA_MEAS = 0.007  # scatter of +-pairs and of the re-store estimates (supplement Figs. 8-9)


def summarise(res: tr.TransferResult) -> dict[str, float]:
    f = res.fidelities
    return {"X": (f["+X"] + f["-X"]) / 2, "Y": (f["+Y"] + f["-Y"]) / 2,
            "Z": (f["+Z"] + f["-Z"]) / 2, "F_pro": res.process_fidelity,
            **f}


def evaluate(args: tuple[float, float, float, float, float, tuple[int, int, int, int]]
             ) -> dict[str, Any]:
    t_sel, t2e, fwhm_n, s_mw, s_rf, nodes = args
    p = replace(tr.Params(), t_mw_sel=t_sel, t2e=t2e, sigma_n_hz=fwhm_n / 2.3548,
                sigma_mw=s_mw, sigma_rf=s_rf, nodes=nodes)
    plain = summarise(tr.two_way_fidelities(p))
    bb1 = summarise(tr.two_way_fidelities(replace(p, bb1=True)))
    model = {"X": plain["X"], "Y": plain["Y"], "Z": plain["Z"], "BB1_X": bb1["+X"]}
    chi2 = sum(((model[k] - MEAS[k]) / SIGMA_MEAS) ** 2 for k in MEAS)
    return {"t_mw_sel_ns": t_sel * 1e9, "t2e_us": t2e * 1e6, "nmr_fwhm_khz": fwhm_n / 1e3,
            "sigma_mw": s_mw, "sigma_rf": s_rf,
            "plain": plain, "bb1": bb1, "chi2": chi2}


def calibrate(a: argparse.Namespace) -> None:
    # the selective pulse is "typically" 80 ns (Brown 2011, p. 2); 88 ns is the length at which
    # the other hyperfine line (22 MHz away) completes two full turns (no crosstalk)
    grid = list(itertools.product([80e-9, 82e-9, 84e-9, 86e-9, 88e-9],
                                  [160e-6, 200e-6, 250e-6, 300e-6],
                                  [0.0, 7.5e3, 15e3],
                                  [0.0, 0.03, 0.06, 0.09], [0.0, 0.04, 0.08]))
    nodes = (3, 3, 5, 5)
    t0 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(evaluate, [(*g, nodes) for g in grid], chunksize=4))
    rows.sort(key=lambda r: r["chi2"])
    OUT.mkdir(parents=True, exist_ok=True)
    out = {"what": "calibration of the 15N@C60 transfer model against Brown et al. 2011",
           "measured": MEAS, "sigma_meas": SIGMA_MEAS, "nodes": nodes,
           "fixed": asdict(tr.Params()), "rows": rows, "seconds": time.time() - t0}
    (OUT / "calibration_grid.json").write_text(json.dumps(out, indent=1, default=float))
    for r in rows[:12]:
        print(f"chi2={r['chi2']:7.2f} tB={r['t_mw_sel_ns']:5.0f} T2e={r['t2e_us']:4.0f} "
              f"nmr={r['nmr_fwhm_khz']:4.1f} "
              f"smw={r['sigma_mw']:.2f} srf={r['sigma_rf']:.2f} X={r['plain']['X']:.4f} "
              f"Y={r['plain']['Y']:.4f} Z={r['plain']['Z']:.4f} BB1={r['bb1']['+X']:.4f} "
              f"Fpro={r['plain']['F_pro']:.4f}")
    print(f"{time.time() - t0:.0f} s")


def _params_of(row: dict[str, Any]) -> tr.Params:
    return replace(tr.Params(), t_mw_sel=row["t_mw_sel_ns"] * 1e-9, t2e=row["t2e_us"] * 1e-6,
                   sigma_n_hz=row["nmr_fwhm_khz"] * 1e3 / 2.3548, sigma_mw=row["sigma_mw"],
                   sigma_rf=row["sigma_rf"], nodes=(5, 5, 7, 7))


def _budget_one(row: dict[str, Any]) -> dict[str, Any]:
    """Two-way process infidelity of a calibrated parameter set, and its change when one
    mechanism is removed at a time."""
    p = _params_of(row)
    base = tr.two_way_fidelities(p).process_fidelity
    switches = {
        "electron T2 during the transfer": replace(p, t2e=math.inf),
        "crosstalk to the other 15N line (selective pulse)": replace(p, ideal_selectivity=True),
        "rf pulse errors (NMR linewidth + rf B1 spread)": replace(p, sigma_n_hz=0.0,
                                                                   sigma_rf=0.0),
        "microwave pulse errors (B1 spread + ESR linewidth)": replace(p, sigma_mw=0.0,
                                                                        sigma_e_hz=0.0),
        "second-order hyperfine shifts": replace(p, second_order=False),
        "nuclear T2 during storage": replace(p, t2n=math.inf),
    }
    out = {"params": row, "F_pro": base, "infidelity": 1 - base, "removed": {}}
    for k, q in switches.items():
        f = tr.two_way_fidelities(q).process_fidelity
        out["removed"][k] = {"F_pro": f, "gain": f - base}
    single = replace(p, sigma_e_hz=0.0, sigma_n_hz=0.0, sigma_mw=0.0, sigma_rf=0.0,
                     nodes=(1, 1, 1, 1))
    out["single_molecule_same_pulses"] = tr.two_way_fidelities(single).process_fidelity
    out["single_molecule_synchronised_pulse"] = tr.two_way_fidelities(
        replace(single, t_mw_sel=88e-9)).process_fidelity
    out["single_molecule_one_way"] = tr.one_way_swap(replace(single, t_mw_sel=88e-9))
    return out


def budget(a: argparse.Namespace) -> None:
    grid = json.loads((OUT / "calibration_grid.json").read_text())
    rows = grid["rows"]
    best = rows[0]["chi2"]
    sel = [r for r in rows if r["chi2"] <= best + a.dchi2][: a.max_sets]
    t0 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(_budget_one, sel))
    # selective-pulse length scan at the best fit
    p = _params_of(rows[0])
    scan = []
    for tb in np.arange(76e-9, 97e-9, 2e-9):
        r = tr.two_way_fidelities(replace(p, t_mw_sel=float(tb), nodes=(3, 3, 5, 5)))
        scan.append({"t_mw_sel_ns": float(tb * 1e9), "F_pro": r.process_fidelity})
    out = {"what": "error budget of the calibrated 15N@C60 transfer model (Brown et al. 2011)",
           "chi2_window": a.dchi2, "n_sets": len(res), "sets": res,
           "selective_pulse_scan_at_best_fit": scan, "seconds": time.time() - t0}
    (OUT / "budget.json").write_text(json.dumps(out, indent=1, default=float))
    for r in res:
        print(f"chi2={r['params']['chi2']:.1f} F_pro={r['F_pro']:.4f} "
              + " ".join(f"{k.split(' (')[0][:22]}:{v['gain']:+.4f}"
                         for k, v in r["removed"].items())
              + f" | single-molecule same pulses {r['single_molecule_same_pulses']:.4f}, "
                f"88 ns {r['single_molecule_synchronised_pulse']:.4f}")


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("calibrate")
    c.add_argument("--workers", type=int, default=4)
    b = sub.add_parser("budget")
    b.add_argument("--workers", type=int, default=4)
    b.add_argument("--dchi2", type=float, default=4.0)
    b.add_argument("--max-sets", type=int, default=12)
    args = ap.parse_args()
    {"calibrate": calibrate, "budget": budget}[args.cmd](args)


if __name__ == "__main__":
    main()
