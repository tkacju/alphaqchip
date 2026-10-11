#!/usr/bin/env python
"""Deep simulation of the threshold candidate R4.

R4: a divacancy PL6 1 nm below the SiC surface under N@C60, with a field gradient,
pitch 2 nm, 0.35 T, 250 K. Corrected strict bound 1.43; every unknown error must be
<= 0.24 %.

Layer I, device physics (``device``). Exact multi-level spin dynamics of the cell's
operations (:mod:`alphaqchip.spin.device_sim`):
  A  selective control of the S = 3/2 N@C60 electron vs a static axial splitting D';
  B  the 15N nuclear state (lines 22 MHz apart);
  C  always-on couplings to neighbouring molecules during single-qubit pulses;
  D  the CZ between neighbouring molecules (flip-flop, S = 3/2 matrix elements,
     Lindblad decoherence);
  E  couplings that a CZ layer and the echo cannot remove (frequency pattern);
  F  the partner reset (S = 1 divacancy + S = 3/2 molecule);
  G  S = 3/2 relaxation statistics: leakage and spin-flip rates per round;
  H  drive crosstalk on detuned neighbours;
  I  S = 3/2 selectivity and neighbour couplings together.

Layer II, logical qubit (``qec``). Stim + PyMatching at larger distances in both bases,
the threshold crossing vs distance pair, a bias-tailored (XZZX) code, correlated spin-flip
errors against the independent model, Layer I's S = 3/2 corrections, and the code
distance and cell count for target logical error rates.

A second QEC pass (``qec2``) combines the S = 3/2 statistics with the correlated flips
(threshold crossings, CSS and XZZX); a third (``qec3``) measures the logical error at the
actual noise (scale 1) under each noise model, with Lambda and the code size.

Writes results/deep_simulation/{device.json, qec.json, qec2.json, qec3.json}.

    python scripts/deep_simulation_r4.py device
    python scripts/deep_simulation_r4.py qec
    python scripts/deep_simulation_r4.py qec2
    python scripts/deep_simulation_r4.py qec3
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from alphaqchip.spin import device_sim as ds  # noqa: E402

OUT = ROOT / "results" / "deep_simulation"
BUDGET = 0.0023823004324442505  # R4 requirement: every unknown error <= 0.24 %


# ------------------------------------------------------------------ R4 parameters
def r4_parameters() -> dict[str, float]:
    """R4's numbers from the verification run (results/verification/verification.json)
    and the strict library."""
    path = ROOT / "results" / "verification" / "verification.json"
    rec = json.loads(path.read_text())["R4"]
    tr = rec["trace"]
    from verify_best_results import CASES, library_and_combo

    lib, combo = library_and_combo(CASES["R4"])
    p = lib.partners[combo.partner]
    mol = lib.molecule
    return {
        "J_c": tr["J_c"],
        "J_pe": -tr["J_pe"],  # field along the partner-molecule line: 1 - 3 cos^2 = -2
        "pitch_nm": combo.pitch_nm,
        "r_pe_nm": tr["r_pe_nm"],
        "gradient_detuning": 10.0 * tr["J_c"],  # the design rule behind the gradient
        "t_x": tr["t_x_e"],
        "t_cz": tr["t_cz"],
        "t_swap": tr["t_swap"],
        "t_round": tr["t_round"],
        "T1_e": tr["T1_e"],
        "T2_eff_e": tr["T2_eff_e"],
        "T1_p": tr["T1_p"],
        "T2_eff_p": tr["T2_eff_p"],
        "T2_p": p.T2_hahn.magnitude("s"),
        "D_p": p.zfs_D.magnitude("Hz"),
        "g_p": p.g_iso.value,
        "g_e": mol.electron.g_iso.value,
        "field": combo.field_T,
        "A": mol.hyperfine.magnitude("Hz"),
        "rabi": mol.electron_rabi.magnitude("Hz"),
        "r_x": tr["r_x_e"],
        "r_cz": tr["r_cz"],
        "r_swap": tr["r_swap"],
        "p_nb": tr["p_nb"],
        "p_pf": tr["p_pf"],
        "p_idle": tr["p_idle"],
        "idle_x": tr["p_idle_x"],
        "idle_z": tr["p_idle_z"],
        "bound": tr["bound"],
        "depolarize1": rec["pipeline_channels"]["depolarize1"],
        "depolarize2": rec["pipeline_channels"]["depolarize2"],
        "reset": rec["pipeline_channels"]["reset"],
        "J_cross_nn": rec["extra"]["J_cross_nearest_MHz"] * 1e6,
    }


# ================================================================== Layer I
# ------------------------------------------------------------- A: selectivity
def _selective(
    enc: ds.Encoding,
    theta: float,
    zfs: float,
    duration: float,
    shape: str,
    carrier: float,
    drag: float,
    offset: float = 0.0,
    carriers: tuple[float, ...] | None = None,
) -> tuple[ds.Cluster, np.ndarray]:
    """One S = 3/2 molecule, frame at its selected transition (+ ``offset``)."""
    m_lower = enc[1]
    site = ds.Site(1.5, offset_hz=-zfs * (2.0 * m_lower + 1.0) + offset, zfs_hz=zfs)
    cl = ds.Cluster((site,))
    pulse = ds.Pulse(0, m_lower, theta, 0.0, duration, shape, drag=drag, carrier_hz=carrier)
    if carriers is not None:
        pulse = ds.Pulse(0, m_lower, theta, 0.0, duration, shape, drag=drag, carriers=carriers)
    return cl, ds.run(cl, [pulse], dt=min(0.25e-9, duration / 200))


def optimise_selective(
    enc: ds.Encoding, theta: float, zfs: float, duration: float, shape: str, use_drag: bool
) -> dict[str, Any]:
    """Lowest infidelity over the carrier offset (AC Stark compensation) and, optionally,
    a DRAG quadrature, with free virtual Z."""
    target = ds.rotation(theta, 0.0)
    scale = 1.0 / (2.0 * math.pi * max(2.0 * zfs, 1e6))  # DRAG unit: 1 / (2 pi * 2D')

    def cost(x: np.ndarray) -> float:
        carrier = x[0] * 1e6
        drag = (x[1] if use_drag else 0.0) * scale
        cl, u = _selective(enc, theta, zfs, duration, shape, carrier, drag)
        return ds.score(u, cl.encoded_basis([enc]), target).infidelity

    starts = [np.array([0.0, 0.0])] + (
        [np.array([0.0, 1.0]), np.array([0.0, -1.0])] if use_drag else []
    )
    best = None
    for x0 in starts:
        res = minimize(
            lambda x: math.log10(max(cost(x), 1e-15)),
            x0,
            method="Nelder-Mead",
            options={"xatol": 1e-4, "fatol": 1e-4, "maxfev": 160},
        )
        if best is None or res.fun < best.fun:
            best = res
    assert best is not None
    carrier = best.x[0] * 1e6
    drag = (best.x[1] if use_drag else 0.0) * scale
    cl, u = _selective(enc, theta, zfs, duration, shape, carrier, drag)
    sc = ds.score(u, cl.encoded_basis([enc]), target)
    return {
        "infidelity": sc.infidelity,
        "leakage": sc.leakage,
        "carrier_MHz": carrier / 1e6,
        "drag_s": drag,
        "z_params": sc.z_params,
    }


def _job_a(args: tuple[str, float, float, float, str, bool]) -> dict[str, Any]:
    name, theta, zfs, duration, shape, use_drag = args
    enc = ds.INNER if name == "inner" else ds.OUTER
    res = optimise_selective(enc, theta, zfs, duration, shape, use_drag)
    return {
        "encoding": name,
        "gate": "X" if abs(theta - math.pi) < 1e-9 else "X/2",
        "zfs_MHz": zfs / 1e6,
        "duration_ns": duration * 1e9,
        "pulse": shape + ("+drag" if use_drag else ""),
        **res,
    }


def part_a(pool: ProcessPoolExecutor) -> dict[str, Any]:
    zfs_grid = [0.0, 1e6, 2e6, 5e6, 10e6, 20e6, 50e6, 100e6, 200e6]
    durations = [20e-9, 40e-9, 80e-9, 160e-9, 320e-9]
    jobs = []
    for name, theta, zfs, dur in itertools.product(
        ("inner", "outer"), (math.pi, math.pi / 2), zfs_grid, durations
    ):
        jobs.append((name, theta, zfs, dur, "square", False))
        jobs.append((name, theta, zfs, dur, "gaussian", False))
        jobs.append((name, theta, zfs, dur, "gaussian", True))
    rows = list(pool.map(_job_a, jobs, chunksize=4))
    return {
        "what": "selective control of the S = 3/2 N@C60 electron: 1 - average gate fidelity "
        "(leakage included) on a two-level encoding vs a static axial splitting D' along the "
        "field and the pulse duration; carrier offset and DRAG optimised, virtual Z free",
        "encodings": {"inner": "m = +1/2, -1/2", "outer": "m = +3/2, +1/2"},
        "rows": rows,
    }


# ----------------------------------------------------------------- B: 15N state
def part_b(prm: dict[str, float], zfs: float) -> dict[str, Any]:
    """Gate error when the 15N is not in the state the pulse is tuned to, and a two-tone
    drive that addresses both nuclear states."""
    a = prm["A"]
    rows = []
    for name, enc in (("inner", ds.INNER), ("outer", ds.OUTER)):
        for theta in (math.pi, math.pi / 2):
            target = ds.rotation(theta, 0.0)
            ref = optimise_selective(enc, theta, zfs, 80e-9, "gaussian", True)
            # same pulse on a molecule whose 15N is in the other state: all lines shift by A
            for shift in (-a, a):
                cl, u = _selective(
                    enc,
                    theta,
                    zfs,
                    80e-9,
                    "gaussian",
                    ref["carrier_MHz"] * 1e6,
                    ref["drag_s"],
                    shift,
                )
                sc = ds.score(u, cl.encoded_basis([enc]), target, ref["z_params"])
                rows.append(
                    {
                        "encoding": name,
                        "gate": "X" if theta == math.pi else "X/2",
                        "drive": "one tone (tuned to the other 15N state)",
                        "line_shift_MHz": shift / 1e6,
                        "infidelity": sc.infidelity,
                        "leakage": sc.leakage,
                    }
                )
            # two tones at +-A/2 around the centre: each nuclear state sees one resonant tone
            for state, offset in (("m_I = +1/2", a / 2), ("m_I = -1/2", -a / 2)):

                def cost(
                    x: np.ndarray,
                    offset: float = offset,
                    enc: ds.Encoding = enc,
                    theta: float = theta,
                    target: np.ndarray = target,
                ) -> float:
                    cl, u = _selective(
                        enc,
                        theta,
                        zfs,
                        80e-9,
                        "gaussian",
                        0.0,
                        0.0,
                        offset,
                        carriers=(a / 2 + x[0] * 1e6, -a / 2 - x[0] * 1e6),
                    )
                    return ds.score(u, cl.encoded_basis([enc]), target).infidelity

                res = minimize(
                    cost,
                    np.array([0.0]),
                    method="Nelder-Mead",
                    options={"xatol": 1e-4, "maxfev": 80},
                )
                cl, u = _selective(
                    enc,
                    theta,
                    zfs,
                    80e-9,
                    "gaussian",
                    0.0,
                    0.0,
                    offset,
                    carriers=(a / 2 + res.x[0] * 1e6, -a / 2 - res.x[0] * 1e6),
                )
                sc = ds.score(u, cl.encoded_basis([enc]), target)
                rows.append(
                    {
                        "encoding": name,
                        "gate": "X" if theta == math.pi else "X/2",
                        "drive": "two tones at +-A/2 (both nuclear states)",
                        "nuclear_state": state,
                        "infidelity": sc.infidelity,
                        "leakage": sc.leakage,
                    }
                )
    return {
        "what": "15N hyperfine (A = 22 MHz): selective 80 ns Gaussian+DRAG pulses at D' = "
        f"{zfs / 1e6:g} MHz when the nuclear state is not the one the drive is tuned to, and a "
        "two-tone drive (virtual Z cannot be set per molecule without knowing its 15N state, "
        "so the two-tone rows use the per-state optimum: a lower bound on the error)",
        "zfs_MHz": zfs / 1e6,
        "rows": rows,
    }


# --------------------------------------------- C: neighbour couplings during pulses
def spectator_distribution(
    j_nn: float, shells: int = 6, bin_hz: float = 2e4
) -> tuple[np.ndarray, np.ndarray]:
    """Distribution of the frequency offset of one molecule from the always-on couplings
    to every other molecule of the square lattice (within ``shells``), each in one of its
    two encoded levels with probability 1/2 (offset +-J_j/2 about the mean)."""
    js = []
    for m in range(-shells, shells + 1):
        for n in range(-shells, shells + 1):
            if m or n:
                js.append(j_nn / (m * m + n * n) ** 1.5)
    half = sum(js) / 2.0
    nb = math.ceil(half / bin_hz) + 2
    grid = np.arange(-nb, nb + 1) * bin_hz
    prob = np.zeros(grid.size)
    prob[nb] = 1.0
    for j in js:
        k = j / 2.0 / bin_hz
        lo = math.floor(k)
        frac = k - lo
        shifted = np.zeros_like(prob)
        for sign in (1, -1):  # +-J/2, split between neighbouring bins (linear interpolation)
            for step, w in ((lo, 1.0 - frac), (lo + 1, frac)):
                if w > 0:
                    shifted += 0.5 * w * np.roll(prob, sign * step)
        prob = shifted
    prob /= prob.sum()
    return grid, prob


def corpse(theta: float) -> list[tuple[float, float]]:
    """CORPSE (Cummins and Jones 2000): (angle, phase) of three square sub-pulses that
    cancel off-resonance errors to first order."""
    k = math.asin(math.sin(theta / 2.0) / 2.0)
    return [
        (2 * math.pi + theta / 2 - k, 0.0),
        (2 * math.pi - 2 * k, math.pi),
        (theta / 2 - k, 0.0),
    ]


def _two_level_gate(
    theta: float, family: str, rabi: float, offset: float
) -> tuple[np.ndarray, float]:
    """Propagator of a two-level target (spin 1/2) under one pulse family at peak Rabi
    frequency ``rabi`` (Hz), with a static frequency offset; returns (U, duration)."""
    cl = ds.Cluster((ds.Site(0.5, offset_hz=offset),))
    if family == "corpse":
        segs = [
            ds.Pulse(0, -0.5, ang, ph, ang / (2 * math.pi * rabi), "square")
            for ang, ph in corpse(theta)
        ]
    elif family == "square":
        segs = [ds.Pulse(0, -0.5, theta, 0.0, theta / (2 * math.pi * rabi), "square")]
    else:  # gaussian with the same peak Rabi frequency
        g, step = ds.envelope("gaussian", 1.0, 1e-3)
        area = float(np.sum(g) * step)  # area of a unit-duration, unit-peak envelope
        segs = [ds.Pulse(0, -0.5, theta, 0.0, theta / (2 * math.pi * rabi * area), "gaussian")]
    dur = sum(s.duration for s in segs)
    return ds.run(cl, segs, dt=min(0.05e-9, dur / 400)), dur


TAU_FRACTIONS = np.linspace(0.0, 1.0, 21)  # free evolution before / after the ideal gate, x T


def _job_c(args: tuple[float, str, float, list[float]]) -> dict[str, Any]:
    """Errors of one pulse family at each offset, against every reference
    F(tau1) U_target F(tau2) with tau1 + tau2 <= T on a grid (F: free evolution at the
    offset): the echo timing around the pulse is a free, offset-independent choice."""
    theta, family, rabi, offsets = args
    basis = ds.Cluster((ds.Site(0.5),)).encoded_basis([(0.5, -0.5)])
    target = ds.rotation(theta, 0.0)
    u0, dur = _two_level_gate(theta, family, rabi, 0.0)
    z = ds.score(u0, basis, target).z_params
    errs = np.full((TAU_FRACTIONS.size, TAU_FRACTIONS.size, len(offsets)), np.nan)
    for k, off in enumerate(offsets):
        u, _ = _two_level_gate(theta, family, rabi, off)
        for i, a in enumerate(TAU_FRACTIONS):
            for j, b in enumerate(TAU_FRACTIONS):
                if a + b > 1.0 + 1e-9:
                    continue
                fa = np.diag(np.exp(-2j * math.pi * off * a * dur * np.array([0.5, -0.5])))
                fb = np.diag(np.exp(-2j * math.pi * off * b * dur * np.array([0.5, -0.5])))
                errs[i, j, k] = ds.score(u, basis, fb @ target @ fa, z).infidelity
    return {"theta": theta, "family": family, "rabi": rabi, "duration": dur, "errors": errs}


def part_c(prm: dict[str, float], pool: ProcessPoolExecutor) -> dict[str, Any]:
    grid, prob = spectator_distribution(prm["J_c"])
    keep = prob > 1e-12
    grid, prob = grid[keep], prob[keep] / prob[keep].sum()
    std = math.sqrt(float(np.sum(prob * grid**2)))
    # evaluate the error on a coarser offset grid and interpolate
    pts = np.linspace(grid.min(), grid.max(), 121)
    rabis = [6.25e6, 12.5e6, 25e6, 50e6, 100e6, 200e6, 400e6]
    jobs = [
        (theta, fam, r, list(pts))
        for theta in (math.pi, math.pi / 2)
        for fam in ("square", "gaussian", "corpse")
        for r in rabis
    ]
    rows = []
    for res in pool.map(_job_c, jobs):
        errs = res["errors"]
        best = (math.inf, 0, 0)
        for i in range(TAU_FRACTIONS.size):
            for j in range(TAU_FRACTIONS.size):
                if np.isnan(errs[i, j, 0]):
                    continue
                mean = float(np.sum(prob * np.interp(grid, pts, errs[i, j])))
                if mean < best[0]:
                    best = (mean, i, j)
        mean, i, j = best
        rows.append(
            {
                "gate": "X" if res["theta"] == math.pi else "X/2",
                "pulse": res["family"],
                "rabi_MHz": res["rabi"] / 1e6,
                "duration_ns": res["duration"] * 1e9,
                "mean_error": mean,
                "error_at_1_std": float(np.interp(std, pts, errs[i, j])),
                "tau_before": float(TAU_FRACTIONS[i]),
                "tau_after": float(TAU_FRACTIONS[j]),
            }
        )
    return {
        "what": "single-qubit pulses on a molecule whose line is shifted by the always-on "
        "couplings to every other molecule (encoded states, random): error averaged over the "
        "offset distribution, against the ideal gate with free evolution before and after it "
        "(offset-independent times, optimised: the echo timing around the pulse); two-level "
        "target (the S = 3/2 selectivity of part A comes on top)",
        "J_nn_MHz": prm["J_c"] / 1e6,
        "offset_std_MHz": std / 1e6,
        "offset_max_MHz": float(grid.max()) / 1e6,
        "rows": rows,
    }


# ------------------------------------------------------------- D: molecule CZ
def cz_cluster(spin: float, delta: float, zfs: float, j: float) -> ds.Cluster:
    return ds.Cluster(
        (ds.Site(spin, delta / 2.0, zfs), ds.Site(spin, -delta / 2.0, zfs)), ((0, 1, j),)
    )


def cz_score(
    spin: float, enc: ds.Encoding, delta: float, zfs: float, j: float, t: float
) -> ds.GateScore:
    cl = cz_cluster(spin, delta, zfs, j)
    return ds.score(ds.free_evolution(cl.static(), t), cl.encoded_basis([enc, enc]), ds.CZ)


def part_d(prm: dict[str, float]) -> dict[str, Any]:
    j = prm["J_c"]
    t_model = prm["t_cz"]
    cases = [("spin 1/2", 0.5, (0.5, -0.5)), ("inner", 1.5, ds.INNER), ("outer", 1.5, ds.OUTER)]
    rows = []
    for ratio in (10.0, 20.0, 40.0, 80.0):
        for name, spin, enc in cases:
            for zfs in (0.0,) if spin == 0.5 else (0.0, 20e6, 100e6, 1e9):
                at_model = cz_score(spin, enc, ratio * j, zfs, j, t_model)
                ts = np.linspace(0.8, 1.2, 161) * t_model
                errs = [cz_score(spin, enc, ratio * j, zfs, j, t).infidelity for t in ts]
                k = int(np.argmin(errs))
                fine = minimize(
                    lambda x, spin=spin, enc=enc, ratio=ratio, zfs=zfs: (
                        cz_score(spin, enc, ratio * j, zfs, j, x[0] * t_model).infidelity
                    ),
                    np.array([ts[k] / t_model]),
                    method="Nelder-Mead",
                    options={"xatol": 1e-7, "fatol": 1e-12},
                )
                best = cz_score(spin, enc, ratio * j, zfs, j, fine.x[0] * t_model)
                rows.append(
                    {
                        "detuning_over_J": ratio,
                        "encoding": name,
                        "zfs_MHz": zfs / 1e6,
                        "error_at_1/2J": at_model.infidelity,
                        "leakage_at_1/2J": at_model.leakage,
                        "best_error": best.infidelity,
                        "best_t_over_model": float(fine.x[0]),
                        "best_leakage": best.leakage,
                    }
                )
    # Lindblad: R4 detuning (10 J), large D', with the S = 3/2 relaxation model
    lind = []
    w_tel = 0.5 / prm["T1_p"]  # partner flips (telegraph) dephase the molecule at this rate
    for name, enc in (("inner", ds.INNER), ("outer", ds.OUTER)):
        for f1 in (0.0, 0.2):
            cl = cz_cluster(1.5, prm["gradient_detuning"], 1e9, j)
            relax = ds.NC60Relaxation(prm["T1_e"], f1)
            c_ops = []
            for k in (0, 1):
                c_ops += ds.nc60_collapse_operators(relax, k, cl.dims)
                c_ops.append(
                    math.sqrt(2.0 * w_tel) * ds.embed(ds.spin_operators(1.5)[2], k, cl.dims)
                )
            basis = cl.encoded_basis([enc, enc])
            z = ds.score(ds.free_evolution(cl.static(), t_model), basis, ds.CZ).z_params
            sup = ds.run_open(cl, [ds.Free(t_model)], c_ops)
            ch = ds.channel_score(sup, basis, ds.CZ, z)
            lind.append(
                {
                    "encoding": name,
                    "f_rank1": f1,
                    "infidelity": ch.infidelity,
                    "leakage": ch.leakage,
                    "model_r_cz": prm["r_cz"],
                }
            )
    return {
        "what": "CZ between neighbouring molecules by free evolution under the full secular "
        "dipolar coupling (flip-flop included) at a gradient detuning, scored on the encoding "
        "after virtual Z; at the model's 1/2J and at the best time near it; Lindblad run with "
        "the S = 3/2 relaxation model at R4's T1 and partner-flip dephasing",
        "J_MHz": j / 1e6,
        "t_model_ns": t_model * 1e9,
        "rows": rows,
        "lindblad": lind,
    }


# ------------------------------------------- E: what a CZ layer and the echo cannot remove
def part_e(prm: dict[str, float], d_code: int = 25) -> dict[str, Any]:
    j, a = prm["J_c"], prm["pitch_nm"]
    t_cz, t_round = prm["t_cz"], prm["t_round"]
    gamma = prm["g_e"] * 13.996245e9  # Hz / T
    shells = []
    for (m, n), label in (
        ((1, 0), "nearest"),
        ((1, 1), "diagonal"),
        ((2, 0), "2nd"),
        ((2, 1), "knight"),
    ):
        jr = j / (m * m + n * n) ** 1.5
        shells.append(
            {
                "offset": [m, n],
                "neighbour": label,
                "J_MHz": jr / 1e6,
                "conditional_phase_per_CZ_layer_rad": 2 * math.pi * jr * t_cz,
                "conditional_phase_per_round_rad": 2 * math.pi * jr * t_round,
            }
        )
    patterns = []
    for k in (0, 1, 2, 3, 5, 8):  # gradient along (1, k) / |(1, k)|, k = 0: along x only
        norm = math.hypot(1.0, k)
        nn_proj = (
            min(abs(1.0 / norm), abs(k / norm)) if k else 0.0
        )  # smaller of the x/y projections
        if k == 0:
            res_vec, res_r = (0, 1), 1.0  # the y-neighbours share a frequency
        else:
            res_vec, res_r = (k, -1), math.hypot(k, 1.0)
        jr = j / res_r**3
        rows = {
            "gradient_direction": [1, k],
            "equal_frequency_neighbour": list(res_vec),
            "its_distance_nm": res_r * a,
            "its_J_MHz": jr / 1e6,
            "zz_phase_per_round_rad": 2 * math.pi * jr * t_round,
        }
        for name, m2 in (("spin 1/2", 1.0), ("inner", 4.0), ("outer", 3.0)):
            g = jr / 4.0 * m2  # resonant exchange coupling of the encoded pair
            rows[f"exchange_angle_per_round_{name}_rad"] = 2 * math.pi * g * t_round
            rows[f"full_exchange_time_{name}_us"] = 1e6 / (4.0 * g)
        if k:
            grad = 10.0 * j / (gamma * nn_proj) / (a * 1e-9) * 1e-6  # mT/nm
            # the patch is a diamond |u| + |v| <= d - 1 cells: its extent along the unit
            # gradient (1, k)/|(1, k)| is 2 (d - 1) a max(1, k) / |(1, k)|
            extent = 2 * (d_code - 1) * a * max(1.0, k) / norm
            rows["gradient_mT_per_nm"] = grad
            rows[f"field_range_across_d{d_code}_patch_mT"] = grad * extent
        patterns.append(rows)
    return {
        "what": "couplings that a free-evolution CZ layer or a global echo cannot remove: every "
        "molecule is coupled to all its neighbours at once, and pairs at equal frequency "
        "(along the direction perpendicular to a linear gradient) are neither refocused by "
        "frequency-selective echoes nor detuned against flip-flops",
        "J_nn_MHz": j / 1e6,
        "shells": shells,
        "linear_gradient_patterns": patterns,
        "patch_distance": d_code,
    }


# -------------------------------------------------------------- F: partner reset
def reset_cluster(prm: dict[str, float], enc: ds.Encoding, zfs: float) -> ds.Cluster:
    """Partner (S = 1, axis and field along the line) and molecule (S = 3/2), frame at the
    molecule's selected transition with the partner in m = 0."""
    gamma_b = 13.996245e9 * prm["field"]
    nu_e = prm["g_e"] * gamma_b + zfs * (2.0 * enc[1] + 1.0)
    z_p = prm["g_p"] * gamma_b
    partner = ds.Site(1.0, offset_hz=z_p - nu_e, zfs_hz=prm["D_p"], drive=prm["g_p"] / 2.0)
    mol = ds.Site(1.5, offset_hz=-zfs * (2.0 * enc[1] + 1.0), zfs_hz=zfs, drive=prm["g_e"] / 2.0)
    return ds.Cluster((partner, mol), ((0, 1, prm["J_pe"]),))


def encoded_unitary(cl: ds.Cluster, encs: list[ds.Encoding], gate: np.ndarray) -> np.ndarray:
    v = cl.encoded_basis(encs)
    return v @ gate @ v.conj().T + (np.eye(cl.dim) - v @ v.conj().T)


def _reset_error(cl: ds.Cluster, encs: list[ds.Encoding], u: np.ndarray) -> float:
    """1 - P(molecule in |0>) after the sequence, averaged over the molecule's encoded
    inputs, partner starting in |0>."""
    v = cl.encoded_basis(encs)
    p_ok = 0.0
    for col in (0, 1):  # |p=0, e=0>, |p=0, e=1>
        out = u @ v[:, col]
        p_ok += float(np.sum(np.abs((v.conj().T @ out)[[0, 2]]) ** 2))  # e = 0, p = 0 or 1
    return 1.0 - p_ok / 2.0


def _z_correction(cl: ds.Cluster, encs: list[ds.Encoding], u_free: np.ndarray) -> np.ndarray:
    """exp(-i (c_p Sz_p + c_e Sz_e)) that removes the free evolution's single-qubit phases
    on the encoded subspace (a virtual Z on each spin)."""
    v = cl.encoded_basis(encs)
    ph = np.angle(np.diag(v.conj().T @ u_free @ v))
    alpha, beta = ph[2] - ph[0], ph[1] - ph[0]  # partner bit, molecule bit
    # exp(-i c Sz) adds -c (m1 - m0) to bit 1 relative to bit 0: cancel alpha and beta
    c_p = alpha / (encs[0][1] - encs[0][0])
    c_e = beta / (encs[1][1] - encs[1][0])
    _, _, zp = cl.ops(0)
    _, _, ze = cl.ops(1)
    return np.diag(np.exp(-1j * np.diag(c_p * zp + c_e * ze)))


def model_swap(
    cl: ds.Cluster, encs: list[ds.Encoding], enc: ds.Encoding, j_pe: float, rabi: float | None
) -> ds.GateScore:
    t_cz = 1.0 / (2.0 * abs(j_pe))
    u_free = ds.free_evolution(cl.static(), t_cz)
    zc = _z_correction(cl, encs, u_free)
    cz_step = [ds.Free(t_cz), ds.Ideal(zc)]

    def ry_p(sign: float) -> ds.Ideal:
        return ds.Ideal(
            encoded_unitary(
                cl, encs, np.kron(ds.rotation(math.pi / 2, sign * math.pi / 2), np.eye(2))
            )
        )

    def ry_e(sign: float) -> Any:
        if rabi is None:
            return ds.Ideal(
                encoded_unitary(
                    cl, encs, np.kron(np.eye(2), ds.rotation(math.pi / 2, sign * math.pi / 2))
                )
            )
        return ds.Pulse(1, enc[1], math.pi / 2, sign * math.pi / 2, 1.0 / (4.0 * rabi), "square")

    segs = [ry_p(-1), *cz_step, ry_p(1), ry_e(-1), *cz_step, ry_e(1), ry_p(-1), *cz_step, ry_p(1)]
    return ds.score(ds.run(cl, segs, dt=0.05e-9), cl.encoded_basis(encs), ds.SWAP)


def _reset_with_selective_pulse(
    cl: ds.Cluster,
    encs: list[ds.Encoding],
    enc: ds.Encoding,
    shift: float,
    cnot_e_to_p: np.ndarray,
    dur: float,
    pts: np.ndarray,
    sgrid: np.ndarray,
    sprob: np.ndarray,
) -> tuple[float, float]:
    """Reset error of ideal CNOT(e->p) + a Gaussian pi pulse on the molecule that is
    selective on the partner's m = -1 (carrier offset and DRAG optimised), isolated and
    averaged over the neighbour-coupling offsets."""

    def seq(x: np.ndarray, offset: float = 0.0) -> tuple[ds.Cluster, list[Any]]:
        site = cl.sites[1]
        cl2 = ds.Cluster(
            (cl.sites[0], ds.Site(1.5, site.offset_hz + offset, site.zfs_hz, site.drive)),
            cl.couplings,
        )
        pulse = ds.Pulse(
            1,
            enc[1],
            math.pi,
            0.0,
            dur,
            "gaussian",
            drag=x[1] * 1e-9,
            carrier_hz=shift + x[0] * 1e6,
        )
        return cl2, [ds.Ideal(cnot_e_to_p, None), pulse]

    def cost(x: np.ndarray) -> float:
        c2, segs = seq(x)
        return _reset_error(c2, encs, ds.run(c2, segs))

    res = minimize(
        lambda x: math.log10(max(cost(x), 1e-14)),
        np.array([0.0, 0.0]),
        method="Nelder-Mead",
        options={"xatol": 1e-4, "maxfev": 120},
    )
    errs = []
    for off in pts:
        c2, segs = seq(res.x, off)
        errs.append(_reset_error(c2, encs, ds.run(c2, segs)))
    mean = float(np.sum(sprob * np.interp(sgrid, pts, errs)))
    return cost(res.x), mean


def part_f(
    prm: dict[str, float], zfs: float, spectators: tuple[np.ndarray, np.ndarray]
) -> dict[str, Any]:
    j_pe = prm["J_pe"]
    rows = []
    grid, prob = spectators
    sel = prob > 1e-6
    sgrid, sprob = grid[sel], prob[sel] / prob[sel].sum()
    pts = np.linspace(sgrid.min(), sgrid.max(), 61)
    for name, enc in (("inner", ds.INNER), ("outer", ds.OUTER)):
        encs = [ds.PARTNER_S1, enc]
        cl = reset_cluster(prm, enc, zfs)
        cnot_e_to_p = encoded_unitary(cl, encs, ds.CNOT_10)  # ideal partner pulse (bound)
        shift = -j_pe  # molecule line shift when the partner is in m = -1
        for dur in (40e-9, 80e-9, 160e-9):
            err0, mean = _reset_with_selective_pulse(
                cl, encs, enc, shift, cnot_e_to_p, dur, pts, sgrid, sprob
            )
            rows.append(
                {
                    "encoding": name,
                    "construction": "reset: ideal CNOT(e->p) + selective pi on e (partner m = -1)",
                    "pulse_ns": dur * 1e9,
                    "reset_error_isolated": err0,
                    "reset_error_with_neighbour_couplings": mean,
                }
            )
        # the model's construction: SWAP = CNOT(e->p) CNOT(p->e) CNOT(e->p), each CNOT a
        # free-evolution CZ (1/2|J|) between Ry(-pi/2) and Ry(pi/2) on its target, with the
        # free evolution's single-qubit phases removed by ideal (virtual) Z corrections
        for label, e_pulse in (
            ("ideal molecule pulses (check of the construction)", None),
            ("molecule pulses: square, library Rabi frequency (40 ns pi/2)", 6.25e6),
            ("molecule pulses: square, 25 MHz Rabi frequency", 25e6),
        ):
            sc = model_swap(cl, encs, enc, j_pe, e_pulse)
            rows.append(
                {
                    "encoding": name,
                    "construction": "model swap (3 free-evolution CZs, ideal partner pulses): "
                    + label,
                    "swap_infidelity": sc.infidelity,
                    "swap_leakage": sc.leakage,
                }
            )
    return {
        "what": "partner reset (S = 1 divacancy + S = 3/2 molecule, J_pe with flip-flop at "
        "1.36 GHz detuning, partner pulses ideal as in the bound)",
        "zfs_MHz": zfs / 1e6,
        "J_pe_MHz": j_pe / 1e6,
        "rows": rows,
    }


# ----------------------------------------------- G: S = 3/2 relaxation statistics
def part_g(prm: dict[str, float]) -> dict[str, Any]:
    t1, t = prm["T1_e"], prm["t_round"]
    out = []
    for f1 in (0.0, 0.2):
        w = ds.NC60Relaxation(t1, f1).jump_rates()  # rate i -> j, levels m = 3/2..-3/2
        m = [1.5, 0.5, -0.5, -1.5]
        for name, enc in (("inner", ds.INNER), ("outer", ds.OUTER)):
            idx = [ds.level_index(1.5, x) for x in enc]
            leak = np.mean([sum(w[i, k] for k in range(4) if k not in idx) for i in idx])
            flip = np.mean([sum(w[i, k] for k in idx if k != i) for i in idx])
            kick1 = np.mean([sum(w[i, k] for k in range(4) if abs(m[k] - m[i]) == 1) for i in idx])
            kick2 = np.mean([sum(w[i, k] for k in range(4) if abs(m[k] - m[i]) == 2) for i in idx])
            out.append(
                {
                    "f_rank1": f1,
                    "encoding": name,
                    "leak_per_round": leak * t,
                    "in_code_flip_per_round": flip * t,
                    "events_per_round_dm1": kick1 * t,
                    "events_per_round_dm2": kick2 * t,
                    "spin_half_model_events_per_round": -math.expm1(-t / (2 * t1)),
                }
            )
    # S = 1 partner re-pumped to m = 0: it leaves m = 0 at 2W = 2/(3 T1)
    q_p_model = -math.expm1(-t / (2 * prm["T1_p"]))
    q_p_s1 = -math.expm1(-t * 2.0 / (3.0 * prm["T1_p"]))
    return {
        "what": "per-round statistics of the S = 3/2 molecule's own relaxation (Lindblad model "
        "fitted to the measured T2/T1 ratios; f_rank1 spans the range they allow) and of the "
        "S = 1 partner",
        "rows": out,
        "partner_events_per_round_model": q_p_model,
        "partner_events_per_round_s1": q_p_s1,
    }


def flip_sums(prm: dict[str, float], f1: float, enc: ds.Encoding) -> dict[str, float]:
    """Neighbour- and partner-flip dephasing per round with S = 3/2 and S = 1 statistics
    (same telegraph and lattice model as the strict pipeline, echo-refocused round)."""
    t = prm["t_round"]
    g = part_g_rates(prm, f1, enc)
    a, r = prm["pitch_nm"], prm["r_pe_nm"]

    def z(x: float, k: float) -> float:
        y = k * x
        return 0.5 * (1.0 - math.sin(y) / y) if y > 0 else 0.0

    nb = pf = 0.0
    for m in range(-6, 7):
        for n in range(-6, 7):
            if m == 0 and n == 0:
                continue
            x = math.pi * prm["J_c"] * t / (m * m + n * n) ** 1.5
            nb += g["dm1"] * z(x, 1.0) + g["dm2"] * z(x, 2.0)
            d2 = (m * m + n * n) * a * a + r * r
            jx = abs(prm["J_pe"]) * (r**3 / 2.0) * abs(1.0 - 3.0 * r * r / d2) / d2**1.5
            pf += g["partner"] * z(math.pi * jx * t, 1.0)
    return {"p_nb": min(nb, 0.5), "p_pf": min(pf, 0.5), **g}


def part_g_rates(prm: dict[str, float], f1: float, enc: ds.Encoding) -> dict[str, float]:
    t, t1 = prm["t_round"], prm["T1_e"]
    w = ds.NC60Relaxation(t1, f1).jump_rates()
    m = [1.5, 0.5, -0.5, -1.5]
    idx = [ds.level_index(1.5, x) for x in enc]
    dm1 = float(np.mean([sum(w[i, k] for k in range(4) if abs(m[k] - m[i]) == 1) for i in idx]))
    dm2 = float(np.mean([sum(w[i, k] for k in range(4) if abs(m[k] - m[i]) == 2) for i in idx]))
    leak = float(np.mean([sum(w[i, k] for k in range(4) if k not in idx) for i in idx]))
    flip = float(np.mean([sum(w[i, k] for k in idx if k != i) for i in idx]))
    return {
        "dm1": -math.expm1(-dm1 * t),
        "dm2": -math.expm1(-dm2 * t),
        "leak": -math.expm1(-leak * t),
        "flip": -math.expm1(-flip * t),
        "partner": -math.expm1(-t * 2.0 / (3.0 * prm["T1_p"])),
    }


# -------------------------------------------------- H: drive on detuned neighbours
def part_h(prm: dict[str, float]) -> dict[str, Any]:
    """A selective 80 ns Gaussian pulse on one molecule also drives its neighbours, detuned
    by the gradient (10 J); with S = 3/2 their outer lines sit at Delta +- 2D'."""
    delta = prm["gradient_detuning"]
    rows = []
    for name, enc in (("inner", ds.INNER), ("outer", ds.OUTER)):
        for zfs in (5e6, 10e6, 20e6, 25e6, 30e6, 32.5e6, 35e6, 50e6, 100e6, 200e6):
            ref = optimise_selective(enc, math.pi / 2, zfs, 80e-9, "gaussian", True)
            worst = 0.0
            for sign in (1.0, -1.0):
                cl, u = _selective(
                    enc,
                    math.pi / 2,
                    zfs,
                    80e-9,
                    "gaussian",
                    ref["carrier_MHz"] * 1e6,
                    ref["drag_s"],
                    sign * delta,
                )
                sc = ds.score(u, cl.encoded_basis([enc]), np.eye(2, dtype=complex))
                worst = max(worst, sc.infidelity)
            rows.append({"encoding": name, "zfs_MHz": zfs / 1e6, "neighbour_error": worst})
    return {
        "what": "error on a neighbouring molecule (identity expected, virtual Z free) from a "
        "selective 80 ns X/2 pulse on its neighbour, at the gradient detuning",
        "detuning_MHz": delta / 1e6,
        "rows": rows,
    }


# --------------------------------- I: selectivity and neighbour couplings together
def _job_i(args: tuple[str, float, float, str, float, list[float]]) -> dict[str, Any]:
    """One S = 3/2 gate (encoding, angle, D', pulse family and its parameter) evaluated at
    every neighbour-induced offset, against F(tau1) U F(tau2) as in part C."""
    name, theta, zfs, family, param, offsets = args
    enc = ds.INNER if name == "inner" else ds.OUTER
    m_lower = enc[1]
    target = ds.rotation(theta, 0.0)
    if family == "gaussian":
        opt = optimise_selective(enc, theta, zfs, param, "gaussian", True)

        def segs() -> list[Any]:
            return [
                ds.Pulse(
                    0,
                    m_lower,
                    theta,
                    0.0,
                    param,
                    "gaussian",
                    drag=opt["drag_s"],
                    carrier_hz=opt["carrier_MHz"] * 1e6,
                )
            ]
    else:  # CORPSE at peak Rabi frequency `param` on the selected transition

        def segs() -> list[Any]:
            return [
                ds.Pulse(0, m_lower, ang, ph, ang / (2 * math.pi * param), "square")
                for ang, ph in corpse(theta)
            ]

    dur = sum(s.duration for s in segs())
    dt = min(0.05e-9, dur / 400)

    def unitary(off: float) -> tuple[ds.Cluster, np.ndarray]:
        cl = ds.Cluster((ds.Site(1.5, offset_hz=-zfs * (2 * m_lower + 1) + off, zfs_hz=zfs),))
        return cl, ds.run(cl, segs(), dt=dt)

    cl0, u0 = unitary(0.0)
    basis = cl0.encoded_basis([enc])
    z = ds.score(u0, basis, target).z_params
    errs = np.full((TAU_FRACTIONS.size, TAU_FRACTIONS.size, len(offsets)), np.nan)
    for k, off in enumerate(offsets):
        _, u = unitary(off)
        for i, a in enumerate(TAU_FRACTIONS):
            for j, b in enumerate(TAU_FRACTIONS):
                if a + b > 1.0 + 1e-9:
                    continue
                fa = np.diag(np.exp(-2j * math.pi * off * a * dur * np.array(enc)))
                fb = np.diag(np.exp(-2j * math.pi * off * b * dur * np.array(enc)))
                errs[i, j, k] = ds.score(u, basis, fb @ target @ fa, z).infidelity
    return {
        "encoding": name,
        "theta": theta,
        "zfs": zfs,
        "family": family,
        "param": param,
        "duration": dur,
        "errors": errs,
        "error_isolated": ds.score(u0, basis, target).infidelity,
    }


def part_i(prm: dict[str, float], pool: ProcessPoolExecutor) -> dict[str, Any]:
    grid, prob = spectator_distribution(prm["J_c"])
    keep = prob > 1e-12
    grid, prob = grid[keep], prob[keep] / prob[keep].sum()
    pts = np.linspace(grid.min(), grid.max(), 61)
    zfs_grid = [10e6, 20e6, 50e6, 100e6, 200e6, 500e6, 1000e6]
    jobs = []
    for name, theta, zfs in itertools.product(("inner", "outer"), (math.pi, math.pi / 2), zfs_grid):
        for dur in (10e-9, 20e-9, 40e-9, 80e-9):
            jobs.append((name, theta, zfs, "gaussian", dur, list(pts)))
        for rabi in (25e6, 50e6, 100e6, 200e6):
            jobs.append((name, theta, zfs, "corpse", rabi, list(pts)))
    rows = []
    for res in pool.map(_job_i, jobs, chunksize=2):
        errs = res["errors"]
        best = math.inf
        for i in range(TAU_FRACTIONS.size):
            for j in range(TAU_FRACTIONS.size):
                if not np.isnan(errs[i, j, 0]):
                    best = min(best, float(np.sum(prob * np.interp(grid, pts, errs[i, j]))))
        rows.append(
            {
                "encoding": res["encoding"],
                "gate": "X" if res["theta"] == math.pi else "X/2",
                "zfs_MHz": res["zfs"] / 1e6,
                "pulse": res["family"],
                "param": res["param"] * (1e9 if res["family"] == "gaussian" else 1e-6),
                "param_unit": "ns" if res["family"] == "gaussian" else "MHz Rabi",
                "duration_ns": res["duration"] * 1e9,
                "error_isolated": res["error_isolated"],
                "error_with_neighbours": best,
            }
        )
    return {
        "what": "S = 3/2 selectivity and the neighbour-coupling offsets together: each gate "
        "(Gaussian+DRAG of a given duration, or CORPSE at a given Rabi frequency) on the S = 3/2 "
        "molecule with a static splitting D', averaged over the offset distribution of part C",
        "rows": rows,
    }


def device(args: argparse.Namespace) -> dict[str, Any]:
    prm = r4_parameters()
    path = OUT / "device.json"
    out: dict[str, Any] = (
        json.loads(path.read_text()) if args.parts != "ABCDEFGHI" and path.exists() else {}
    )
    out["parameters"] = prm
    t0 = time.time()
    zfs_ref = args.zfs * 1e6
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        if "A" in args.parts:
            print("A: S = 3/2 selectivity scan", flush=True)
            out["A"] = part_a(pool)
            print(f"   {time.time() - t0:.0f} s", flush=True)
        if "C" in args.parts:
            print("C: neighbour couplings during pulses", flush=True)
            out["C"] = part_c(prm, pool)
            print(f"   {time.time() - t0:.0f} s", flush=True)
        if "I" in args.parts:
            print("I: selectivity and neighbour couplings together", flush=True)
            out["I"] = part_i(prm, pool)
            print(f"   {time.time() - t0:.0f} s", flush=True)
    if "B" in args.parts:
        print("B: 15N state", flush=True)
        out["B"] = part_b(prm, zfs_ref)
    if "D" in args.parts:
        print("D: molecule CZ", flush=True)
        out["D"] = part_d(prm)
    if "E" in args.parts:
        print("E: frequency pattern", flush=True)
        out["E"] = part_e(prm)
    if "F" in args.parts:
        print("F: partner reset", flush=True)
        out["F"] = part_f(prm, zfs_ref, spectator_distribution(prm["J_c"]))
    if "G" in args.parts:
        print("G: S = 3/2 relaxation statistics", flush=True)
        out["G"] = part_g(prm)
        out["G"]["flip_sums"] = [
            {"f_rank1": f1, "encoding": name, **flip_sums(prm, f1, enc)}
            for f1 in (0.0, 0.2)
            for name, enc in (("inner", ds.INNER), ("outer", ds.OUTER))
        ]
    if "H" in args.parts:
        print("H: drive on neighbours", flush=True)
        out["H"] = part_h(prm)
    print(f"device layer done in {time.time() - t0:.0f} s", flush=True)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("layer", choices=["device", "qec", "qec2", "qec3"])
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--zfs", type=float, default=100.0, help="D' (MHz) for parts B and F")
    parser.add_argument("--parts", default="ABCDEFGHI", help="device parts to (re)run")
    args = parser.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    if args.layer == "device":
        res = device(args)
        (OUT / "device.json").write_text(json.dumps(res, indent=1, default=float))
        print(f"wrote {OUT / 'device.json'}")
    elif args.layer == "qec":
        from deep_simulation_qec import qec

        res = qec(args)
        (OUT / "qec.json").write_text(json.dumps(res, indent=1, default=float))
        print(f"wrote {OUT / 'qec.json'}")
    elif args.layer == "qec2":
        from deep_simulation_qec import qec2

        res = qec2(args)
        (OUT / "qec2.json").write_text(json.dumps(res, indent=1, default=float))
        print(f"wrote {OUT / 'qec2.json'}")
    else:
        from deep_simulation_qec import qec3

        res = qec3(args)
        (OUT / "qec3.json").write_text(json.dumps(res, indent=1, default=float))
        print(f"wrote {OUT / 'qec3.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
