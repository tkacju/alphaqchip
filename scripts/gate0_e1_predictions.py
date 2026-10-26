"""Experimental Gate 0, WS2: E1 model predictions on the pre-registered grids.

**Analysis.** The noise-free model signals are analysed with the same estimator the partner
will use (``e1_analysis.fit``), so predictions and data are compared like for like.

**Model.** Phase III's exact level-averaged readout channel (site 1478, 0.5 T, p_n = 0.8),
with two changes from Phase IV:
- **One continuous block per exposure.** Each exposure of N repetitions is one channel of
  N repetitions. The channel traces the electron at block boundaries, so composing shorter
  blocks cuts real correlations. Phase IV composed 200-repetition blocks; the convergence
  table below quantifies that error.
- **The echo.** Rate settings carry a global RF pi at mid-exposure: two half-blocks around an
  ideal pi on both nuclei. ZZ settings have no echo.

**Observables, as the laboratory measures them:**
- ZQ: the XX+YY and XY-YX correlators averaged over the four preparation phases;
- SQ: (X_a + X_b) / 2 with cos / sin phase weights;
- ZZ: Z_a Z_b averaged over the phases.

**Grids** follow the pre-registered rule (``e1_analysis.simulate.grids_from_pilot``), with
the model's own SQ rate as the pilot.

Output: docs/experimental_gate0/data/e1_predictions.json.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase4 import e1_sequence as e1
from alphaqchip.phase4 import nv_register as nr
from e1_analysis.fit import fit_complex_decay
from e1_analysis.simulate import grids_from_pilot

OUT = Path("docs/experimental_gate0/data")
PHASES = (0.0, 90.0, 180.0, 270.0)
P_N = 0.8
N_T2 = 20_000
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2, dtype=complex)
O_ZQX = np.kron(SX, SX) + np.kron(SY, SY)
O_ZQY = np.kron(SX, SY) - np.kron(SY, SX)
O_SQ = 0.5 * (np.kron(SX, I2) + np.kron(I2, SX))
O_ZZ = np.kron(SZ, SZ)
U_PI = np.kron(-1j * SX, -1j * SX)  # ideal global RF pi about x


class Model:
    def __init__(self, branch: str):
        tab = lp.site_table(2.5, 0.7)
        ob = {x["orbit"]: x for x in lp.orbit_summary(tab)}[1478]
        self.mem = [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]]
        self.branch = branch
        self.cache: dict[int, Any] = {}

    def channel(self, n: int) -> Any:
        if n not in self.cache:
            self.cache[n] = nr.readout_channel(self.mem, o.Field(0.5), repetitions=n,
                                               branch=self.branch)
        return self.cache[n]

    def evolve(self, rho: Any, n: int, echo: bool) -> Any:
        """n repetitions; with ``echo`` the pi sits at the time midpoint (n is even) and is
        applied at n = 0 too, as in the laboratory sequence."""
        if echo and n % 2:
            raise ValueError("echo settings need an even n")
        half = n // 2 if echo else n
        r = e1.apply_blocks(self.channel(half), rho, 1) if half else rho
        if not echo:
            return r
        r = U_PI @ r @ U_PI.conj().T
        return e1.apply_blocks(self.channel(half), r, 1) if half else r

    def signals(self, n: int, echo: bool, zq_angle_deg: float = 0.0) -> dict[str, float]:
        zx = zy = sx = sy = zz = 0.0
        for ph in PHASES:
            rho = self.evolve(e1.prepared_state(P_N, math.radians(ph),
                                                math.radians(zq_angle_deg)), n, echo)
            zx += float(np.real(np.trace(O_ZQX @ rho))) / 4
            zy += float(np.real(np.trace(O_ZQY @ rho))) / 4
            e_sq = float(np.real(np.trace(O_SQ @ rho)))
            sx += 0.5 * math.cos(math.radians(ph)) * e_sq
            sy += 0.5 * math.sin(math.radians(ph)) * e_sq
            zz += float(np.real(np.trace(O_ZZ @ rho))) / 4
        return {"zq_x": zx, "zq_y": zy, "sq_x": sx, "sq_y": sy, "zz": zz}


def fit_rate(ns: list[int], xs: list[float], ys: list[float]) -> dict[str, float]:
    v = np.full(len(ns), 1e-8)  # noise-free: uniform weights
    f = fit_complex_decay(ns, xs, ys, v, v)
    resid = math.sqrt(f.chi2 * 1e-8 / max(len(ns), 1))
    return {"gamma": f.gamma, "amplitude": f.amplitude, "rms_residual": resid}


def protocol(branch: str) -> dict[str, Any]:
    m = Model(branch)
    # pilot: the model's SQ rate, from a short continuous-block scan
    pilot_ns = [0, 200, 400, 800, 1600]
    s = [m.signals(n, True) for n in pilot_ns]
    gamma_pilot = fit_rate(pilot_ns, [x["sq_x"] for x in s], [x["sq_y"] for x in s])["gamma"]
    grids = grids_from_pilot(gamma_pilot, n_zz=N_T2)
    out: dict[str, Any] = {"pilot_gamma_sq_per_rep": gamma_pilot, "grids": grids}
    sq = [m.signals(n, True) for n in grids["sq"]]
    fsq = fit_rate(grids["sq"], [x["sq_x"] for x in sq], [x["sq_y"] for x in sq])
    zq, zq_t1 = {}, {}
    t1_ns = [n for n in grids["zq"] if n <= grids["zq_t1_max"][0]]
    for ang in (0.0, 120.0, 240.0):
        rows = [m.signals(n, True, ang) for n in grids["zq"]]
        zq[f"{ang:g}"] = fit_rate(grids["zq"], [x["zq_x"] for x in rows],
                                  [x["zq_y"] for x in rows])
        k = len(t1_ns)
        zq_t1[f"{ang:g}"] = fit_rate(t1_ns, [x["zq_x"] for x in rows[:k]],
                                     [x["zq_y"] for x in rows[:k]])
    zz = {f"{ang:g}": m.signals(N_T2, False, ang)["zz"] - m.signals(0, False, ang)["zz"]
          for ang in (0.0, 120.0, 240.0)}
    zz_abs = {f"{ang:g}": m.signals(N_T2, False, ang)["zz"] for ang in (0.0, 120.0, 240.0)}
    out.update({
        "gamma_sq_per_rep": fsq["gamma"], "sq_fit": fsq, "zq_fits_full": zq,
        "zq_fits_t1": zq_t1,
        "zq_backaction_per_rep": zq_t1["0"]["gamma"],
        "R_t1_phase0": zq_t1["0"]["gamma"] / fsq["gamma"],
        "zq_backaction_per_rep_full": zq["0"]["gamma"],
        "R_full_phase0": zq["0"]["gamma"] / fsq["gamma"],
        "R_full_by_zq_phase": {k: v["gamma"] / fsq["gamma"] for k, v in zq.items()},
        "zz_at_n_t2": zz_abs, "zz_change_at_n_t2": zz,
        "dZZ_signed": zz_abs["240"] - zz_abs["0"],
    })
    # the pitfall the matched design avoids: fractional losses at a common exposure
    for n_common in (2_000, 20_000):
        a, b = m.signals(0, True), m.signals(n_common, True)
        loss_zq = 1 - math.hypot(b["zq_x"], b["zq_y"]) / math.hypot(a["zq_x"], a["zq_y"])
        loss_sq = 1 - math.hypot(b["sq_x"], b["sq_y"]) / math.hypot(a["sq_x"], a["sq_y"])
        out[f"naive_loss_ratio_at_n_{n_common}"] = loss_zq / loss_sq
    return out


def convergence() -> dict[str, Any]:
    """Block-length convergence of the exposure channel (no echo, phi = 0, ZQ phase 0)."""
    rows: dict[str, Any] = {}
    for branch in ("flip", "no_flip"):
        m = Model(branch)
        rho0 = e1.prepared_state(P_N, 0.0)
        for n in (2_000, 4_000):
            for blk in (1, 10, 50, 200, 1_000, n):
                rho = e1.apply_blocks(m.channel(blk), rho0, n // blk)
                obs = e1.observables(rho)
                rows[f"{branch}|N={n}|block={blk}"] = {
                    "sq_rate_per_rep": -math.log(obs["sq"] / 0.4) / n,
                    "zq_rate_per_rep": -math.log(obs["zq"] / 0.16) / n}
    return rows


def main() -> None:
    t0 = time.time()
    out: dict[str, Any] = {"site": 1478, "field_t": 0.5, "p_n": P_N, "n_t2": N_T2,
                           "convergence": convergence()}
    for branch in ("flip", "no_flip"):
        out[branch] = protocol(branch)
        print(branch, {k: out[branch][k] for k in ("gamma_sq_per_rep", "zq_backaction_per_rep",
                                                   "R_t1_phase0", "R_full_phase0", "dZZ_signed")},
              flush=True)
    out["runtime_s"] = time.time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "e1_predictions.json").write_text(json.dumps(out, indent=1, default=float))
    print(f"wrote {OUT / 'e1_predictions.json'} ({out['runtime_s']:.0f} s)")


if __name__ == "__main__":
    main()
