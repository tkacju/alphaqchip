"""Precision, pass probability and measurement time of an E1 design.

**Method.**
- **Point variances.** Each point's variance follows from the readout model and the shots:
  ZQ quadratures and ZZ average eight rows (four phases x two receiver signs); SQ uses two
  rows per quadrature. The variance is divided by the number of runs.
- **Rate precision.** The Fisher matrix of z(n) = A exp(-gamma n) exp(i theta) at the
  predicted parameters gives the standard error of each rate.
- **Estimand precision.** The delta method gives the standard errors of R and dZZ.
- **Pass probabilities** follow from a normal approximation to each test rule.

The Monte Carlo check (``simulate`` + ``analyze``) is in the tests.

**Readouts:**
- ``averaged``: room-temperature photon counting, n0 photons per shot, contrast C. The
  variance of e per shot is 4 mu / (n0 C)^2, with mu the mean count.
- ``single_shot``: repetitive nuclear readout with assignment contrast F. The variance per
  shot is about 1 / F^2, and every shot costs an extra ``t_readout_us``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from scipy import stats

from e1_analysis.simulate import Design

PHASE_ROWS = 4
#: the setting families each test needs (controls and references are always needed)
FAMILIES = {"T1": ("zq", "sq"), "T2": ("zz",), "T3": ("zq", "sq")}


@dataclass(frozen=True)
class ReadoutModel:
    kind: str = "averaged"  # or "single_shot"
    n0: float = 0.03
    contrast: float = 0.30
    fidelity: float = 0.9  # single-shot assignment contrast
    t_overhead_us: float = 220.0
    t_readout_us: float = 0.0  # extra per shot (single-shot readout)

    def var_e_per_shot(self) -> float:
        if self.kind == "single_shot":
            return 1.0 / self.fidelity**2
        mu = self.n0 * (1.0 - self.contrast / 2.0)
        return 4.0 * mu / (self.n0 * self.contrast) ** 2


READOUTS = {
    "averaged": ReadoutModel(),
    "averaged_SIL": ReadoutModel(n0=0.10),
    "single_shot_14N": ReadoutModel(kind="single_shot", fidelity=0.9, t_readout_us=120_000.0),
}


@dataclass(frozen=True)
class Prediction:
    a_zq: float = 0.576
    a_sq: float = 0.72
    gamma_zq_on: float = 1.25e-5
    gamma_zq_off: float = 1.0e-6
    gamma_sq_on: float = 1.37e-3
    gamma_sq_off: float = 2.0e-5
    dzz: float = 0.16  # signed, mapped (mapping contrast 0.9 x 0.178), at n_T2


def rate_se(n: list[int], amp: float, gamma: float, var_point: float) -> float:
    """Standard error of gamma from the Fisher matrix (equal point variance, both
    quadratures, theta = 0)."""
    nn = np.asarray(n, dtype=float)
    e = np.exp(-gamma * nn)
    jx = np.stack([e, -amp * nn * e, np.zeros_like(nn)], axis=1)
    jy = np.stack([np.zeros_like(nn), np.zeros_like(nn), amp * e], axis=1)
    fisher = (jx.T @ jx + jy.T @ jy) / var_point
    return float(math.sqrt(np.linalg.inv(fisher)[1, 1]))


def evaluate(design: Design, pred: Prediction, ro: ReadoutModel, r_threshold: float = 0.1,
             sigma: float = 3.0, t2_min: float = 0.08,
             t3_r: tuple[float, float] = (0.003, 0.035),
             t3_rate: tuple[float, float] = (5e-6, 2.5e-5)) -> dict[str, Any]:
    v = ro.var_e_per_shot() / design.runs
    s = design.shots_per_row
    v_zq = v / (2 * PHASE_ROWS * s["zq"])  # 4 phases x 2 receiver signs
    v_sq = v / (2 * s["sq"])  # (e_0 - e_180) / 2, per quadrature
    v_zz = v / (2 * PHASE_ROWS * s["zz"])
    zq_full = design.grids["zq"]
    zq_t1 = [n for n in zq_full if n <= design.grids["zq_t1_max"][0]]  # T1 fits only these
    se = {"zq_on": rate_se(zq_t1, pred.a_zq, pred.gamma_zq_on, v_zq),
          "zq_off": rate_se(zq_t1, pred.a_zq, pred.gamma_zq_off, v_zq),
          "zq_on_full": rate_se(zq_full, pred.a_zq, pred.gamma_zq_on, v_zq),
          "zq_off_full": rate_se(zq_full, pred.a_zq, pred.gamma_zq_off, v_zq),
          "sq_on": rate_se(design.grids["sq"], pred.a_sq, pred.gamma_sq_on, v_sq),
          "sq_off": rate_se(design.grids["sq"], pred.a_sq, pred.gamma_sq_off, v_sq)}
    gz = pred.gamma_zq_on - pred.gamma_zq_off
    gs = pred.gamma_sq_on - pred.gamma_sq_off
    ss = math.hypot(se["sq_on"], se["sq_off"])
    r = gz / gs

    def r_se(sz: float) -> float:
        return math.sqrt(sz**2 / gs**2 + r**2 * ss**2 / gs**2)

    sz = math.hypot(se["zq_on"], se["zq_off"])
    sr = r_se(sz)  # T1
    sz_full = math.hypot(se["zq_on_full"], se["zq_off_full"])
    sr_full = r_se(sz_full)  # T3
    sd = math.sqrt(2 * v_zz)
    phi = stats.norm.cdf
    # gate G5: the last SQ point must stand 3 sigma above zero (no saturation)
    n_end = max(design.grids["sq"])
    snr_end = pred.a_sq * math.exp(-pred.gamma_sq_on * n_end) / math.sqrt(v_sq)
    p_g5 = float(phi(snr_end - 3.0))
    p_t1 = float(phi((r_threshold - sigma * sr - r) / sr)) * p_g5
    p_t2 = float(phi((pred.dzz - sigma * sd - t2_min) / sd))
    p_t3 = float((phi((t3_r[1] - r) / sr_full) - phi((t3_r[0] - r) / sr_full))
                 * (phi((t3_rate[1] - gz) / sz_full) - phi((t3_rate[0] - gz) / sz_full))) * p_g5
    hours = hours_by_family(design, ro)
    return {"rate_se": se, "R": r, "R_se": sr, "R_full_se": sr_full, "dZZ_se": sd,
            "sq_snr_at_n_max": snr_end,
            "p_pass": {"T1": p_t1, "T2": p_t2, "T3": p_t3}, "hours_by_family": hours,
            "hours": {t: sum(hours.get(f, 0.0) for f in (*fams, "control", "ref"))
                      for t, fams in FAMILIES.items()}}


def hours_by_family(design: Design, ro: ReadoutModel) -> dict[str, float]:
    """Measurement time of each setting family, including per-shot overhead and readout."""
    acc: dict[str, float] = {}
    per_shot = ro.t_overhead_us + ro.t_readout_us
    for _, _, _, _, _, _, n, key in design.settings():
        t = PHASE_ROWS * design.shots_per_row[key] * (n * design.t_rep_us + per_shot)
        acc[key] = acc.get(key, 0.0) + t
    acc["ref"] = acc.get("ref", 0.0) + 2 * design.shots_per_row["ref"] * per_shot
    return {k: design.runs * v * 1e-6 / 3600.0 for k, v in acc.items()}


def support_shots(design: Design, pred: Prediction, ro: ReadoutModel,
                  control_frac: float = 0.035, ref_sigma: float = 30.0) -> dict[str, int]:
    """Shots per row for the controls and the references, with margin.
    - Control (G1): 3 sigma <= 3.5 % of the ZQ amplitude, against the 5 % gate. Rows at
      n = 0 are cheap.
    - References: pooled contrast 30 sigma (gate G8 needs 10), so the normalisation gain is
      known to ~3 % and the per-run drift check (G6) is not noise-limited. With single-shot
      readout, 100 shots per row calibrate the assignment."""
    v = ro.var_e_per_shot()
    # the RF-off point averages 8 rows (4 phases x 2 signs) over all runs
    control = math.ceil(9 * v / (2 * PHASE_ROWS * design.runs
                                 * (control_frac * pred.a_zq) ** 2))
    if ro.kind == "single_shot":
        ref = 100
    else:
        mu = ro.n0 + ro.n0 * (1 - ro.contrast)
        ref = math.ceil(ref_sigma**2 * mu / (ro.n0 * ro.contrast) ** 2 / design.runs)
    return {"control": max(control, 10), "ref": max(ref, 10)}


def shots_for(design: Design, pred: Prediction, ro: ReadoutModel, test: str,
              target: float = 0.9) -> tuple[Design, dict[str, Any]]:
    """Size every family to its own requirement:
    - controls and references to their gates;
    - for T1 and T3, SQ until gate G5 passes with probability 0.99, then ZQ until
      P(PASS) >= target;
    - for T2, ZZ until P(PASS) >= target."""
    design = replace(design, shots_per_row={**design.shots_per_row,
                                            **support_shots(design, pred, ro)})
    if test == "T2":
        design = _search(design, pred, ro, ("zz",), lambda ev: ev["p_pass"]["T2"], target)
    else:
        def g5(ev: dict[str, Any]) -> float:
            return float(stats.norm.cdf(ev["sq_snr_at_n_max"] - 3.0))

        design = _search(design, pred, ro, ("sq",), g5, 0.99)
        design = _search(design, pred, ro, ("zq",), lambda ev: ev["p_pass"][test], target)
    return design, evaluate(design, pred, ro)


def _search(design: Design, pred: Prediction, ro: ReadoutModel, fams: tuple[str, ...],
            score: Any, target: float) -> Design:
    lo, hi = 1e-4, 1e4
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if score(evaluate(_scaled(design, fams, mid), pred, ro)) >= target:
            hi = mid
        else:
            lo = mid
    return _scaled(design, fams, hi)


def _scaled(design: Design, fams: tuple[str, ...], k: float) -> Design:
    shots = {f: (max(1, math.ceil(s * k)) if f in fams else s)
             for f, s in design.shots_per_row.items()}
    return replace(design, shots_per_row=shots)
