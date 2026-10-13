"""M4a: the nitrogen nuclear memory of N@C60-type molecules at 5-20 K (Phase IV, Task 4).

**Measured anchor** (Brown et al., PRL 106, 110504 (2011), arXiv:1011.5157; 15N@C60, dilute
2.5e15 cm^-3 in a C60 matrix, X-band, 0.35 T):
- 15N T2n = 135 +- 13 ms at 10 K, in the m_S = +1/2 manifold;
- in the m_S = +-3/2 manifolds T2n is "of similar order" at low temperature, which "indicates
  a nuclear decoherence mechanism which acts similarly for all nuclear spin manifolds";
- T2n ~ 0.6 T1e at 50-80 K (slow-jump, limited by electron flips);
- below 50 K a secondary mechanism limits T2n to ~130 ms;
- T1e reaches seconds at low temperature;
- two-way electron <-> 15N transfer process fidelity 0.88 (BB1 composite: ~0.94).

**Not measured (the targets of M4a):**
- the C9H8O derivative (D = 17.17 MHz) or any functionalised or deuterated variant at
  5-20 K;
- 14N (I = 1, quadrupole) in the derivative;
- the 5 K point;
- the mechanism of the ~130 ms plateau;
- coherence in a dense array.

**Models of T2n(T, m_S) and their discriminating signatures:**
- *Slow jump.* Each electron flip randomises the nuclear phase (hyperfine >> flip rate).
  Rate = escape rate of m_S: Delta m = +-1 rates proportional to |<m'|S+-|m>|^2 (3 for
  3/2 <-> 1/2, 4 for 1/2 <-> -1/2) times w1(T); an optional Delta m = +-2 term w2. Orbach
  w(T) ~ 1 / (exp(Delta / kT) - 1).
- *Bath spectral diffusion* (13C of the C60 matrix, 1H/2H of the derivative): ~ independent of
  T and of m_S; extended by nuclear CPMG; depends on matrix isotopes.
- *Electron flip-flops between molecules:* scales with concentration; ~ independent of T at
  low T; depends on m_S through the flip-flop matrix elements.
- *Instrumental* (field, RF phase): removed by echo and CPMG; independent of sample
  parameters.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

K_B_MEV = 0.0861733  # meV / K


def escape_rates(w1: float, w2: float = 0.0) -> dict[str, float]:
    """Escape rate from each m_S of an S = 3/2 electron with Delta m = 1 rate w1 x |matrix
    element|^2 and Delta m = 2 rate w2 (both per unit matrix element)."""
    return {"3/2": 3 * w1 + w2, "1/2": 3 * w1 + 4 * w1 + w2}


def slow_jump_t2n(w1: float, w2: float = 0.0) -> dict[str, float]:
    r = escape_rates(w1, w2)
    return {k: 1.0 / v for k, v in r.items()}


def orbach_rate(t_k: float, delta_mev: float, a_inv_s: float) -> float:
    """w(T) = a / (exp(Delta / kT) - 1)."""
    x = delta_mev / (K_B_MEV * t_k)
    return a_inv_s / math.expm1(x) if x < 700 else 0.0


@dataclass(frozen=True)
class NoiseModel:
    name: str
    t2_floor_s: float = math.inf  # T-independent floor (bath / flip-flop / instrumental)
    floor_ms_ratio: float = 1.0  # T2n(3/2) / T2n(1/2) of the floor mechanism
    cpmg_gain: float = 1.0  # factor by which nuclear CPMG extends the floor
    concentration_power: float = 0.0  # floor ~ C^-power
    delta_mev: float = 32.0  # Orbach gap (CS2 fit, Morton 2006)
    orbach_a: float = 0.0  # Orbach prefactor (1/s) for the slow-jump term
    w2_over_w1: float = 0.0


def t2n(model: NoiseModel, t_k: float, ms: str = "1/2", concentration_rel: float = 1.0,
        cpmg: bool = False) -> float:
    w1 = orbach_rate(t_k, model.delta_mev, model.orbach_a)
    sj = escape_rates(w1, model.w2_over_w1 * w1)[ms]
    floor = model.t2_floor_s * (model.cpmg_gain if cpmg else 1.0) * concentration_rel ** (
        -model.concentration_power)
    if ms == "3/2":
        floor *= model.floor_ms_ratio
    rate = sj + (1.0 / floor if math.isfinite(floor) else 0.0)
    return 1.0 / rate if rate > 0 else math.inf


def competing_models() -> list[NoiseModel]:
    """Calibrated to Brown 2011 for pristine 15N@C60 (plateau ~130 ms below 50 K; T2n ~ 0.6 T1e
    at 50-80 K is not used to set the Orbach prefactor, which is chosen to put the slow-jump
    term at T2n ~ 30 ms at 60 K)."""
    a = 1.0 / (0.03 * (escape_rates(1.0)["1/2"])) * math.expm1(32.0 / (K_B_MEV * 60.0))
    return [
        NoiseModel("slow jump only (Phase II/III H2)", orbach_a=a),
        NoiseModel("bath spectral diffusion floor", t2_floor_s=0.13, floor_ms_ratio=1.0,
                   cpmg_gain=10.0, orbach_a=a),
        NoiseModel("intermolecular flip-flops", t2_floor_s=0.13, floor_ms_ratio=0.6,
                   cpmg_gain=1.5, concentration_power=1.0, orbach_a=a),
        NoiseModel("instrumental", t2_floor_s=0.13, floor_ms_ratio=1.0, cpmg_gain=30.0,
                   orbach_a=a),
    ]


def signature_table(temps: tuple[float, ...] = (5.0, 10.0, 20.0, 40.0, 60.0)
                    ) -> list[dict[str, Any]]:
    rows = []
    for m in competing_models():
        row: dict[str, Any] = {"model": m.name}
        for tk in temps:
            row[f"T2n(1/2) {tk:g} K"] = t2n(m, tk, "1/2")
            row[f"T2n(3/2) {tk:g} K"] = t2n(m, tk, "3/2")
        row["ratio 3/2 : 1/2 at 10 K"] = t2n(m, 10.0, "3/2") / t2n(m, 10.0, "1/2")
        row["CPMG gain at 10 K"] = t2n(m, 10.0, "1/2", cpmg=True) / t2n(m, 10.0, "1/2")
        row["T2n at 10 K, concentration x0.1 / x1"] = (
            t2n(m, 10.0, "1/2", concentration_rel=0.1) / t2n(m, 10.0, "1/2"))
        rows.append(row)
    return rows


# ------------------------------------------------------------------ value of information
@dataclass(frozen=True)
class VoIInputs:
    """Subjective inputs, stated explicitly (all [A]):
    - the prior on log10 T2n (s) of the derivative in the storage manifold at 5 K: a normal
      distribution with mean mu and sd sd;
    - the cost of M4a and of the programme step it gates (M4b single-molecule work and later);
    - the stop threshold (17 ms) and the margin threshold (0.1 s)."""
    mu_log10: float = math.log10(0.08)
    sd_log10: float = 0.5
    cost_m4a: float = 15e3
    cost_gated: float = 250e3
    stop_below_s: float = 0.017
    go_above_s: float = 0.1


def voi(inp: VoIInputs) -> dict[str, float]:
    from math import erf, log10, sqrt

    def cdf(x: float) -> float:
        return 0.5 * (1 + erf((x - inp.mu_log10) / (inp.sd_log10 * sqrt(2))))

    p_stop = cdf(log10(inp.stop_below_s))
    p_go = 1 - cdf(log10(inp.go_above_s))
    p_mid = 1 - p_stop - p_go
    avoided = p_stop * inp.cost_gated
    return {"p_stop": p_stop, "p_conditional": p_mid, "p_go": p_go,
            "expected_avoided_spend": avoided, "per_euro": avoided / inp.cost_m4a}


def voi_sensitivity() -> list[dict[str, Any]]:
    out = []
    for mu in (0.02, 0.05, 0.08, 0.135, 0.3):
        for sd in (0.3, 0.5, 0.8):
            for cost_gated in (150e3, 250e3, 500e3):
                for cost_m4a in (10e3, 20e3, 40e3):
                    r = voi(VoIInputs(math.log10(mu), sd, cost_m4a, cost_gated))
                    out.append({"prior_median_s": mu, "prior_sd_log10": sd,
                                "cost_gated_eur": cost_gated, "cost_m4a_eur": cost_m4a, **r})
    return out


def info() -> dict[str, Any]:
    return {"anchor": "Brown 2011, 15N T2n 135 ms at 10 K (m_S = +1/2), similar in +-3/2",
            "models": [m.name for m in competing_models()],
            "example_ratio_slow_jump": slow_jump_t2n(1.0)["3/2"] / slow_jump_t2n(1.0)["1/2"],
            "numpy": np.__version__}
