"""Coherence relations, toy scaling hooks and diagnostic coherence metrics.

Exact relations (always valid): rate addition, the bound ``T2 <= 2 T1``.
Phenomenological forms (valid functional shapes, coefficients must come from
data): direct / Raman / Orbach spin-lattice relaxation.
TOY hooks (placeholders for pipeline testing only): power-law temperature
extrapolation, spin-bath concentration scaling.

Diagnostic metrics such as ``Q_2q = T2_eff / t_2q`` are *not* universal quality
scores; a qubit with huge T2 and no readout is useless. All coupling constants
are in Hz (cycles/s), so ``J / Gamma2 = J * T2`` counts coupling cycles per T2.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Literal

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray

CoherencePolicy = Literal["star", "hahn", "dd"]


def combine_times(*times: ArrayLike) -> FloatArray:
    """Combine independent decay channels: 1/T = sum_i 1/T_i (infinite T allowed)."""
    rate = np.zeros_like(np.asarray(times[0], dtype=float))
    for t in times:
        rate = rate + 1.0 / np.asarray(t, dtype=float)
    return 1.0 / rate


def enforce_t2_bound(T2: ArrayLike, T1: ArrayLike) -> tuple[FloatArray, npt.NDArray[np.bool_]]:
    """Cap T2 at 2*T1 (physical bound). Returns capped values and a mask of capped samples."""
    T2, T1 = np.asarray(T2, dtype=float), np.asarray(T1, dtype=float)
    bound = 2.0 * T1
    capped = bound < T2
    return np.where(capped, bound, T2), capped


def t1_power_law(
    T1_ref: ArrayLike, T_ref: ArrayLike, T: ArrayLike, exponent: ArrayLike
) -> FloatArray:
    """TOY extrapolation T1(T) = T1_ref * (T_ref / T) ** n."""
    return np.asarray(T1_ref, dtype=float) * (
        np.asarray(T_ref, dtype=float) / np.asarray(T, dtype=float)
    ) ** np.asarray(exponent, dtype=float)


def spin_lattice_rate(
    T: ArrayLike,
    *,
    direct: float = 0.0,
    raman: float = 0.0,
    raman_exponent: float = 9.0,
    orbach: float = 0.0,
    orbach_gap_K: float = 1.0,
) -> FloatArray:
    """Phenomenological 1/T1 = a T + b T^n + c / (exp(Delta/T) - 1).

    The functional forms are standard (direct, Raman, Orbach processes); the
    coefficients have no defaults with physical meaning and must be fitted.
    """
    T = np.asarray(T, dtype=float)
    return direct * T + raman * T**raman_exponent + orbach / np.expm1(orbach_gap_K / T)


def t2_bath_scaled(
    T2_ref: ArrayLike,
    concentration: ArrayLike,
    reference_concentration: float,
    bath_limited_fraction: ArrayLike,
    exponent: float = 1.0,
) -> FloatArray:
    """TOY spin-bath scaling: Gamma2 = Gamma2_ref [(1 - f) + f (c / c_ref)^alpha]."""
    f = np.asarray(bath_limited_fraction, dtype=float)
    ratio = (np.asarray(concentration, dtype=float) / reference_concentration) ** exponent
    gamma = (1.0 / np.asarray(T2_ref, dtype=float)) * ((1.0 - f) + f * ratio)
    return 1.0 / gamma


def effective_t2(
    policy: CoherencePolicy,
    *,
    T2_star: FloatArray | None,
    T2_hahn: FloatArray | None,
    T2_dd: FloatArray | None,
) -> tuple[FloatArray, str]:
    """Pick the coherence time relevant for gates/idling under a declared policy.

    Falls back towards shorter (more conservative) times when the requested one
    is missing. Returns the array and the name of the time actually used.
    """
    order: dict[str, list[tuple[str, FloatArray | None]]] = {
        "dd": [("T2_DD", T2_dd), ("T2_hahn", T2_hahn), ("T2_star", T2_star)],
        "hahn": [("T2_hahn", T2_hahn), ("T2_star", T2_star)],
        "star": [("T2_star", T2_star), ("T2_hahn", T2_hahn)],
    }
    for name, value in order[policy]:
        if value is not None:
            return value, name
    raise ValueError("no coherence time available for this component")


# ------------------------------------------------------------- diagnostics
@dataclass(frozen=True)
class CoherenceMetric:
    name: str
    formula: str
    inputs: tuple[str, ...]
    function: Callable[[Mapping[str, FloatArray]], FloatArray]


def _ratio(num: str, den: str) -> Callable[[Mapping[str, FloatArray]], FloatArray]:
    return lambda v: v[num] / v[den]


COHERENCE_METRICS: dict[str, CoherenceMetric] = {
    m.name: m
    for m in (
        CoherenceMetric(
            "Q_2q",
            "T2_eff(ancilla) / t_2q",
            ("T2_eff_ancilla", "t_2q"),
            _ratio("T2_eff_ancilla", "t_2q"),
        ),
        CoherenceMetric(
            "J_over_Gamma2",
            "J * T2_eff (J in Hz; Gamma2 = 1/T2)",
            ("J_2q", "T2_eff_ancilla"),
            lambda v: np.abs(v["J_2q"]) * v["T2_eff_ancilla"],
        ),
        CoherenceMetric(
            "T2_over_t1q",
            "T2_eff(data) / t_1q",
            ("T2_eff_data", "t_1q"),
            _ratio("T2_eff_data", "t_1q"),
        ),
        CoherenceMetric(
            "T2_over_t2q",
            "T2_eff(data) / t_2q",
            ("T2_eff_data", "t_2q"),
            _ratio("T2_eff_data", "t_2q"),
        ),
        CoherenceMetric(
            "T2_memory_over_round",
            "T2_eff(data) / QEC round time",
            ("T2_eff_data", "t_round"),
            _ratio("T2_eff_data", "t_round"),
        ),
    )
}
