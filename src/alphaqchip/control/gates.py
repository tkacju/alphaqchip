"""Gate-level error and timing relations.

* Coherence-limited average gate infidelity uses the Pauli-twirled idle channel
  (:mod:`alphaqchip.spin.noise`) on every participating qubit, combined as
  independent processes and converted with r = d/(d+1) * p (d = 2^n). To first
  order for one qubit: r ≈ t/(6 T1) + t/(3 T2).
* CZ from an Ising coupling H = J Sz1 Sz2 (J in Hz) on the m = ±1/2 subspace:
  t = 1 / (2 |J|).
* Stim's DEPOLARIZE1(p)/DEPOLARIZE2(p) have process infidelity p, so the
  parameter matching an average infidelity r is p = r (d+1)/d (3r/2 and 5r/4).
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import numpy.typing as npt

from alphaqchip.device.initialization import compose_errors
from alphaqchip.spin.noise import (
    average_from_process_infidelity,
    idle_process_infidelity,
    process_from_average_infidelity,
)

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray

__all__ = [
    "coherence_limited_infidelity",
    "compose_errors",
    "cz_duration_from_ising",
    "depolarizing_parameter",
    "selective_pulse_duration",
]


def coherence_limited_infidelity(
    duration: ArrayLike, T1: Sequence[ArrayLike], T2: Sequence[ArrayLike]
) -> FloatArray:
    """Average gate infidelity from decoherence of each participating qubit during ``duration``."""
    if len(T1) != len(T2) or not T1:
        raise ValueError("need matching non-empty T1 and T2 sequences (one per qubit)")
    survival = np.ones_like(np.asarray(duration, dtype=float))
    for t1, t2 in zip(T1, T2, strict=True):
        survival = survival * (1.0 - idle_process_infidelity(duration, t1, t2))
    n_qubits = len(T1)
    return average_from_process_infidelity(1.0 - survival, 2**n_qubits)


def cz_duration_from_ising(coupling_hz: ArrayLike) -> FloatArray:
    return 1.0 / (2.0 * np.abs(np.asarray(coupling_hz, dtype=float)))


def selective_pulse_duration(splitting_hz: ArrayLike, factor: float = 1.0) -> FloatArray:
    """Duration of a pulse that spectrally resolves a splitting: factor / |splitting|."""
    return factor / np.abs(np.asarray(splitting_hz, dtype=float))


def depolarizing_parameter(average_infidelity: ArrayLike, n_qubits: int) -> FloatArray:
    """Depolarising-channel parameter (process infidelity) for a given average infidelity."""
    return process_from_average_infidelity(average_infidelity, 2**n_qubits)
