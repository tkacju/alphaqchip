"""Exact state-vector phase-flip (repetition) code memory with frozen quasi-static detuning
(Phase IV, Task 5).

**Question.** Each molecule has a detuning delta_i that is frozen over the whole memory
(shared across all rounds). Does the logical error then scale like the Pauli-twirled model
the island samplers use, and how does it scale with d?

**Model** (Hadamard frame: the X-basis memory becomes a bit-flip code):
- Each round, data qubit i receives the coherent rotation exp(-i theta_i X / 2), with
  theta_i = n_win * 2 pi delta_i t_win. n_win windows add coherently within a round.
- The d - 1 parity checks Z_i Z_{i+1} are then measured projectively on the exact state
  vector (2^d amplitudes, per shot); outcomes are flipped classically with p_meas.
- After ``rounds`` rounds, all data are measured.
- Decoding: minimum-weight matching on the space-time graph, with the twirled per-round flip
  probability as the weight.

**Compared, at the same detuning distribution:**
1. exact coherent, delta frozen per shot;
2. Pauli, frozen per shot: independent flips with p_i = sin^2(theta_i / 2) per round,
   theta_i frozen;
3. Pauli i.i.d.: p = E[sin^2(theta / 2)] for every qubit and round (the island model's
   assumption).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from alphaqchip.qec.correlated import per_round


def _matching(d: int, rounds: int, p_flip: float, p_meas: float) -> Any:
    import pymatching

    m = pymatching.Matching()
    n_chk = d - 1
    w_d = math.log((1 - p_flip) / p_flip) if 0 < p_flip < 0.5 else 1.0
    w_m = math.log((1 - p_meas) / p_meas) if 0 < p_meas < 0.5 else w_d
    # detectors: (round t, check j) for t = 0..rounds (the last from the final data readout)
    def node(t: int, j: int) -> int:
        return t * n_chk + j
    for t in range(rounds + 1):
        for i in range(d):  # data i flips checks i-1 and i
            left, right = i - 1, i
            if left < 0:
                m.add_boundary_edge(node(t, right), fault_ids={0} if i == 0 else set(),
                                    weight=w_d, merge_strategy="smallest-weight")
            elif right > n_chk - 1:
                m.add_boundary_edge(node(t, left), fault_ids=set(), weight=w_d,
                                    merge_strategy="smallest-weight")
            else:
                m.add_edge(node(t, left), node(t, right), fault_ids=set(), weight=w_d,
                           merge_strategy="smallest-weight")
        if t < rounds:
            for j in range(n_chk):
                m.add_edge(node(t, j), node(t + 1, j), fault_ids=set(), weight=w_m,
                           merge_strategy="smallest-weight")
    return m


def run(d: int, rounds: int, sigma_theta: float, p_meas: float, shots: int, mode: str,
        seed: int = 1, batch: int = 2000) -> dict[str, Any]:
    """mode: 'coherent' (exact, frozen), 'pauli_frozen', 'pauli_iid'. sigma_theta: rms of the
    per-round rotation angle theta_i (rad), Gaussian, frozen per shot and qubit."""
    rng = np.random.default_rng(seed)
    p_mean = float(np.mean(np.sin(rng.normal(0, sigma_theta, 200_000) / 2) ** 2))
    matching = _matching(d, rounds, p_mean, p_meas)
    n_chk = d - 1
    dim = 2**d
    bits = ((np.arange(dim)[:, None] >> np.arange(d)[None, :]) & 1).astype(np.int8)
    parity = np.zeros((dim, n_chk), dtype=np.int8)
    for j in range(n_chk):
        parity[:, j] = bits[:, j] ^ bits[:, j + 1]
    errors = done = 0
    while done < shots:
        b = min(batch, shots - done)
        theta = rng.normal(0, sigma_theta, (b, d))
        syn = np.zeros((b, rounds + 1, n_chk), dtype=np.int8)
        final = np.zeros((b, d), dtype=np.int8)
        if mode == "coherent":
            psi = np.zeros((b, dim), dtype=complex)
            psi[:, 0] = 1.0
            c, s = np.cos(theta / 2), -1j * np.sin(theta / 2)
            for t in range(rounds):
                for i in range(d):  # exp(-i theta X / 2) on qubit i
                    flip = np.arange(dim) ^ (1 << i)
                    psi = c[:, i:i + 1] * psi + s[:, i:i + 1] * psi[:, flip]
                for j in range(n_chk):  # projective Z_j Z_{j+1}
                    p1 = np.sum(np.abs(psi) ** 2 * parity[None, :, j], axis=1)
                    out = (rng.random(b) < p1).astype(np.int8)
                    keep = parity[None, :, j] == out[:, None]
                    psi = np.where(keep, psi, 0)
                    psi /= np.linalg.norm(psi, axis=1, keepdims=True)
                    syn[:, t, j] = out ^ (rng.random(b) < p_meas)
            # final data measurement in the computational basis
            prob = np.abs(psi) ** 2
            cum = np.cumsum(prob, axis=1)
            idx = (cum < rng.random((b, 1))).sum(axis=1).clip(0, dim - 1)
            final = bits[idx]
        else:
            x = np.zeros((b, d), dtype=np.int8)
            for t in range(rounds):
                p = (np.sin(theta / 2) ** 2) if mode == "pauli_frozen" else np.full((b, d),
                                                                                      p_mean)
                x ^= (rng.random((b, d)) < p).astype(np.int8)
                syn[:, t] = (x[:, :-1] ^ x[:, 1:]) ^ (rng.random((b, n_chk)) < p_meas)
            final = x
        syn[:, rounds] = final[:, :-1] ^ final[:, 1:]
        det = syn.copy()
        det[:, 1:] ^= syn[:, :-1]
        pred = matching.decode_batch(det.reshape(b, -1).astype(np.uint8))
        logical = final[:, 0]  # the first data bit (boundary edge on the left carries fault 0)
        errors += int(np.sum((pred[:, 0] ^ logical) != 0))
        done += b
    return {"d": d, "rounds": rounds, "mode": mode, "sigma_theta": sigma_theta,
            "p_mean": p_mean, "shots": shots, "errors": errors,
            "per_round": per_round(errors / shots, rounds)}


def theta_rms(sigma_hz: float, t_window: float, n_windows: int, tracking: float = 1.0) -> float:
    """rms rotation per round for n_windows coherent windows of t_window at a quasi-static
    rms detuning sigma_hz (reduced by a tracking factor)."""
    return n_windows * 2 * math.pi * (sigma_hz / tracking) * t_window

