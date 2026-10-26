"""QEC with protected 13C pairs in a single-NV register (Phase III, A4).

**Code.** The three-qubit phase-flip code on three protected pairs (logical data X_L-basis
memory, stabilisers X_L1 X_L2 and X_L2 X_L3). It is a diagnostic: it corrects logical Z_L
errors only. The [[5,1,3]] code needs Z-type checks on pairs. Those require a logical Z_L
coupling (Delta A) or a decode, and are costed analytically in
:func:`five_qubit_lower_bound`.

**One stabiliser measurement** (every step from the explicit models):
1. **UROT (pi/2) on each support pair**: RF at the pair's mS = -1 frequency with the electron in
   -1. A T1 jump leaves the pair partly rotated: with probability ``p_urot`` the pair is
   scrambled (leaked or logical error, 1/2 each).
2. **Electron prepared in |+>; joint CROT on each support pair.** A T1 jump during a CROT
   (``p_crot_t1``) randomises the syndrome and scrambles that pair. Design and control errors
   (``p_crot_coh``) give a logical Z_L on the pair.
3. **Readout block** (N repetitions): every data pair leaks with ``p_leak_block`` and picks up
   a residual Z_L with ``p_z_block``. The syndrome is flipped with ``p_meas``.
4. **Idle 13C-bath dephasing** of every pair over the round time: Z_L with ``p_bath_round``.

**Leakage.** A leaked pair returns a random bit in every stabiliser that contains it and in the
final measurement. There is no seepage (conservative). With ``leak_flags`` (labelled what-if:
perfect, free parity checks) the decoder also sees which pairs leaked.

**Decoding:** a maximum-likelihood lookup over the full record, trained on independent shots
(as alphaqchip.qec.nv_rt_register). The error per round comes from rounds 1-3 (fit_rounds).
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

from alphaqchip.qec.nv_rt_register import fit_rounds, lookup_decode, wilson

SUPPORTS = ((0, 1), (1, 2))


@dataclass(frozen=True)
class PairQECParams:
    p_urot: float  # per support pair per stabiliser
    p_crot_t1: float  # per support pair per stabiliser
    p_crot_coh: float  # per support pair per stabiliser (logical Z_L)
    p_leak_block: float  # per data pair per readout block
    p_z_block: float  # per data pair per readout block
    p_meas: float  # syndrome / final readout flip
    p_bath_round: float  # per data pair per round
    t_round: float  # s
    leak_flags: bool = False
    label: str = ""


def sample(prm: PairQECParams, rounds: int, shots: int, seed: int) -> np.ndarray:
    """Records: rounds x 2 syndrome bits (+ leak flags) + 3 final data bits + the prepared
    logical value (random per shot; the label the lookup decoder must recover)."""
    rng = np.random.default_rng(seed)
    prepared = rng.random(shots) < 0.5  # logical |+++> (0) or |---> (1), the label
    z = np.repeat(prepared[:, None], 3, axis=1)  # X_L frame of each pair (1 = flipped)
    leak = np.zeros((shots, 3), dtype=bool)
    rec = []
    for _ in range(rounds):
        for sup in SUPPORTS:
            syn = np.zeros(shots, dtype=bool)
            rand_syn = np.zeros(shots, dtype=bool)
            for q in sup:
                scr = rng.random(shots) < prm.p_urot
                t1 = rng.random(shots) < prm.p_crot_t1
                scr |= t1
                rand_syn |= t1
                lk = scr & (rng.random(shots) < 0.5)
                leak[:, q] |= lk
                z[:, q] ^= scr & ~lk & (rng.random(shots) < 0.5)
                z[:, q] ^= rng.random(shots) < prm.p_crot_coh
            for q in sup:
                syn ^= z[:, q]
                rand_syn |= leak[:, q]
            syn = np.where(rand_syn, rng.random(shots) < 0.5, syn)
            # readout block: every pair exposed
            for q in range(3):
                leak[:, q] |= rng.random(shots) < prm.p_leak_block
                z[:, q] ^= rng.random(shots) < prm.p_z_block
            syn ^= rng.random(shots) < prm.p_meas
            rec.append(syn)
        for q in range(3):
            z[:, q] ^= rng.random(shots) < prm.p_bath_round
        if prm.leak_flags:
            for q in range(3):
                rec.append(leak[:, q].copy())
    final = []
    for q in range(3):
        bit = np.where(leak[:, q], rng.random(shots) < 0.5, z[:, q])
        bit ^= rng.random(shots) < prm.p_meas
        final.append(bit)
    rec.extend(final)
    # the label is the prepared logical value: the decoder must recover it from the record
    rec.append(prepared)
    return np.stack(rec, axis=1)


def evaluate(prm: PairQECParams, rounds: tuple[int, ...] = (1, 2, 3), train: int = 200_000,
             test: int = 100_000, seed: int = 20261016) -> dict[str, Any]:
    pts = []
    for i, r in enumerate(rounds):
        tr = sample(prm, r, train, seed + 10 * i)
        te = sample(prm, r, test, seed + 10 * i + 1)
        dec = lookup_decode(tr, te)
        lo, hi = wilson(dec["errors"], dec["shots"])
        pts.append({"rounds": r, **dec, "p": dec["errors"] / dec["shots"], "ci95": [lo, hi]})
    e0, er, sat = fit_rounds([p["p"] for p in pts], [p["rounds"] for p in pts])
    _, er_hi, _ = fit_rounds([p["ci95"][1] for p in pts], [p["rounds"] for p in pts])
    return {"params": asdict(prm), "points": pts, "eps_prep": e0, "eps_round": er,
            "eps_round_upper": max(er, er_hi), "saturated": sat}


def five_qubit_lower_bound(t1: float, delta_a_hz: float, n_z_checks: int = 8,
                           gamma_over_omega: float = 2.0) -> dict[str, float]:
    """[[5,1,3]] on protected pairs needs a controlled-Z_L per Z-type check (8 per round for
    its four stabilisers). With pair symmetry broken by Delta A, the shortest controlled-Z_L
    is a conditional phase pi accumulated in mS = -1: t = 1 / (2 Delta A). During it the
    electron leaves -1 at (Omega + gamma) = 3 Omega. Lower bound on the error per round from
    these exposures alone (no gate, readout or leakage error)."""
    om = 1.0 / (3.0 * t1)
    t = 1.0 / (2.0 * delta_a_hz)
    p_one = 1.0 - math.exp(-(1.0 + gamma_over_omega) * om * t)
    return {"t_controlled_z_s": t, "p_jump_per_check": p_one,
            "lower_bound_per_round": 1.0 - (1.0 - 0.5 * p_one) ** n_z_checks}
