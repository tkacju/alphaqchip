"""Batched state-vector trajectories of the NV register memory with *coherent* errors.

This is the independent, non-Pauli check of the twirled model in
:mod:`alphaqchip.qec.nv_rt_register`. The same physical events are sampled per shot, but:
- a time s in mS = +1 applies the coherent rotation exp(-i phi_k Z_k / 2) to every data nucleus,
  with phi_k = 3 pi A_par_k s;
- the readout's common dwell-time fluctuation X applies exp(-i pi A_par_k X Z_k) to all of them
  together.

The twirled model replaces both with independent-given-the-event Z flips; this module keeps the
interference between them and across rounds.

The measurement records have the same layout as :func:`nv_rt_register.sample_records`, so the
same learned decoder scores both. Measurements are sampled by the Born rule and projected.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np

from alphaqchip.qec.nv_rt_register import Code, NoiseSampler, NVRTParams


class Batch:
    """B independent state vectors of nq qubits (qubit q is bit q of the basis index)."""

    def __init__(self, b: int, nq: int, rng: np.random.Generator):
        self.b, self.nq, self.rng = b, nq, rng
        self.psi = np.zeros((b, 2**nq), dtype=complex)
        self.psi[:, 0] = 1.0
        self.idx = np.arange(2**nq)

    def _bit(self, q: int) -> np.ndarray:
        return (self.idx >> q) & 1

    def x(self, q: int, mask: np.ndarray | None = None) -> None:
        flipped = self.psi[:, self.idx ^ (1 << q)]
        if mask is None:
            self.psi = flipped
        else:
            self.psi = np.where(mask[:, None], flipped, self.psi)

    def z(self, q: int, mask: np.ndarray | None = None) -> None:
        sign = 1 - 2 * self._bit(q)
        if mask is None:
            self.psi = self.psi * sign
        else:
            self.psi = np.where(mask[:, None], self.psi * sign, self.psi)

    def h(self, q: int) -> None:
        b = self._bit(q)
        partner = self.psi[:, self.idx ^ (1 << q)]
        s = 1.0 / math.sqrt(2.0)
        self.psi = s * np.where(b == 0, self.psi + partner, partner - self.psi)

    def s_gate(self, q: int, dagger: bool = False) -> None:
        ph = np.where(self._bit(q) == 1, -1j if dagger else 1j, 1.0)
        self.psi = self.psi * ph

    def controlled(self, ctrl: int, tgt: int, pauli: str) -> None:
        c = self._bit(ctrl) == 1
        if pauli == "Z":
            self.psi = self.psi * np.where(c & (self._bit(tgt) == 1), -1.0, 1.0)
            return
        flipped = self.psi[:, self.idx ^ (1 << tgt)]
        if pauli == "X":
            self.psi = np.where(c, flipped, self.psi)
        else:  # Y = i X Z: Y|0> = i|1>, Y|1> = -i|0>
            ph = np.where(self._bit(tgt) == 1, 1j, -1j)  # phase of the destination bit
            self.psi = np.where(c, flipped * ph, self.psi)

    def rz(self, q: int, phi: np.ndarray) -> None:
        """exp(-i phi Z / 2) per shot."""
        sign = 1 - 2 * self._bit(q)
        self.psi = self.psi * np.exp(-0.5j * np.outer(phi, sign))

    def measure(self, q: int) -> np.ndarray:
        one = self._bit(q) == 1
        p1 = np.sum(np.abs(self.psi[:, one]) ** 2, axis=1)
        out = self.rng.random(self.b) < p1
        keep = np.where(out[:, None], one[None, :], ~one[None, :])
        self.psi = np.where(keep, self.psi, 0.0)
        norm = np.sqrt(np.sum(np.abs(self.psi) ** 2, axis=1))
        self.psi = self.psi / norm[:, None]
        return out

    def reset(self, q: int) -> None:
        out = self.measure(q)
        self.x(q, out)

    def pauli_string(self, pauli: str) -> np.ndarray:
        """P|psi> for a Pauli string on the first len(pauli) qubits."""
        out = self.psi.copy()
        idx = self.idx
        for q, op in enumerate(pauli):
            bit = (idx >> q) & 1
            if op in ("X", "Y"):
                out = out[:, idx ^ (1 << q)]
                bit = (idx >> q) & 1  # bit of the destination index
            if op == "Z":
                out = out * (1 - 2 * bit)
            elif op == "Y":
                out = out * np.where(bit == 1, 1j, -1j)
        return out

    def measure_pauli(self, pauli: str) -> np.ndarray:
        """Projective measurement of a Pauli string; returns outcome bits (1 = eigenvalue -1)."""
        pp = self.pauli_string(pauli)
        expect = np.real(np.sum(np.conj(self.psi) * pp, axis=1))
        p_minus = np.clip(0.5 * (1.0 - expect), 0.0, 1.0)
        out = self.rng.random(self.b) < p_minus
        sgn = np.where(out, -1.0, 1.0)
        self.psi = 0.5 * (self.psi + sgn[:, None] * pp)
        norm = np.sqrt(np.sum(np.abs(self.psi) ** 2, axis=1))
        self.psi = self.psi / norm[:, None]
        return out


def _prepare(bt: Batch, obs: str) -> None:
    for q, op in enumerate(obs):
        if op == "X":
            bt.h(q)
        elif op == "Y":
            bt.h(q)
            bt.s_gate(q)


def coherent_records(
    code: Code,
    prm: NVRTParams,
    rounds: int,
    basis: str,
    shots: int,
    seed: int,
    batch: int = 4000,
    twirl: bool = False,
) -> np.ndarray:
    """Records [shots, n_meas] in the layout of nv_rt_register.sample_records, from state-vector
    trajectories with coherent rotations (``twirl=False``) or with the same rotations replaced by
    their Pauli twirl (``twirl=True``, which must reproduce the Stim model)."""
    if any(v > 0 for v in prm.register.gate_target_error) or any(
        any(x > 0 for x in row) for row in prm.register.gate_spectator_error
    ):
        raise ValueError("gate-table errors are not modelled in the state-vector check")
    n = code.n
    e, r = n, n + 1
    obs = code.logicals[basis]
    rng = np.random.default_rng(seed)
    sampler = NoiseSampler(prm, rng)
    a_par = np.asarray(prm.register.a_par, dtype=float)
    rows = []
    done = 0
    while done < shots:
        b = min(batch, shots - done)
        bt = Batch(b, n + 2, rng)
        _prepare(bt, obs)
        rec: list[np.ndarray] = []
        for _ in range(rounds):
            for s in code.stabilizers:
                bt.reset(e)
                bt.h(e)
                for q, op in enumerate(s):
                    if op != "I":
                        bt.controlled(e, q, op)
                bt.h(e)
                flip, s_plus = _dark_events(sampler, s, b)
                bt.x(e, flip)
                phi = 3.0 * math.pi * np.outer(s_plus, np.abs(a_par))
                _apply_rotations(bt, phi, twirl, rng)
                bt.controlled(e, r, "X")
                m = bt.measure(r)
                m ^= rng.random(b) < prm.readout.error
                rec.append(m)
                x = rng.normal(0.0, sampler.sd_x, b)
                _apply_rotations(bt, 2.0 * math.pi * np.outer(x, a_par), twirl, rng)
        for s in code.stabilizers:
            rec.append(bt.measure_pauli(s))
        rec.append(bt.measure_pauli(obs))
        rows.append(np.stack(rec, axis=1))
        done += b
    return np.concatenate(rows, axis=0)


def _apply_rotations(bt: Batch, phi: np.ndarray, twirl: bool, rng: np.random.Generator) -> None:
    for q in range(phi.shape[1]):
        if twirl:
            bt.z(q, rng.random(bt.b) < np.sin(phi[:, q] / 2.0) ** 2)
        else:
            bt.rz(q, phi[:, q])


def _dark_events(sampler: NoiseSampler, stab: str, b: int) -> tuple[np.ndarray, np.ndarray]:
    """The syndrome flips and the +1 dwell time s of the same event model as NoiseSampler.dark,
    returned before twirling (re-derived here so the rotation can stay coherent)."""
    support = [i for i, op in enumerate(stab) if op != "I"]
    prm, rng = sampler.prm, sampler.rng
    t_gates = float(sum(prm.register.gate_time[q] for q in support))
    t_dark = t_gates + 2.0 * prm.t_map
    r_in = 0.5 * (prm.omega + prm.gamma)
    r_out = prm.omega + prm.gamma
    u = rng.random(b)
    start_plus = u < prm.p_plus
    start_minus = (u >= prm.p_plus) & (u < prm.p_plus + prm.p_minus)
    in_plus = start_plus.copy()
    t = np.zeros(b)
    s_plus = np.zeros(b)
    t_tog = np.zeros(b)
    t_tog_gates = np.zeros(b)
    active = np.ones(b, dtype=bool)
    for _ in range(8):
        if not active.any():
            break
        rate = np.where(in_plus, r_out, r_in)
        step = np.where(active, np.minimum(rng.exponential(1.0 / rate), t_dark - t), 0.0)
        s_plus += np.where(in_plus, step, 0.0)
        seg = t
        t = t + step
        tog = ~in_plus
        t_tog += np.where(tog, step, 0.0)
        t_tog_gates += np.where(tog, np.clip(np.minimum(t, t_gates) - seg, 0.0, None), 0.0)
        ended = t >= t_dark - 1e-15
        in_plus = np.where(active & ~ended, ~in_plus, in_plus)
        active &= ~ended
    n_gate = rng.poisson(prm.omega * t_tog_gates)
    n_map = rng.poisson(prm.omega * np.clip(t_tog - t_tog_gates, 0.0, None))
    p_deph = 0.5 * (1.0 - math.exp(-t_gates / prm.t2_dd))
    flip = start_minus.copy()
    flip ^= n_map % 2 == 1
    flip ^= rng.random(b) < p_deph
    rnd = (n_gate > 0) | (s_plus > 0)
    flip = np.where(rnd, rng.random(b) < 0.5, flip)
    return flip, s_plus


def compare(
    code: Code,
    prm: NVRTParams,
    rounds: Sequence[int],
    basis: str,
    train: np.ndarray | None = None,
    shots: int = 40_000,
    seed: int = 99,
) -> dict[str, Any]:
    """Logical error of the coherent trajectories, the twirled trajectories and the Stim model,
    all scored by one decoder learned from Stim (twirled) training records."""
    from alphaqchip.qec.nv_rt_register import lookup_decode, sample_records, wilson

    out: dict[str, Any] = {"code": code.name, "basis": basis, "points": []}
    for i, R in enumerate(rounds):
        tr = sample_records(code, prm, R, basis, 1_000_000, seed + 10 * i)
        row: dict[str, Any] = {"rounds": R}
        for label, rec in (
            ("stim_twirled", sample_records(code, prm, R, basis, shots, seed + 10 * i + 1)),
            (
                "sv_twirled",
                coherent_records(code, prm, R, basis, shots, seed + 10 * i + 2, twirl=True),
            ),
            ("sv_coherent", coherent_records(code, prm, R, basis, shots, seed + 10 * i + 3)),
        ):
            dec = lookup_decode(tr, rec)
            row[label] = {
                "p": dec["errors"] / dec["shots"],
                "ci95": wilson(dec["errors"], dec["shots"]),
                "unseen": dec["unseen_fraction"],
            }
        out["points"].append(row)
    return out
