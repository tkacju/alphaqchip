"""Exact density-matrix simulation of one round of the phase-flip code on three protected 13C
pairs (Phase IV, Task 5, NV register). It is independent of Phase III's Pauli-frame sampler.

**System:** the electron qubit {0, -1} (x) pairs A, B, C (two 13C each): 2 x 4^3 = 128
dimensions, density matrix.

**Gates.** Phase III's CROT + common-axis RF construction is coherently wrong (Task 2), so
the corrected DD-only construction is used, as exact unitaries per pair:
1. DD block with the electron parked in 0;
2. a frame wait;
3. electron pi/2;
4. the DD block again, now controlled.

This gives the controlled-X_L(alpha). Pairs are idle during another pair's blocks (assumed
perfect selectivity: an optimistic restriction). Common-mode nuclear phases are invisible
in the code space.

**Round.** For each stabiliser (AB, BC):
- electron reset to 0;
- the two pre-rotation blocks;
- pi/2;
- the two controlled blocks;
- pi/2;
- projective electron measurement;
- the Phase III readout block on all three pairs (exact level-averaged nuclear channel,
  both readout branches averaged).

Then a lookup correction (a Pauli frame: Z_L on the flagged pair).

**Output.** The logical channel for arbitrary inputs (|0>, |1>, |+>, |+i> of the code): its
logical Pauli error rates, the code-space leakage, and the memory-only (one-basis) error.
The electron T1 is not included here; it is a per-gate floor added separately (Task 2).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase3 import pair_control as pc

ComplexArray = npt.NDArray[np.complex128]
CODE = (1, 2)


@dataclass
class PairGate:
    pre: ComplexArray  # 4x4 on the pair: block with the electron parked + wait
    b0: ComplexArray  # controlled block, electron branch 0
    b1: ComplexArray  # electron branch -1
    alpha: float  # logical axis of X_L(alpha) on the code space
    duration_s: float


def dd_only_gate(nuclei: list[o.Nucleus], fld: o.Field, tau: float, units: int,
                 waits: int = 193) -> PairGate:
    from alphaqchip.phase4 import nv_control as nc

    res = nc.dd_only_cnot(nuclei, fld, tau, units, waits=waits)
    u = pc.dd_unitary(nuclei, fld, tau, units,
                      pc.Pulses(finite=False, timing_resolution=0.0, sequence="CPMG"))
    b = pc.branch_blocks(u, 4)
    hs = o.level_hamiltonians(nuclei, fld, o.ChargeCycle())
    w = np.asarray(expm(-1j * 2 * math.pi * np.asarray(hs[o.G0]) * res["wait_s"]))
    first = b["00"] if res["parked_in"] == "0" else b["11"]
    pre = w @ first
    # logical axis: the branch that flips the code space
    blk0 = (b["00"] @ pre)[np.ix_(CODE, CODE)]
    blk1 = (b["11"] @ pre)[np.ix_(CODE, CODE)]
    flip = blk0 if abs(blk0[1, 0]) > abs(blk1[1, 0]) else blk1
    alpha = float(np.angle(flip[1, 0]) - np.angle(flip[0, 1])) / 2
    return PairGate(pre, b["00"], b["11"], alpha, res["duration_s"])


def readout_channel(nuclei: list[o.Nucleus], fld: o.Field, repetitions: int = 200,
                    branch: str = "average") -> ComplexArray:
    """Level-averaged nuclear channel of one readout block. ``branch``: "flip" (an MW pi in
    every repetition), "no_flip", or "average" (the mean of the two channels). Averaging the
    channels is valid only for states whose deterministic phase is branch independent (the
    pair's ZQ coherence); single-nucleus coherence needs a fixed, known branch."""
    cyc = o.ChargeCycle()
    hs = o.level_hamiltonians(nuclei, fld, cyc)
    chans = {}
    for flips in (True, False):
        blk = o.ReadoutBlock(repetitions=repetitions, t_laser=1e-6, t_wait=0.5e-6, t_mw=1e-6,
                             flips=flips)
        prop = o.block_propagator(cyc, hs, blk)
        chans["flip" if flips else "no_flip"] = o.nuclear_channel(prop, 4, o.ground_start())
    if branch == "average":
        return 0.5 * (chans["flip"] + chans["no_flip"])
    return chans[branch]


class Register:
    """rho indexed (e, A, B, C, e', A', B', C') with dims (2, 4, 4, 4)."""

    def __init__(self, gate: PairGate, chan: ComplexArray | None):
        self.g = gate
        self.chan = chan.reshape(4, 4, 4, 4) if chan is not None else None  # [i,k,j,l]
        self.beta = 0.0

    def calibrate(self, psi: ComplexArray, pairs: tuple[int, int] = (0, 1)) -> float:
        """Electron phase that makes a code state's Hadamard test deterministic (a one-time
        calibration of the branch phase; no readout noise)."""
        h = np.asarray(np.array([[1, 1], [1, -1]]) / math.sqrt(2), dtype=np.complex128)
        rho = np.zeros((2, 4, 4, 4, 2, 4, 4, 4), dtype=complex)
        rho[0, :, :, :, 0] = np.outer(psi, psi.conj()).reshape(4, 4, 4, 4, 4, 4)
        for q in pairs:
            rho = self._apply_pair(rho, self.g.pre, q)
        rho = self._apply_e(rho, h)
        for q in pairs:
            rho = self._controlled(rho, q)
        c = np.einsum("abcabc->", rho[0, :, :, :, 1])
        self.beta = float(np.angle(c))
        return self.beta

    @staticmethod
    def _apply_pair(rho: ComplexArray, u: ComplexArray, pair: int) -> ComplexArray:
        ax = 1 + pair
        r = np.moveaxis(rho, (ax, ax + 4), (0, 1))
        r = np.tensordot(u, r, axes=(1, 0))
        r = np.tensordot(r, u.conj().T, axes=(1, 0))
        r = np.moveaxis(r, (0, r.ndim - 1), (ax, ax + 4))
        return r

    @staticmethod
    def _apply_e(rho: ComplexArray, u: ComplexArray) -> ComplexArray:
        r = np.tensordot(u, rho, axes=(1, 0))
        r = np.tensordot(r, u.conj().T, axes=(4, 0))
        return np.moveaxis(r, -1, 4)

    def _controlled(self, rho: ComplexArray, pair: int) -> ComplexArray:
        # block-diagonal in the electron: e=0 -> b0, e=1 -> b1 on the pair
        out = np.zeros_like(rho)
        for e in (0, 1):
            for e2 in (0, 1):
                ue = self.g.b0 if e == 0 else self.g.b1
                ue2 = self.g.b0 if e2 == 0 else self.g.b1
                ax = pair  # within the sub-array (A, B, C, A', B', C') after fixing e, e'
                sub = rho[e, :, :, :, e2]
                s = np.moveaxis(sub, (ax, ax + 3), (0, 1))
                s = np.tensordot(ue, s, axes=(1, 0))
                s = np.tensordot(s, ue2.conj().T, axes=(1, 0))
                s = np.moveaxis(s, (0, s.ndim - 1), (ax, ax + 3))
                out[e, :, :, :, e2] = s
        return out

    def _readout(self, rho: ComplexArray) -> ComplexArray:
        if self.chan is None:
            return rho
        for pair in range(3):
            ax = 1 + pair
            r = np.moveaxis(rho, (ax, ax + 4), (0, 1))
            r = np.tensordot(self.chan, r, axes=([2, 3], [0, 1]))
            rho = np.moveaxis(r, (0, 1), (ax, ax + 4))
        return rho

    def stabiliser(self, rho: ComplexArray, pairs: tuple[int, int]
                   ) -> tuple[ComplexArray, ComplexArray]:
        """Returns the (unnormalised) post-measurement states for outcomes 0 and 1, the
        electron reset to 0 in both, after the readout block."""
        h = np.asarray(np.array([[1, 1], [1, -1]]) / math.sqrt(2), dtype=np.complex128)
        for p in pairs:
            rho = self._apply_pair(rho, self.g.pre, p)
        rho = self._apply_e(rho, h)
        for p in pairs:
            rho = self._controlled(rho, p)
        ph = np.asarray(np.diag([1.0, np.exp(1j * self.beta)]), dtype=np.complex128)
        rho = self._apply_e(rho, ph)
        rho = self._apply_e(rho, h)
        outs = []
        for m in (0, 1):
            r = np.zeros_like(rho)
            r[0, :, :, :, 0] = rho[m, :, :, :, m]  # project and reset the electron to 0
            outs.append(self._readout(r))
        return outs[0], outs[1]


def logical_states(alpha: float) -> dict[str, ComplexArray]:
    """Code states of the phase-flip code in each pair's X_L(alpha) eigenbasis."""
    plus = np.zeros(4, dtype=complex)
    minus = np.zeros(4, dtype=complex)
    plus[1], plus[2] = 1 / math.sqrt(2), np.exp(1j * alpha) / math.sqrt(2)
    minus[1], minus[2] = 1 / math.sqrt(2), -np.exp(1j * alpha) / math.sqrt(2)
    zero_l = np.einsum("a,b,c->abc", plus, plus, plus).reshape(-1)
    one_l = np.einsum("a,b,c->abc", minus, minus, minus).reshape(-1)
    return {"0": zero_l, "1": one_l, "+": (zero_l + one_l) / math.sqrt(2),
            "+i": (zero_l + 1j * one_l) / math.sqrt(2)}


def one_round(gate: PairGate, chan: ComplexArray | None) -> dict[str, Any]:
    reg = Register(gate, chan)
    states = logical_states(gate.alpha)
    reg.calibrate(states["0"])
    zl = np.diag([1, 1, -1, -1]).astype(complex)  # Z on member a: Z_L on the code space
    out: dict[str, Any] = {}
    fid = {}
    leak = {}
    for name, psi in states.items():
        rho = np.zeros((2, 4, 4, 4, 2, 4, 4, 4), dtype=complex)
        rho[0, :, :, :, 0] = np.outer(psi, psi.conj()).reshape(4, 4, 4, 4, 4, 4)
        r0, r1 = reg.stabiliser(rho, (0, 1))
        branches = []
        for s1, r in ((0, r0), (1, r1)):
            q0, q1 = reg.stabiliser(r, (1, 2))
            branches += [(s1, 0, q0), (s1, 1, q1)]
        final = np.zeros((64, 64), dtype=complex)
        for s1, s2, r in branches:
            corr = {(0, 0): None, (1, 0): 0, (1, 1): 1, (0, 1): 2}[(s1, s2)]
            if corr is not None:
                r = reg._apply_pair(r, zl, corr)
            final += r[0, :, :, :, 0].reshape(64, 64)
        fid[name] = float(np.real(psi.conj() @ final @ psi))
        cs = np.zeros(64)
        for a in CODE:
            for b in CODE:
                for c in CODE:
                    cs[a * 16 + b * 4 + c] = 1.0
        leak[name] = 1.0 - float(np.real(np.sum(np.diag(final) * cs)))
    # Pauli error rates of the logical channel (flips of |0>,|1> = X-type; of |+> = Z-type)
    p_flip = 1 - 0.5 * (fid["0"] + fid["1"])
    p_phase = 1 - fid["+"]
    out.update({"fidelity": fid, "code_space_leakage": leak,
                "memory_basis_error": p_flip,
                "arbitrary_state_error": 1 - (fid["0"] + fid["1"] + fid["+"] + fid["+i"]) / 4,
                "phase_type_error": p_phase, "alpha": gate.alpha,
                "round_gate_time_s": 4 * gate.duration_s})
    return out
