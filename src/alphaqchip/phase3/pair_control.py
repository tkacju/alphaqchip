"""Exact electron-nuclear gates for protected 13C pairs in an NV register (Phase III, A1/A2).

**System.** The NV electron levels mS = 0, -1, +1 (ground state, secular: D +- gamma_e B >> the
hyperfine) tensor any set of I = 1/2 nuclei with full hyperfine rows, a tilted field and
nucleus-nucleus dipolar coupling. Nuclear Hamiltonians per level come from
``alphaqchip.phase3.nv_optics.level_hamiltonians`` (the same physics as the readout model).
The MW drive is in its rotating frame, resonant with 0 <-> -1:

    H = sum_m |m><m| (x) H_n(m) + delta |-1><-1| + (Omega (1 + eps) / 2) (e^{-i phi} |0><-1| + h.c.)

during pulses (finite duration 1 / (2 Omega)). mS = +1 is not driven.

**Gates** (all on the electron qubit {0, -1}):
- **CROT** (Taminiau 2012): a CPMG / XY sequence (tau - pi - 2 tau - pi - tau)^N at a nuclear DD
  resonance. It gives conditional rotations R(+-pi/2) about axes in the nuclear transverse
  plane. Members of one C3v orbit (class S) share the resonance, so one sequence acts on both.
- **Unconditional rotation (UROT)** of a pair: an RF pulse at the pair's mS = -1 frequency with
  the electron parked in -1. It is frequency selective because the A_zz differ between pairs.
- **CNOT_e->pair = CROT + UROT**: the DFS-preserving controlled-X_L = CX_a CX_b. (A CROT alone
  maps the protected state out of {|01>, |10>}; see the module tests.)
- **Pair parity check** Z_a Z_b: Ramsey-type mapping of the summed coupling (A_a + A_b), echoed
  against quasi-static electron detuning by a pi pulse on the nuclei (UROT pi) at mid-sequence.
  This is the leakage (erasure) flag.

**Errors kept separate:**
1. design: angles of the ideal-pulse sequence vs the target;
2. control: finite pulses, amplitude error, detuning, timing grid (unitary comparison to the
   ideal-pulse design);
3. T1 events during the gate (rates x duration, the validated PR #12 event model);
4. spectator crosstalk on other nuclei.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

from alphaqchip.phase3 import nv_optics as o

ComplexArray = npt.NDArray[np.complex128]
TWO_PI = 2.0 * math.pi


@dataclass(frozen=True)
class Pulses:
    rabi_hz: float = 20e6  # MW Rabi frequency on 0 <-> -1
    amp_error: float = 0.0  # relative amplitude error (calibration drift)
    detuning_hz: float = 0.0  # quasi-static electron detuning
    finite: bool = True
    timing_resolution: float = 1e-9
    sequence: str = "XY8"  # "CPMG" or "XY8" phase cycling


def _blocks(nuclei: Sequence[o.Nucleus], fld: o.Field) -> list[ComplexArray]:
    cyc = o.ChargeCycle()
    hs = o.level_hamiltonians(nuclei, fld, cyc)
    return [hs[o.G0], hs[o.GM], hs[o.GP]]  # mS = 0, -1, +1


def _h_free(blocks: Sequence[ComplexArray], detuning: float) -> ComplexArray:
    d = blocks[0].shape[0]
    h = np.zeros((3 * d, 3 * d), dtype=complex)
    for k in range(3):
        h[k * d:(k + 1) * d, k * d:(k + 1) * d] = blocks[k]
    h[d:2 * d, d:2 * d] += detuning * np.eye(d)
    return h


def _h_mw(d: int, rabi: float, phase: float) -> ComplexArray:
    h = np.zeros((3 * d, 3 * d), dtype=complex)
    c = 0.5 * rabi * np.exp(-1j * phase)
    h[0:d, d:2 * d] = c * np.eye(d)
    h[d:2 * d, 0:d] = np.conj(c) * np.eye(d)
    return h


def _snap(t: float, res: float) -> float:
    return t if res <= 0 else round(t / res) * res


def dd_unitary(nuclei: Sequence[o.Nucleus], fld: o.Field, tau: float, units: int,
               pulses: Pulses | None = None) -> ComplexArray:
    """Full unitary (3 d x 3 d, d = 2^n) of ``units`` DD units (tau - pi - 2 tau - pi - tau),
    with finite or instantaneous pi pulses, phase cycling, amplitude error and detuning."""
    pulses = pulses if pulses is not None else Pulses()
    blocks = _blocks(nuclei, fld)
    d = blocks[0].shape[0]
    hf = _h_free(blocks, pulses.detuning_hz)
    rabi = pulses.rabi_hz * (1.0 + pulses.amp_error)
    tp = 1.0 / (2.0 * pulses.rabi_hz) if pulses.finite else 0.0  # nominal (calibrated) length
    tau = _snap(tau, pulses.timing_resolution)

    def free(t: float) -> ComplexArray:
        return np.asarray(expm(-1j * TWO_PI * hf * max(t, 0.0)))

    def pi(phase: float) -> ComplexArray:
        if not pulses.finite:
            # ideal instantaneous pi about the phase axis on 0 <-> -1
            u = np.eye(3 * d, dtype=complex)
            c = -1j * np.exp(-1j * phase)
            u[0:d, 0:d] = 0
            u[d:2 * d, d:2 * d] = 0
            u[0:d, d:2 * d] = c * np.eye(d)
            u[d:2 * d, 0:d] = -1j * np.exp(1j * phase) * np.eye(d)
            if pulses.amp_error != 0.0:
                th = math.pi * (1.0 + pulses.amp_error)
                u = np.eye(3 * d, dtype=complex)
                u[0:d, 0:d] = math.cos(th / 2) * np.eye(d)
                u[d:2 * d, d:2 * d] = math.cos(th / 2) * np.eye(d)
                u[0:d, d:2 * d] = -1j * math.sin(th / 2) * np.exp(-1j * phase) * np.eye(d)
                u[d:2 * d, 0:d] = -1j * math.sin(th / 2) * np.exp(1j * phase) * np.eye(d)
            return u
        return np.asarray(expm(-1j * TWO_PI * (hf + _h_mw(d, rabi, phase)) * tp))

    phases = ((0.0, math.pi / 2, 0.0, math.pi / 2, math.pi / 2, 0.0, math.pi / 2, 0.0)
              if pulses.sequence == "XY8" else (math.pi / 2,) * 8)
    f_edge, f_mid = free(tau - tp / 2), free(2 * tau - tp)
    pis = {ph: pi(ph) for ph in set(phases)}
    u = np.eye(3 * d, dtype=complex)
    k = 0
    for _ in range(units):
        p1, p2 = phases[k % 8], phases[(k + 1) % 8]
        k += 2
        u = f_edge @ pis[p2] @ f_mid @ pis[p1] @ f_edge @ u
    return u


def branch_blocks(u: ComplexArray, d: int) -> dict[str, ComplexArray]:
    """Nuclear blocks of a DD unitary: 00 (stay in 0), 11 (stay in -1), and the electron
    leakage blocks (0 -> -1, -1 -> 0, into +1)."""
    return {"00": u[0:d, 0:d], "11": u[d:2 * d, d:2 * d], "01": u[0:d, d:2 * d],
            "10": u[d:2 * d, 0:d], "pp": u[2 * d:, 2 * d:]}


def entanglement_fidelity(u: ComplexArray, v: ComplexArray, sub: Sequence[int] | None = None
                          ) -> float:
    """|Tr(V^dagger U)|^2 / D^2 on the subspace ``sub`` (indices), the process fidelity of U
    to the target V restricted there (leakage out of the subspace counts as error)."""
    if sub is None:
        sub = list(range(u.shape[0]))
    idx = np.asarray(sub)
    us = u[np.ix_(idx, idx)]
    vs = v[np.ix_(idx, idx)]
    dim = len(idx)
    return float(abs(np.trace(vs.conj().T @ us)) ** 2 / dim**2)


def average_fidelity(fe: float, dim: int) -> float:
    return (dim * fe + 1) / (dim + 1)


# ------------------------------------------------------------------- gate design (CROT)
@dataclass
class PairGate:
    kind: str
    tau: float
    units: int
    duration: float
    pulses_count: int
    design: dict[str, Any] = field(default_factory=dict)


def _single_branch_rotation(nuc: o.Nucleus, fld: o.Field, tau: float, units: int
                            ) -> tuple[float, float]:
    """(conditional angle Theta, angle between the branch axes) for one nucleus, ideal pulses."""
    u = dd_unitary([nuc], fld, tau, units, Pulses(finite=False, timing_resolution=0.0,
                                                  sequence="CPMG"))
    b = branch_blocks(u, 2)
    w = b["00"].conj().T @ b["11"]
    w = w / np.sqrt(np.linalg.det(w))
    theta = 2 * math.acos(min(1.0, abs(float(np.real(np.trace(w)))) / 2))
    return theta, 0.0


def design_pair_crot(members: Sequence[o.Nucleus], fld: o.Field, spectators: Sequence[o.Nucleus]
                     = (), order: int = 1, resolution: float = 1e-9, window: float = 0.02,
                     scan: int = 401) -> PairGate:
    """Joint CROT on all ``members`` (the target: conditional angle pi for each) with
    ``spectators`` idle (angle 0). Scans tau around the k-th resonance of the first member and N
    near pi / Theta_1. Returns the best design and its per-nucleus conditional angles."""
    from alphaqchip.spin.nv_dd_gates import dd_unit, resonance_tau

    lar = abs(o.GAMMA_N["13C"]) * fld.tesla
    # nv_dd_gates uses H = larmor I_z + m A I (B along -z physically): pass -A_zz
    m0 = members[0]
    t0 = resonance_tau(-m0.a_par, m0.a_perp, lar, order)
    best: tuple[float, float, int, list[float]] | None = None
    everyone = list(members) + list(spectators)
    apar = np.array([-n.a_par for n in everyone])
    aperp = np.array([n.a_perp for n in everyone])
    taus = t0 * (1 + np.linspace(-window, window, scan))
    taus = np.unique(np.round(taus / resolution) * resolution) if resolution > 0 else taus
    from alphaqchip.spin.nv_dd_gates import _power, _qmul, su2_params

    for tau in taus:
        p0, p = su2_params(dd_unit(apar, aperp, lar, float(tau), 0))
        r0, r = su2_params(dd_unit(apar, aperp, lar, float(tau), -1))
        a, b_ = su2_params(dd_unit(apar[:1], aperp[:1], lar, float(tau), 0)), None
        del a, b_
        # angle per unit for member 0 to choose N
        c0, _ = _qmul(p0[0], -p[0], r0[0], r[0])
        th1 = 2 * math.acos(min(1.0, abs(float(c0))))
        if th1 < 1e-6:
            continue
        n_est = math.pi / th1
        ns = np.arange(max(1, int(0.5 * n_est)), int(2 * n_est) + 2)
        a0, aa = _power(p0[:, None], p[:, None, :], ns[None, :])
        b0, bb = _power(r0[:, None], r[:, None, :], ns[None, :])
        cc, _ = _qmul(a0, -aa, b0, bb)
        theta = 2.0 * np.arccos(np.clip(np.abs(cc), 0.0, 1.0))
        cost = np.zeros(len(ns))
        for k in range(len(members)):
            cost += np.sin((theta[k] - math.pi) / 4) ** 2
        for k in range(len(members), len(everyone)):
            cost += np.sin(theta[k] / 4) ** 2
        j = int(np.argmin(cost))
        if best is None or cost[j] < best[0]:
            best = (float(cost[j]), float(tau), int(ns[j]), [float(x) for x in theta[:, j]])
    assert best is not None
    b_cost, b_tau, b_units, b_theta = best
    nm = len(members)
    design: dict[str, Any] = {
        "cost": b_cost, "member_theta": b_theta[:nm], "spectator_theta": b_theta[nm:],
        "member_error": [math.sin((t - math.pi) / 4) ** 2 for t in b_theta[:nm]],
        "spectator_error": [math.sin(t / 4) ** 2 for t in b_theta[nm:]]}
    return PairGate("CROT", b_tau, b_units, 4 * b_tau * b_units, 2 * b_units, design)


def control_error(nuclei: Sequence[o.Nucleus], fld: o.Field, gate: PairGate, pulses: Pulses
                  ) -> dict[str, float]:
    """Process infidelity of the realistic-pulse gate against the ideal-pulse design (same tau,
    N), on the electron {0, -1} x nuclear space, plus the population left outside {0, -1}."""
    ideal = dd_unitary(nuclei, fld, gate.tau, gate.units,
                       Pulses(finite=False, timing_resolution=0.0, sequence=pulses.sequence))
    real = dd_unitary(nuclei, fld, gate.tau, gate.units, pulses)
    d = 2 ** len(nuclei)
    sub = list(range(2 * d))
    fe = entanglement_fidelity(real, ideal, sub)
    return {"process_infidelity": 1 - fe, "average_infidelity": 1 - average_fidelity(fe, 2 * d)}


# --------------------------------------------------------------- RF unconditional rotation
def nuclear_frequency(nuc: o.Nucleus, fld: o.Field, m: int) -> float:
    """Exact precession frequency (Hz) of one nucleus with the electron in mS = m:
    |-gamma B b + m A_row| (secular electron, NV- ground state)."""
    a = nuc.a()[2, :]
    vec = -o.GAMMA_N[nuc.isotope] * fld.tesla * fld.unit() + m * a
    return float(np.linalg.norm(vec))


def rf_rotation(targets: Sequence[o.Nucleus], others: Sequence[o.Nucleus], fld: o.Field,
                angle: float, rf_rabi_hz: float, m: int = -1, shape: str = "gauss",
                steps: int = 200) -> dict[str, Any]:
    """RF pulse at the targets' mS = m frequency with the electron parked in m. In the RF
    rotating frame (RWA in the RF), nucleus k has H_k = (f_k - f_rf) I_z + w(t) I_x, with
    w(t) the envelope (peak ``rf_rabi_hz`` x shape) scaled to give ``angle`` on resonance.
    Nuclei are treated independently (J_nn ~ Hz << RF Rabi). Returns the target rotation
    errors, the others' disturbance (population transfer, the idle phase removed) and the
    duration."""
    f_rf = float(np.mean([nuclear_frequency(t, fld, m) for t in targets]))
    if shape == "gauss":
        x = np.linspace(-2.5, 2.5, steps)
        env = np.exp(-x * x / 2.0)
    else:
        env = np.ones(steps)
    # scale: total area of w(t) = angle / (2 pi): duration with peak rf_rabi_hz
    dur = angle / (TWO_PI * rf_rabi_hz * float(np.mean(env)))
    dt = dur / steps
    sx = np.array([[0, 0.5], [0.5, 0]], dtype=complex)
    sz = np.array([[0.5, 0], [0, -0.5]], dtype=complex)

    def evolve(nuc: o.Nucleus) -> ComplexArray:
        det = nuclear_frequency(nuc, fld, m) - f_rf
        u = np.eye(2, dtype=complex)
        for a in env:
            u = np.asarray(expm(-1j * TWO_PI * (det * sz + rf_rabi_hz * a * sx) * dt)) @ u
        return u

    ideal = np.asarray(expm(-1j * angle * sx))
    t_err = []
    for t in targets:
        u = evolve(t)
        t_err.append(1 - abs(np.trace(ideal.conj().T @ u) / 2) ** 2)
    o_err = []
    for n in others:
        u = evolve(n)
        o_err.append(float(abs(u[0, 1]) ** 2))  # population transfer (the phase is a frame)
    return {"duration_s": dur, "f_rf_hz": f_rf, "target_error": t_err, "other_flip": o_err,
            "detunings_hz": [nuclear_frequency(n, fld, m) - f_rf for n in others]}


# ------------------------------------------------------------------------- T1 events
def t1_event_error(duration: float, t1: float = 5.36e-3, gamma_over_omega: float = 2.0,
                   electron_in_superposition: bool = True) -> dict[str, float]:
    """Probabilities of electron relaxation events during a gate of ``duration`` (the
    validated event model): a 0 <-> -1 jump randomises the electron (syndrome) and, for
    unprotected nuclei, their phase; an excursion to +1 dephases all nuclei by (A x dwell)."""
    om = 1.0 / (3.0 * t1)
    ga = gamma_over_omega * om
    rate_any = (om + 0.5 * (om + ga)) if electron_in_superposition else (om + ga)
    p_any = 1.0 - math.exp(-rate_any * duration)
    p_plus = 1.0 - math.exp(-0.5 * (om + ga) * duration)
    return {"p_jump": p_any, "p_into_plus1": p_plus}
