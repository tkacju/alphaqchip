"""Coupled electron-nuclear memory: Lindblad dynamics of a nuclear-spin memory next to a relaxing
electron spin (Phase II no-go audit, item 1).

**Question.** Is "nuclear T2 <= electron T1" a theorem? It was used in PR #13 as a hard rule.
Here it is derived, or not, from an explicit model instead of being imposed.

**System.** Electron spin S (1/2, 1 or 3/2) coupled to one nuclear spin I (1/2 or 1):

    H = D'(S_z^2 - S(S+1)/3) + gamma_e B S_z + A_par S_z I_z + A_perp (S_x I_x + S_y I_y)
        - gamma_n B I_z + P (I_z^2 - I(I+1)/3)

All terms are in Hz times 2 pi. A_perp is kept exactly in the laboratory frame; under an
electron drive the model goes to the electron rotating frame, where A_perp is dropped (RWA
valid for gamma_e B >> A).

**Electron relaxation**, as Lindblad jumps:
- Delta m = +-1: L = sqrt(g1) S+-.
- Delta m = +-2: L = sqrt(g2) S+-^2 (S >= 1).
- Equal up and down rates (the high-temperature limit).
- Optional electron pure dephasing (S_z) and nuclear pure dephasing (I_z).

**Storage protocols**, each with the nuclear qubit in two chosen m_I levels:
1. **Passive:** the electron in a fixed eigenstate m_s.
2. **Nuclear echo:** an ideal nuclear pi pulse at t/2 refocuses static shifts.
3. **Heralded:** the electron is checked at the end; a jump becomes a detected erasure, and the
   conditional fidelity and the herald probability are reported.
4. **Driven (motional narrowing by coherent driving):** a continuous resonant electron drive
   Omega, with the electron spin-locked along the drive. The hyperfine field the nucleus sees
   is then averaged.

**Metric.** The coherence magnitude C(t) = 2 |rho_n[a, b]| of the stored nuclear qubit. A
deterministic phase (for example the averaged hyperfine shift under fast electron dynamics) is
assumed calibrated out, so C is the best fidelity achievable, F = (1 + C) / 2. The memory time
is the 1/e time of C.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

ComplexArray = npt.NDArray[np.complex128]
TWO_PI = 2 * math.pi


def spin_ops(j: float) -> tuple[ComplexArray, ComplexArray, ComplexArray]:
    """J_z, J_+, J_- in the basis m = j, j - 1, ..., -j."""
    m = np.arange(j, -j - 1, -1)
    d = len(m)
    jz = np.diag(m).astype(complex)
    jp = np.zeros((d, d), dtype=complex)
    for k in range(1, d):
        jp[k - 1, k] = math.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    return jz, jp, jp.conj().T


@dataclass(frozen=True)
class ENSystem:
    s: float
    i: float
    d_hz: float  # axial ZFS along the field (D'), 0 for S = 1/2
    a_par_hz: float
    a_perp_hz: float
    gamma_n_hz_t: float  # signed nuclear gyromagnetic ratio
    b0_t: float
    gamma_e_hz_t: float = 28.025e9
    quad_hz: float = 0.0

    @property
    def dims(self) -> tuple[int, int]:
        return round(2 * self.s + 1), round(2 * self.i + 1)


def kron_c(a: npt.NDArray[Any], b: npt.NDArray[Any]) -> ComplexArray:
    """Kronecker product as a complex128 array."""
    return np.asarray(np.kron(a, b), dtype=np.complex128)


def operators(sy: ENSystem) -> dict[str, ComplexArray]:
    de, dn = sy.dims
    sz, sp, sm = spin_ops(sy.s)
    iz, ip, im = spin_ops(sy.i)
    ie, inn = np.eye(de), np.eye(dn)
    k = kron_c
    return {"Sz": k(sz, inn), "Sp": k(sp, inn), "Sm": k(sm, inn),
            "Sx": k((sp + sm) / 2, inn), "Sy": k((sp - sm) / 2j, inn),
            "Iz": k(ie, iz), "Ip": k(ie, ip), "Im": k(ie, im),
            "Ix": k(ie, (ip + im) / 2), "Iy": k(ie, (ip - im) / 2j),
            "sz": sz, "sp": sp, "sm": sm, "iz": iz}


def hamiltonian_lab(sy: ENSystem) -> ComplexArray:
    o = operators(sy)
    s, i = sy.s, sy.i
    de, dn = sy.dims
    eye = np.eye(de * dn)
    h = (sy.d_hz * (o["Sz"] @ o["Sz"] - s * (s + 1) / 3 * eye)
         + sy.gamma_e_hz_t * sy.b0_t * o["Sz"]
         + sy.a_par_hz * o["Sz"] @ o["Iz"]
         + sy.a_perp_hz * (o["Sx"] @ o["Ix"] + o["Sy"] @ o["Iy"])
         - sy.gamma_n_hz_t * sy.b0_t * o["Iz"])
    if sy.quad_hz and i >= 1:
        h = h + sy.quad_hz * (o["Iz"] @ o["Iz"] - i * (i + 1) / 3 * eye)
    return TWO_PI * h


def hamiltonian_rot(sy: ENSystem, omega_hz: float, detuning_hz: float = 0.0) -> ComplexArray:
    """Electron rotating frame (secular hyperfine), drive Omega S_x on the m_s = +1/2 <-> -1/2
    (or 0 <-> -1) transition frequency plus ``detuning_hz``."""
    o = operators(sy)
    s, i = sy.s, sy.i
    de, dn = sy.dims
    eye = np.eye(de * dn)
    h = (sy.d_hz * (o["Sz"] @ o["Sz"] - s * (s + 1) / 3 * eye)
         + detuning_hz * o["Sz"]
         + sy.a_par_hz * o["Sz"] @ o["Iz"]
         - sy.gamma_n_hz_t * sy.b0_t * o["Iz"]
         + omega_hz * o["Sx"])
    if sy.quad_hz and i >= 1:
        h = h + sy.quad_hz * (o["Iz"] @ o["Iz"] - i * (i + 1) / 3 * eye)
    return TWO_PI * h


def jump_operators(sy: ENSystem, g1: float, g2: float = 0.0, gphi_e: float = 0.0,
                   gphi_n: float = 0.0) -> list[ComplexArray]:
    """Lindblad operators (rates in 1/s)."""
    o = operators(sy)
    out = []
    if g1 > 0:
        out += [math.sqrt(g1) * o["Sp"], math.sqrt(g1) * o["Sm"]]
    if g2 > 0 and sy.s >= 1:
        out += [math.sqrt(g2) * o["Sp"] @ o["Sp"], math.sqrt(g2) * o["Sm"] @ o["Sm"]]
    if gphi_e > 0:
        out.append(math.sqrt(gphi_e) * o["Sz"])
    if gphi_n > 0:
        out.append(math.sqrt(gphi_n) * o["Iz"])
    return out


def liouvillian(h: ComplexArray, ls: list[ComplexArray]) -> ComplexArray:
    """Column-stacking superoperator: vec(d rho / dt) = L vec(rho)."""
    d = h.shape[0]
    eye = np.eye(d)
    lv = -1j * (np.kron(eye, h) - np.kron(h.T, eye))
    for c in ls:
        cdc = c.conj().T @ c
        lv += (np.kron(c.conj(), c) - 0.5 * np.kron(eye, cdc) - 0.5 * np.kron(cdc.T, eye))
    return lv


def vec(rho: ComplexArray) -> ComplexArray:
    return rho.reshape(-1, order="F")


def unvec(v: ComplexArray, d: int) -> ComplexArray:
    return v.reshape(d, d, order="F")


# ------------------------------------------------------------------------------ relaxation
def population_rates(s: float, g1: float, g2: float) -> npt.NDArray[np.float64]:
    """Classical rate matrix W (dp/dt = W p) of the electron levels for the jump model."""
    _, sp, sm = spin_ops(s)
    d = sp.shape[0]
    w = np.zeros((d, d))
    for op, g in ((sp, g1), (sm, g1), (sp @ sp, g2), (sm @ sm, g2)):
        if g <= 0:
            continue
        r = g * np.abs(op) ** 2  # r[f, i]: rate i -> f
        w += r
    np.fill_diagonal(w, 0.0)
    w -= np.diag(w.sum(axis=0))
    return w


def exit_rate(s: float, m_s: float, g1: float, g2: float = 0.0) -> float:
    """Total jump rate out of the electron level m_s."""
    w = population_rates(s, g1, g2)
    idx = round(s - m_s)
    return float(-w[idx, idx])


def central_t1(s: float, g1: float, g2: float = 0.0) -> float:
    """T1 as an inversion-recovery experiment would report it. For S = 3/2 it is the slow
    component of the central-transition (+1/2 <-> -1/2) recovery; for S = 1/2 it is
    1 / (2 g1). For S = 1 it is the NV convention, T1 = 1 / (3 Omega), with
    Omega = 2 g1 (the 0 -> +-1 rate)."""
    if s == 0.5:
        return 1.0 / (2.0 * g1)
    if s == 1.0:
        return 1.0 / (3.0 * 2.0 * g1)
    w = population_rates(s, g1, g2)
    d = w.shape[0]
    # signal of the central inversion: deviation +1 on m=+1/2, -1 on m=-1/2 (linear response)
    dev = np.zeros(d)
    i_up, i_dn = round(s - 0.5), round(s + 0.5)
    dev[i_up], dev[i_dn] = 1.0, -1.0
    ev, vecs = np.linalg.eig(w)
    coeff = np.linalg.solve(vecs, dev)
    amps = (vecs[i_up] - vecs[i_dn]) * coeff
    rates = -ev.real
    keep = [(abs(a), r) for a, r in zip(amps, rates, strict=True) if r > 1e-12 and abs(a) > 1e-6]
    return 1.0 / min(r for _, r in keep)


def g1_for_t1(s: float, t1: float, g2_ratio: float = 0.0) -> float:
    """g1 such that central_t1(s, g1, g2_ratio g1) = t1."""
    ref = central_t1(s, 1.0, g2_ratio)
    return ref / t1


# ------------------------------------------------------------------------------ storage
@dataclass(frozen=True)
class Storage:
    m_s: float  # electron level during storage (passive) or the locked dressed state (driven)
    pair: tuple[float, float]  # nuclear m_I levels holding the qubit
    protocol: str = "passive"  # passive | echo | driven
    omega_hz: float = 0.0  # drive (driven protocol)


def _basis_index(sy: ENSystem, m_s: float, m_i: float) -> int:
    _de, dn = sy.dims
    return round(sy.s - m_s) * dn + round(sy.i - m_i)


def _initial_state(sy: ENSystem, st: Storage) -> ComplexArray:
    de, dn = sy.dims
    psi_n = np.zeros(dn, dtype=complex)
    for m in st.pair:
        psi_n[round(sy.i - m)] = 1 / math.sqrt(2)
    if st.protocol == "driven":
        # electron locked along the drive axis: highest-weight eigenstate of S_x
        _, sp, sm = spin_ops(sy.s)
        _w, v = np.linalg.eigh(((sp + sm) / 2).real)
        psi_e = v[:, -1].astype(complex)
    else:
        psi_e = np.zeros(de, dtype=complex)
        psi_e[round(sy.s - st.m_s)] = 1.0
    psi = np.kron(psi_e, psi_n)
    return np.outer(psi, psi.conj())


def _nuclear_reduced(rho: ComplexArray, sy: ENSystem) -> ComplexArray:
    """Partial trace over the electron."""
    de, dn = sy.dims
    return rho.reshape(de, dn, de, dn).trace(axis1=0, axis2=2)


def storage_curve(sy: ENSystem, st: Storage, t1: float, times: npt.NDArray[np.float64],
                  g2_ratio: float = 0.0, gphi_e: float = 0.0, gphi_n: float = 0.0
                  ) -> dict[str, Any]:
    """Coherence 2F - 1 of the stored nuclear qubit vs time, the herald probability (electron
    still in the storage level) and the conditional coherence."""
    g1 = g1_for_t1(sy.s, t1, g2_ratio)
    ls = jump_operators(sy, g1, g2_ratio * g1, gphi_e, gphi_n)
    h = hamiltonian_rot(sy, st.omega_hz) if st.protocol == "driven" else hamiltonian_lab(sy)
    lv = liouvillian(h, ls)
    lv0 = liouvillian(h, [])
    d = h.shape[0]
    rho0 = _initial_state(sy, st)
    de, dn = sy.dims
    xn = np.zeros((dn, dn), dtype=complex)
    ia, ib = (round(sy.i - m) for m in st.pair)
    xn[ia, ib] = xn[ib, ia] = 1.0
    x_full = np.kron(np.eye(de), xn)
    proj_e = np.zeros((de, de))
    proj_e[round(sy.s - st.m_s), round(sy.s - st.m_s)] = 1.0
    p_full = np.kron(proj_e, np.eye(dn))
    coh, herald, cond = [], [], []
    for t in times:
        if st.protocol == "echo":
            half = expm(lv * t / 2)
            half0 = expm(lv0 * t / 2)
            r = unvec(half @ vec(rho0), d)
            r0 = unvec(half0 @ vec(rho0), d)
            r = x_full @ r @ x_full
            r0 = x_full @ r0 @ x_full
            r = unvec(half @ vec(r), d)
            r0 = unvec(half0 @ vec(r0), d)
        else:
            r = unvec(expm(lv * t) @ vec(rho0), d)
            r0 = unvec(expm(lv0 * t) @ vec(rho0), d)
        del r0  # the ideal phase is calibrated out: the metric is the coherence magnitude
        rn = _nuclear_reduced(r, sy)
        coh.append(float(2 * abs(rn[ia, ib])))
        if st.protocol != "driven":
            pr = float(np.real(np.trace(p_full @ r)))
            herald.append(pr)
            rcn = _nuclear_reduced(p_full @ r @ p_full, sy) / max(pr, 1e-300)
            cond.append(float(2 * abs(rcn[ia, ib])))
    out: dict[str, Any] = {"times_s": times.tolist(), "coherence": coh,
                           "g1": g1, "exit_rate": exit_rate(sy.s, st.m_s, g1, g2_ratio * g1)}
    if herald:
        out["herald_probability"] = herald
        out["conditional_coherence"] = cond
    return out


def one_over_e(times: npt.NDArray[np.float64], y: list[float]) -> float:
    """First time the curve falls below 1/e (log-linear interpolation); inf if never."""
    target = math.exp(-1)
    for k in range(1, len(times)):
        if y[k] < target <= y[k - 1]:
            y0, y1 = max(y[k - 1], 1e-12), max(y[k], 1e-12)
            f = (math.log(y0) - math.log(target)) / (math.log(y0) - math.log(y1))
            return float(times[k - 1] + f * (times[k] - times[k - 1]))
    return math.inf


def with_field(sy: ENSystem, b0_t: float) -> ENSystem:
    return replace(sy, b0_t=b0_t)
