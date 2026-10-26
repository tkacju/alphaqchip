"""Two N@C60-C9H8O ququarts coupled by the full magnetic dipolar interaction (room-temperature
study, 2026-10-20).

**Model.**
- Each molecule is the four-level electron spin in a fixed 14N manifold m_I:
  H_k = nu_e S_z + S.D_lab(theta_k).S + A m_I,k S_z (secular hyperfine).
- The coupling is H_dd = J [S1.S2 - 3 (S1.n)(S2.n)] with every term of the dipolar alphabet.
  The Ising (S1z S2z) form is only a reference.

**Gate.** The ququart controlled-phase CZ_4 = sum_kl omega^(kl) |kl><kl| (omega = i) is free
evolution under the secular coupling for t = 1 / (4 |J_zz|), up to local phases, where J_zz is
the coefficient of m1 m2. Phases local to one ququart are free frame updates. The exact
propagator in the interaction frame of the local Hamiltonians is compared with CZ_4 after the
best local-phase correction. Flip-flop and pseudo-secular terms appear as errors.

**State.** |Phi4> = (I x F^dag) CZ_4 (F x F) |00>, with F the four-level quantum Fourier
transform; levels k = 0..3 are m_S = -3/2..+3/2.

**Witness.** F = <Phi4|rho|Phi4> with the physical density matrix:
- F > 1/4 certifies entanglement;
- F > k/4 certifies Schmidt number > k;
- F > 3/4 certifies genuinely four-dimensional entanglement.

Estimating F needs only local measurements in the computational and Fourier bases
(Bavaresco et al., Nat. Phys. 14, 1032 (2018)). That presumes four-outcome readout of both
ququarts, or population reconstruction of an identically prepared ensemble.

**Separable ball.** Every two-ququart state with ||rho - I/16||_2 <= 1/sqrt(16*15) is separable
(Gurvits and Barnum, PRA 66, 062311 (2002)). Unitaries do not change this distance, so a state
inside the ball can never be entangled by any gate sequence.
"""

from __future__ import annotations

import itertools
import math
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys.island_swap import MU_B_OVER_H, spin_ops

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]
KB_OVER_H = 2.083661912e10  # Hz / K
A14 = 15.86e6


def local_h(b0_t: float, theta: float, mi: float, phi: float = 0.0,
            a_hz: float = A14) -> ComplexArray:
    sz, sx, sy = spin_ops(1.5)
    s = (sx, sy, sz)
    dl = q.zfs_lab(q.D_MEAS, q.E_MEAS, theta, phi)
    h = (q.G_MEAS * MU_B_OVER_H * b0_t + a_hz * mi) * sz
    for i, j in itertools.product(range(3), range(3)):
        h = h + dl[i, j] * (s[i] @ s[j])
    return np.asarray(h, dtype=np.complex128)


def dipolar(r_nm: float, theta_r: float, phi_r: float = 0.0) -> ComplexArray:
    from alphaqchip.realphys.ququart_nv import dipolar_j_hz, unit

    sz, sx, sy = spin_ops(1.5)
    s = (sx, sy, sz)
    n = unit(theta_r, phi_r)
    t = np.eye(3) - 3 * np.outer(n, n)
    j = dipolar_j_hz(r_nm, q.G_MEAS, q.G_MEAS)
    h = np.zeros((16, 16), dtype=np.complex128)
    for a, b in itertools.product(range(3), range(3)):
        if t[a, b]:
            h = h + j * t[a, b] * np.kron(s[a], s[b])
    return h


def qft4() -> ComplexArray:
    w = np.exp(2j * np.pi / 4)
    return np.asarray([[w ** (j * k) / 2 for k in range(4)] for j in range(4)],
                      dtype=np.complex128)


def phi4() -> ComplexArray:
    v = np.zeros(16, dtype=np.complex128)
    for k in range(4):
        v[5 * k] = 0.5
    return v


def cz4() -> ComplexArray:
    return np.diag([1j ** (k * m) for k in range(4) for m in range(4)]).astype(np.complex128)


def _best_local_phases(diag: ComplexArray, iters: int = 60) -> tuple[float, ComplexArray]:
    """Maximise |sum_kl d_kl e^{-i(a_k + b_l)}| over local phases (alternating updates).
    Returns the process fidelity |.|^2 / 256 and the correction."""
    d = diag.reshape(4, 4)
    a = np.zeros(4)
    b = np.zeros(4)
    for _ in range(iters):
        a = np.angle(np.sum(d * np.exp(-1j * b)[None, :], axis=1))
        b = np.angle(np.sum(d * np.exp(-1j * a)[:, None], axis=0))
    corr = np.exp(-1j * (a[:, None] + b[None, :])).ravel()
    f = abs(np.sum(diag * corr)) ** 2 / 256
    return float(f), corr


def ising_gate(b0_t: float, mol1: tuple[float, float], mol2: tuple[float, float],
               r_nm: float, theta_r: float, phi_r: float = 0.0) -> dict[str, Any]:
    """Free-evolution CZ_4 under the full dipolar Hamiltonian. mol = (theta_zfs, m_I).
    Returns J_zz, the gate time and the CZ_4 process infidelity after local phase correction,
    for the exact evolution and for the Ising-only reference."""
    h1 = local_h(b0_t, mol1[0], mol1[1])
    h2 = local_h(b0_t, mol2[0], mol2[1])
    e1, v1 = np.linalg.eigh(h1)
    e2, v2 = np.linalg.eigh(h2)
    # order local eigenstates by m_S expectation (k = 0..3 <-> m_S = -3/2..+3/2)
    sz = spin_ops(1.5)[0]
    o1 = np.argsort(np.real(np.diag(v1.conj().T @ sz @ v1)))
    o2 = np.argsort(np.real(np.diag(v2.conj().T @ sz @ v2)))
    v1, e1, v2, e2 = v1[:, o1], e1[o1], v2[:, o2], e2[o2]
    v = np.kron(v1, v2)
    e_loc = (e1[:, None] + e2[None, :]).ravel()
    hdd = dipolar(r_nm, theta_r, phi_r)
    hdd_loc = v.conj().T @ hdd @ v
    diag = np.real(np.diag(hdd_loc)).reshape(4, 4)
    m = np.arange(4) - 1.5
    # J_zz from the m1 m2 component of the first-order shifts (least squares)
    x = np.outer(m, m).ravel()
    basis = np.column_stack([x, np.repeat(m, 4), np.tile(m, 4), np.ones(16)])
    coef, *_ = np.linalg.lstsq(basis, diag.ravel(), rcond=None)
    j_zz = float(coef[0])
    residual = float(np.max(np.abs(diag.ravel() - basis @ coef)))
    t_gate = 1.0 / (4.0 * abs(j_zz))
    h_full = np.diag(e_loc).astype(np.complex128) + hdd_loc
    w, u = np.linalg.eigh(h_full)
    prop = (u * np.exp(-2j * np.pi * w * t_gate)) @ u.conj().T
    prop_i = np.diag(np.exp(2j * np.pi * e_loc * t_gate)) @ prop  # interaction frame
    target = cz4() if j_zz < 0 else cz4().conj()
    # the gate up to local phases: compare diag(prop_i) / target
    d = np.diag(prop_i) / np.diag(target)
    f_pro, corr = _best_local_phases(d)  # off-diagonal weight (leakage) already lowers |d|
    gate = np.diag(corr) @ prop_i  # local frame update: ~ e^{i gamma} * target
    ising = np.asarray(np.exp(-2j * np.pi * diag.ravel() * t_gate) / np.diag(target),
                       dtype=np.complex128)
    f_ising, _ = _best_local_phases(ising)
    mixing = 1 - float(np.min(np.max(np.abs(u) ** 2, axis=0)))
    detunings = []
    for k in range(3):  # resonance of flip-flop pairs |k+1, m> <-> |k, m+1>
        for m2 in range(3):
            d1 = e1[k + 1] - e1[k]
            d2 = e2[m2 + 1] - e2[m2]
            detunings.append(abs(d1 - d2))
    return {"J_zz_hz": j_zz, "nonising_diag_residual_hz": residual, "t_gate_s": t_gate,
            "infidelity_exact": 1 - f_pro, "infidelity_ising_reference": 1 - f_ising,
            "max_eigenstate_mixing": mixing, "min_flipflop_detuning_hz": min(detunings),
            "gate": gate, "target_is_cz4": bool(j_zz < 0)}


def thermal_ququart(freq_hz: float = q.X_BAND_HZ, temp_k: float = 295.0) -> FloatArray:
    """Thermal populations of m_S = -3/2..+3/2 (Zeeman only; E_m = h nu m)."""
    m = np.arange(4) - 1.5
    p = np.exp(-freq_hz * m / (KB_OVER_H * temp_k))
    return np.asarray(p / p.sum(), dtype=np.float64)


def diagonal_ququart(p0: float) -> FloatArray:
    """Pumped state: P(k=0) = p0, the rest equally."""
    return np.array([p0] + [(1 - p0) / 3] * 3)


def hs_distance_to_mixed(rho: ComplexArray) -> float:
    d = rho.shape[0]
    return float(np.linalg.norm(rho - np.eye(d) / d))


SEPARABLE_RADIUS_16 = 1 / math.sqrt(16 * 15)


def decohere(rho: ComplexArray, t: float, t2_s: float, alpha: float = 1.0) -> ComplexArray:
    """Phenomenological echo dephasing in the product basis: element (k l, k' l') decays as
    exp(-t / T2 * (|k-k'|^alpha + |m-m'|^alpha)), the measured order scaling (alpha ~ 1)."""
    k = np.repeat(np.arange(4), 4)
    m = np.tile(np.arange(4), 4)
    orders = (np.abs(k[:, None] - k[None, :]) ** alpha
              + np.abs(m[:, None] - m[None, :]) ** alpha)
    return np.asarray(rho * np.exp(-t / t2_s * orders))


def relax_t1(rho: ComplexArray, t: float, t1_s: float, model: str = "rank1") -> ComplexArray:
    """Population relaxation of both ququarts (rate model calibrated to T1); coherences are
    handled by ``decohere``. Applied to the diagonal only (adequate for t << T1)."""
    w = q.rate_matrix(model)
    w *= (1.0 / t1_s) / q.slowest_rate(w)
    gen = w.T - np.diag(w.sum(axis=1))
    ev, vec = np.linalg.eig(gen * t)
    p1 = np.real(vec @ np.diag(np.exp(ev)) @ np.linalg.inv(vec))
    pp = np.kron(p1, p1)
    out = rho.copy()
    np.fill_diagonal(out, pp @ np.real(np.diag(rho)))
    return np.asarray(out)


def prepare_phi4(rho1: FloatArray, rho2: FloatArray, gate: ComplexArray, t_gate: float,
                 t2_s: float, t1_s: float, local_error: float = 0.0,
                 alpha: float = 1.0, target_is_cz4: bool = True) -> dict[str, float]:
    """(I x F^dag) CZ_4 (F x F) on the physical product state (I x F after CZ_4^*, the gate
    obtained when J_zz > 0), with dephasing and T1 during the gate (echo-protected: global
    inversions keep m1 m2). ``local_error`` is a depolarising error per local QFT layer.
    Returns F and the witness verdicts."""
    rho = np.kron(np.diag(rho1), np.diag(rho2)).astype(np.complex128)
    f = qft4()
    u1 = np.kron(f, f)
    rho = u1 @ rho @ u1.conj().T
    rho = (1 - local_error) * rho + local_error * np.eye(16) / 16
    rho = gate @ rho @ gate.conj().T
    rho = decohere(rho, t_gate, t2_s, alpha)
    rho = relax_t1(rho, t_gate, t1_s)
    u2 = np.kron(np.eye(4), f.conj().T if target_is_cz4 else f)
    rho = u2 @ rho @ u2.conj().T
    rho = (1 - local_error) * rho + local_error * np.eye(16) / 16
    v = phi4()
    fid = float(np.real(v.conj() @ rho @ v))
    return {"F": fid, "entangled": fid > 0.25, "schmidt_gt_2": fid > 0.5,
            "certified_4d": fid > 0.75, "hs_distance": hs_distance_to_mixed(rho)}
