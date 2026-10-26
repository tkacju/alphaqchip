"""Exact few-molecule spectator and pulse-crosstalk dynamics for the N@C60 nuclear-memory island
(Phase II no-go audit item 7; candidate C's missing 2D dynamics).

**Setting.** In 2D, a molecule P that is parked (its data stored in its 15N) sits near an
active molecule A of the same spectral class. Three channels act on P's stored qubit:
1. **Pulse crosstalk.** A's selective central-transition pi pulse also drives P's central
   transition in the nuclear branch that shares A's frequency. If P's electron sits in |+1/2>,
   the pulse flips it in one branch only. That entangles electron and nucleus and destroys the
   stored qubit.
2. **Shelving resonance.** Shelving P's electron in |+3/2> takes it out of the central
   transition. But |3/2>_P |1/2>_A <-> |1/2>_P |3/2>_A is resonant for same-class molecules (the
   satellite transitions coincide), with amplitude (3/4) J. The active qubit leaks and the
   stored qubit dephases.
3. **Static shifts** from parked electrons in known eigenstates are deterministic (virtual Z),
   so they are not errors. A spectator jump makes them random (correlated Z on neighbours).

**Model.** Exact 32-dimensional dynamics: S = 3/2 (A) x S = 3/2 (P) x I = 1/2 (P's 15N, |A|
= 22.25 MHz).
- Interactions: full secular dipolar coupling J [S_z S_z - (S+S- + S-S+)/4], D' = 17.17 MHz on
  both molecules, P's hyperfine A_hf S_z I_z.
- Same class: both molecules' central lines sit at the same frequency for P's matching
  nuclear branch.
- Pulse: a Gaussian pi pulse (Rabi 1.11 MHz, the class-limited value) resonant with A's
  central line, acting on both molecules.

**Outputs:** the stored-qubit coherence of P (2 |rho_n[up, down]|) and A's leakage and gate
error, against the A-P distance.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.linalg import expm

from alphaqchip.phase2.en_memory import spin_ops

J0_HZ_NM3 = 52.04e6
D_PRIME = 17.17e6
A15 = 22.25e6
TWO_PI = 2 * math.pi


def _ops() -> dict[str, np.ndarray]:
    sz, sp, sm = spin_ops(1.5)
    iz, _ip, _im = spin_ops(0.5)
    e4, e2 = np.eye(4), np.eye(2)

    def k(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
        return np.kron(np.kron(a, b), c)

    sx = (sp + sm) / 2
    sy = (sp - sm) / 2j
    return {"Az": k(sz, e4, e2), "Ap": k(sp, e4, e2), "Am": k(sm, e4, e2),
            "Ax": k(sx, e4, e2), "Ay": k(sy, e4, e2),
            "Pz": k(e4, sz, e2), "Pp": k(e4, sp, e2), "Pm": k(e4, sm, e2),
            "Px": k(e4, sx, e2), "Py": k(e4, sy, e2), "Iz": k(e4, e4, iz),
            "Az2": k(sz @ sz, e4, e2), "Pz2": k(e4, sz @ sz, e2)}


def _index(ma: float, mp: float, mi: float) -> int:
    return round(1.5 - ma) * 8 + round(1.5 - mp) * 2 + round(0.5 - mi)


def hamiltonian(j_hz: float, class_offset_hz: float = 0.0) -> np.ndarray:
    """Rotating frame at A's central line. P has the same class frequency in its m_I = +1/2
    branch (its electron frequency shift is A_hf m_I), plus ``class_offset_hz``."""
    o = _ops()
    h = (D_PRIME * (o["Az2"] + o["Pz2"])
         + A15 * (o["Pz"] @ o["Iz"]) - A15 * 0.5 * o["Pz"]  # P's +1/2 branch on resonance
         + class_offset_hz * o["Pz"]
         + j_hz * (o["Az"] @ o["Pz"] - 0.25 * (o["Ap"] @ o["Pm"] + o["Am"] @ o["Pp"])))
    return TWO_PI * h


def gaussian_pi(h0: np.ndarray, rabi_hz: float, steps: int = 240) -> tuple[np.ndarray, float]:
    """Gaussian pi pulse on the central line (drive on both molecules: one shared field)."""
    o = _ops()
    x = np.linspace(-2.5, 2.5, steps)
    env = np.exp(-x * x / 2)
    dur = 1.0 / (2.0 * rabi_hz * float(np.mean(env)))
    dt = dur / steps
    drive = o["Ax"] + o["Px"]
    u = np.eye(32, dtype=complex)
    for a in env:
        u = expm(-1j * dt * (h0 + TWO_PI * 0.5 * rabi_hz * a * drive)) @ u
    return u, dur


def _stored_coherence(rho: np.ndarray) -> float:
    r = rho.reshape(4, 4, 2, 4, 4, 2)
    rn = np.einsum("abiabj->ij", r)
    return float(2 * abs(rn[0, 1]))


def _leak_a(rho: np.ndarray) -> float:
    pa = np.real(np.einsum("abiabi->a", rho.reshape(4, 4, 2, 4, 4, 2)))
    return float(pa[0] + pa[3])


def crosstalk(r_nm: float, p_level: float, window_s: float, pulse: bool,
              rabi_hz: float = 1.11e6, class_offset_hz: float = 0.0,
              angular: float = 1.0) -> dict[str, Any]:
    """A active in (|+1/2> + |-1/2>)/sqrt2; P parked with its electron in ``p_level`` and its
    nucleus in (|up> + |down>)/sqrt2. Evolve for ``window_s`` (one active gate window), with
    or without a pi pulse on A at the start. Returns P's stored coherence and A's leakage."""
    j = angular * J0_HZ_NM3 / r_nm**3
    h0 = hamiltonian(j, class_offset_hz)
    psi_a = np.zeros(4, dtype=complex)
    psi_a[1] = psi_a[2] = 1 / math.sqrt(2)
    psi_p = np.zeros(4, dtype=complex)
    psi_p[round(1.5 - p_level)] = 1.0
    psi_n = np.array([1, 1], dtype=complex) / math.sqrt(2)
    psi = np.kron(np.kron(psi_a, psi_p), psi_n)
    rho = np.outer(psi, psi.conj())
    t_used = 0.0
    if pulse:
        u, dur = gaussian_pi(h0, rabi_hz)
        rho = u @ rho @ u.conj().T
        t_used = dur
    rest = max(0.0, window_s - t_used)
    u = expm(-1j * h0 * rest)
    rho = u @ rho @ u.conj().T
    # reference: same evolution with J = 0 (no crosstalk from the coupling); the pulse effect
    # on P is then isolated by comparing with the no-pulse case
    return {"r_nm": r_nm, "J_MHz": j / 1e6, "p_level": p_level, "pulse": pulse,
            "window_us": window_s * 1e6, "stored_coherence": _stored_coherence(rho),
            "leak_A": _leak_a(rho), "class_offset_MHz": class_offset_hz / 1e6}
