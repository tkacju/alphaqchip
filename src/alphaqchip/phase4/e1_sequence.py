"""E1: an executable protected-pair memory experiment at room temperature (Phase IV, Task 3).

**Design principle: no post-selection, no heralding.** The pair's zero-quantum (ZQ) coherence
rho_{01,10} is the protected quantity. It is invariant under global z rotations, while
single-quantum (SQ) coherences rotate as e^{+-i phi} and double-quantum (DQ) ones as
e^{+-2 i phi}. Cycling the phase phi of the preparation RF pulse over 0, 90, 180 and 270
degrees therefore isolates the ZQ signal (multiple-quantum filtering, as in NMR). The SQ
coherence of the same two nuclei is the unprotected single-nucleus reference, measured in the
same register, the same run and with the same readout. Contrast loss (SPAM, charge state,
mapping) multiplies both and cancels in the ratio of decay rates.

**What the model adds to Phase III:**
- **State-dependent readout leakage.** The two members' transverse couplings point in
  directions rotated by dphi, and their leakage amplitudes interfere. Leakage is a sinusoid
  in the ZQ phase a, with a dark state at a = dphi + 180 degrees.
- **The ZQ phase can be set without breaking symmetry.** A parked-electron DD pi rotation
  followed by an RF pi gives Z_L(2 dphi). For C3 pairs (dphi = 120 degrees) this reaches
  a in {0, 120, 240} degrees.
- **Shot noise.** Room-temperature averaged readout: contrast C, n0 photons per shot.

The register channel per readout block is Phase III's exact level-averaged nuclear channel
(`alphaqchip.phase4.nv_register.readout_channel`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

from alphaqchip.phase3 import lattice_pairs as lp

ComplexArray = npt.NDArray[np.complex128]
SX = np.array([[0, 0.5], [0.5, 0]], dtype=complex)
SY = np.array([[0, -0.5j], [0.5j, 0]], dtype=complex)
SZ = np.array([[0.5, 0], [0, -0.5]], dtype=complex)


def prepared_state(p_n: float, phi: float, z_l_angle: float = 0.0) -> ComplexArray:
    """Both nuclei polarised to <2 I_z> = p_n, then a global RF pi/2 about the axis at phi,
    then an (ideal) Z_L rotation by z_l_angle on the code space."""
    rho1 = 0.5 * np.eye(2) + p_n * SZ
    r = expm(-1j * (math.pi / 2) * (math.cos(phi) * SX + math.sin(phi) * SY))
    rho1 = r @ rho1 @ r.conj().T
    rho = np.kron(rho1, rho1)
    if z_l_angle:
        u = np.eye(4, dtype=complex)
        u[1, 1] = np.exp(-1j * z_l_angle / 2)
        u[2, 2] = np.exp(1j * z_l_angle / 2)
        rho = u @ rho @ u.conj().T
    return rho


def apply_blocks(chan: ComplexArray, rho: ComplexArray, m: int) -> ComplexArray:
    v = rho.reshape(-1)
    cm = np.linalg.matrix_power(chan, m)
    return np.asarray((cm @ v).reshape(4, 4))


def observables(rho: ComplexArray) -> dict[str, float]:
    """ZQ coherence |rho_{01,10}|, SQ (mean single-nucleus transverse coherence), DQ
    |rho_{00,11}|, code-space population and <Z_a Z_b>."""
    sq = 0.0
    for k in range(2):
        op = np.kron(SX + 1j * SY, np.eye(2)) if k == 0 else np.kron(np.eye(2), SX + 1j * SY)
        sq += abs(np.trace(op @ rho)) / 2
    zz = float(np.real(np.trace(np.kron(2 * SZ, 2 * SZ) @ rho)))
    return {"zq": float(abs(rho[1, 2])), "zq_phase": float(np.angle(rho[1, 2])),
            "sq": sq, "dq": float(abs(rho[0, 3])),
            "p_code": float(np.real(rho[1, 1] + rho[2, 2])), "zz": zz}


def phase_cycle_zq(chan: ComplexArray, p_n: float, m: int, z_l_angle: float = 0.0
                   ) -> dict[str, Any]:
    """ZQ extraction from a two-nucleus correlator (cos-type readout observable XX + YY,
    which a phase-stepped DD readout maps onto the electron) averaged over the four
    preparation phases: the DQ part cancels, the ZQ part survives."""
    vals = []
    for phi in (0.0, math.pi / 2, math.pi, 3 * math.pi / 2):
        rho = apply_blocks(chan, prepared_state(p_n, phi, z_l_angle), m)
        o = np.kron(2 * SX, 2 * SX) + np.kron(2 * SY, 2 * SY)  # = 2 (|01><10| + h.c.)
        vals.append(float(np.real(np.trace(o @ rho))))
    single = []
    for phi in (0.0, math.pi / 2, math.pi, 3 * math.pi / 2):
        rho = apply_blocks(chan, prepared_state(p_n, phi, z_l_angle), m)
        o = np.kron(2 * SX, 2 * SX) - np.kron(2 * SY, 2 * SY)  # DQ-type
        single.append(float(np.real(np.trace(o @ rho))))
    return {"zq_signal": float(np.mean(vals)), "per_phase": vals,
            "dq_signal_cycled": float(np.mean(single))}


@dataclass(frozen=True)
class Readout:
    contrast: float = 0.30  # ms=0 vs ms=+-1 fluorescence contrast at room temperature
    n0: float = 0.03  # photons per shot (bright state); 0.1 with a solid immersion lens
    mapping: float = 0.9  # nuclear -> electron mapping contrast (gate fidelity, finite pulses)


def shots_for(sigma_target: float, ro: Readout) -> float:
    """Shots for a standard deviation sigma_target on a +-1 observable (shot-noise limited,
    photon counting; sigma ~ sqrt(2 / n0) / (C * mapping) / sqrt(N))."""
    return (math.sqrt(2.0 / ro.n0) / (ro.contrast * ro.mapping) / sigma_target) ** 2


def perturbed_table(tab: lp.SiteTable, rng: np.random.Generator, sigma_rel: float,
                    contact_scale: float, contact_r0_nm: float = 0.35,
                    break_rel: float = 0.0) -> lp.SiteTable:
    """Hyperfine model error preserving the C3v orbits (one factor per orbit), an isotropic
    contact term with random sign and magnitude contact_scale * exp(-r / r0) kHz-scale
    (added to A_zz), and an optional per-site symmetry breaking (relative, e.g. strain)."""
    orbits = np.unique(tab.orbit)
    f_zz = {o: math.exp(rng.normal(0, sigma_rel)) for o in orbits}
    f_pp = {o: math.exp(rng.normal(0, sigma_rel)) for o in orbits}
    r = np.linalg.norm(tab.positions_nm, axis=1)
    a_zz = np.array(tab.a_zz, dtype=float).copy()
    a_pp = np.array(tab.a_perp, dtype=float).copy()
    for o in orbits:
        sel = tab.orbit == o
        contact = contact_scale * math.exp(-float(np.mean(r[sel])) / contact_r0_nm) * \
            rng.choice([-1.0, 1.0]) * rng.random()
        a_zz[sel] = a_zz[sel] * f_zz[o] + contact
        a_pp[sel] = a_pp[sel] * f_pp[o]
    if break_rel > 0:
        a_zz = a_zz * (1 + break_rel * rng.normal(0, 1, len(a_zz)))
    return replace(tab, a_zz=a_zz, a_perp=a_pp)


def window_yield(tab: lp.SiteTable, zz: tuple[float, float], perp: tuple[float, float],
                 c: float = 0.011, samples: int = 4000, seed: int = 1,
                 max_d_a_zz: float = 300.0) -> float:
    pairs = lp.find_pairs(tab, a_zz_window=zz, min_a_perp=perp[0], max_d_a_zz=max_d_a_zz,
                          max_perp_ratio=1.05)
    pairs = [p for p in pairs if p.same_orbit and max(p.a_perp) <= perp[1]]
    if not pairs:
        return 0.0
    res = lp.pair_yield_mc(tab, pairs, c=c, samples=samples, seed=seed, need=(1,))
    return float(res[">=1"])


def screening(p_yield: float, target: float = 0.9) -> float:
    """NVs to screen for P(at least one suitable register) >= target."""
    if p_yield <= 0:
        return math.inf
    return math.log(1 - target) / math.log(1 - p_yield)


def info() -> dict[str, Any]:
    return {"module": "e1_sequence", "observables": ["zq", "sq", "dq", "p_code", "zz"]}
