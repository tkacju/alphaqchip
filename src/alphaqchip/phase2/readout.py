"""Readout of a molecular electron spin through a nearby NV: the PR #13 "1.1 ms" figure,
taken apart (Phase II no-go audit, item 2).

**Four layers, kept separate:**
1. **Demonstrated.** Single-N@C60 NV-DEER detection at 4.7 K (Pinto 2020): an averaged
   detection, not single-shot readout. At 300 K the signal disappears.
2. **Optical-measurement limits under tested conditions.** The time NV-mediated readout needs
   for a target error, for each measured or optimistic photon budget:
   - conventional readout: contrast C, n photons per shot, per-shot SNR = C sqrt(n) / sqrt2;
   - spin-to-charge conversion: single-shot error 0.32 per shot at 300 K, per the evidence base;
   - resonant readout at <= 10 K: 6.8 % per 40 us shot.

   Shots are combined independently here; item 6 covers correlated failures.
3. **Physical bounds for any readout architecture:**
   - **Direct readout** of the electron must finish before the electron leaves its level:
     t_read <= eps / Gamma_exit.
   - **QND chain** through the molecule's own nucleus (map, then read the nucleus repeatedly):
     t_read <= eps T1n, the nuclear population lifetime. T1n is computed from the
     electron-jump model with the pseudo-secular hyperfine coupling (electron flips drag the
     nucleus via the flip-flop admixture ~ (A_perp / 2 nu_e)^2).
   - **Sensor speed:** one dipolar mapping needs t >= 1 / (2 J).
4. **Unmeasured alternatives:** better photon collection, spin-to-charge conversion with
   shorter shots, electrical (photocurrent) NV readout, several sensors per molecule. These
   are listed with the improvement each would have to deliver.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.special import erfcinv

from alphaqchip.phase2.en_memory import (
    ENSystem,
    Storage,
    _initial_state,
    g1_for_t1,
    hamiltonian_lab,
    jump_operators,
    liouvillian,
    one_over_e,
    unvec,
    vec,
)

J0_HZ_NM3 = 52.04e6


def coupling_on_axis(depth_nm: float) -> float:
    """|J| of a molecule directly above an NV at depth d (NV axis normal to the surface)."""
    return 2.0 * J0_HZ_NM3 / depth_nm**3


@dataclass(frozen=True)
class ShotModel:
    name: str
    per_shot_error: float  # two-outcome error of one shot (0.5 = no information)
    t_shot_s: float  # optical part of one shot
    provenance: str


def conventional_shot(contrast: float, photons: float, t_optical: float) -> ShotModel:
    """Equivalent per-shot error of a Gaussian SNR = C sqrt(n) / sqrt2 (photon shot noise)."""
    snr = contrast * math.sqrt(photons) / math.sqrt(2.0)
    p = 0.5 * math.erfc(snr / math.sqrt(2.0))
    return ShotModel(f"conventional C={contrast}, n={photons}", p, t_optical,
                     "photon statistics model")


def shots_needed(p: float, eps: float) -> float:
    """Independent shots for error eps (Gaussian approximation of the majority vote):
    N = (sqrt2 erfcinv(2 eps) / snr)^2, with snr the single-shot SNR of error p."""
    if p >= 0.5:
        return math.inf
    snr = math.sqrt(2.0) * float(erfcinv(2.0 * p))
    need = math.sqrt(2.0) * float(erfcinv(2.0 * eps))
    return max(1.0, (need / snr) ** 2)


def nv_mediated_time(shot: ShotModel, depth_nm: float, eps: float = 0.005,
                     qnd_overhead_s: float = 0.0) -> dict[str, Any]:
    """Readout time through an NV: N x (DEER mapping + optical shot [+ QND re-preparation])."""
    j = coupling_on_axis(depth_nm)
    t_map = 1.0 / (2.0 * j)
    n = shots_needed(shot.per_shot_error, eps)
    t = n * (t_map + shot.t_shot_s + qnd_overhead_s)
    return {"model": shot.name, "depth_nm": depth_nm, "J_MHz": j / 1e6, "shots": n,
            "t_read_s": t, "provenance": shot.provenance}


def direct_bound(exit_time_s: float, eps: float = 0.005) -> float:
    """Maximum duration of any direct (non-QND) electron readout at error eps."""
    return eps * exit_time_s


def nuclear_t1(sy: ENSystem, m_s: float, m_i: float, t1e: float, g2_ratio: float = 0.0,
               times: np.ndarray | None = None) -> float:
    """Nuclear population lifetime (1/e of <I_z>) under electron jumps, with the full
    (pseudo-secular) hyperfine coupling in the laboratory frame."""
    times = np.logspace(-6, 4, 161) if times is None else times
    g1 = g1_for_t1(sy.s, t1e, g2_ratio)
    lv = liouvillian(hamiltonian_lab(sy), jump_operators(sy, g1, g2_ratio * g1))
    st = Storage(m_s=m_s, pair=(m_i, m_i))
    rho0 = _initial_state(sy, st)
    de, dn = sy.dims
    rho0 = np.zeros_like(rho0)
    k = round(sy.s - m_s) * dn + round(sy.i - m_i)
    rho0[k, k] = 1.0
    iz = np.kron(np.eye(de), np.diag(np.arange(sy.i, -sy.i - 1, -1)))
    from scipy.linalg import expm

    y0 = m_i
    ys = []
    for t in times:
        r = unvec(expm(lv * t) @ vec(rho0), de * dn)
        ys.append(float(np.real(np.trace(iz @ r))) / y0)
    return one_over_e(times, ys)
