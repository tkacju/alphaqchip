"""Clock transitions of 14N@C60-C9H8O, and the sensitivity of each transition to field,
hyperfine and ZFS noise.

**The Hamiltonian.** S = 3/2, 14N (I = 1), D = 17.17 MHz, E = 0.39 MHz, A = 15.86 MHz,
g = 2.00165, from the validated register (:func:`alphaqchip.spin.registers.nc60_register`). It is
linear in B, A and D, so the derivative operators are exact differences:
V_B = H(1 T n) - H(0), V_A = H(A + 1 Hz) - H(A), V_D likewise.

**Sensitivities.** For a transition i -> j at field B:
- df/dB = <j|V_B|j> - <i|V_B|i> (Hellmann-Feynman), and likewise df/dA and df/dD;
- d2f/dB2 = 2 sum_k |V_kj|^2/(E_j - E_k) - (the same for i), from second-order perturbation
  theory.

**Clock point.** A field where df/dB changes sign along a transition that stays allowed (its
transverse or parallel drive matrix element is above a threshold). Levels are followed by
maximum eigenvector overlap between field steps.

**What it can and cannot help.**
- Magnetic-field noise of rms delta_B gives frequency noise of about 0.5 |f''| delta_B^2 at a
  clock point, against |f'| delta_B elsewhere.
- Hyperfine-modulation noise needs df/dA = 0 as well.
- ZFS noise needs df/dD = 0.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from alphaqchip.spin.hamiltonian import SpinSystem
from alphaqchip.spin.registers import nc60_register

FloatArray = npt.NDArray[np.float64]
ComplexArray = npt.NDArray[np.complex128]

PARAMS = {"D": 17.17e6, "E": 0.39e6, "A": 15.86e6, "g": 2.00165}


def _system(d: float, e: float, a: float, g: float) -> SpinSystem:
    return nc60_register(nitrogen="14N", static_zfs_hz=d, hyperfine_hz=a, g_e=g, zfs_e_hz=e)


def direction(theta_deg: float, phi_deg: float) -> FloatArray:
    t, p = math.radians(theta_deg), math.radians(phi_deg)
    return np.array([math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t)])


@dataclass(frozen=True)
class Operators:
    h0: ComplexArray
    vb: ComplexArray  # Hz per tesla along the field direction
    va: ComplexArray  # Hz per Hz of A
    vd: ComplexArray  # Hz per Hz of D
    sx: ComplexArray  # electron drive perpendicular (lab x)
    sy: ComplexArray
    sz: ComplexArray


def operators(n: FloatArray, p: dict[str, float] = PARAMS) -> Operators:
    sysm = _system(p["D"], p["E"], p["A"], p["g"])
    h0 = sysm.hamiltonian((0.0, 0.0, 0.0))
    vb = sysm.hamiltonian(tuple(n)) - h0
    va = _system(p["D"], p["E"], p["A"] + 1.0, p["g"]).hamiltonian((0.0, 0.0, 0.0)) - h0
    vd = _system(p["D"] + 1.0, p["E"], p["A"], p["g"]).hamiltonian((0.0, 0.0, 0.0)) - h0
    sx, sy, sz = sysm.operators(0)
    return Operators(h0, vb, va, vd, sx, sy, sz)


@dataclass(frozen=True)
class ClockPoint:
    theta_deg: float
    phi_deg: float
    field_mT: float
    freq_MHz: float
    curvature_MHz_per_mT2: float
    dfdA: float  # dimensionless (Hz per Hz)
    dfdD: float
    drive: float  # max |<i|S_q|j>|^2 over q = x, y, z
    levels: tuple[int, int]


def scan(
    theta_deg: float, phi_deg: float = 0.0, b_max_t: float = 0.03, steps: int = 3001,
    min_drive: float = 0.02, p: dict[str, float] = PARAMS,
) -> list[ClockPoint]:
    """Clock points with |drive|^2 >= ``min_drive`` between 0 and ``b_max_t``."""
    n = direction(theta_deg, phi_deg)
    ops = operators(n, p)
    fields = np.linspace(1e-6, b_max_t, steps)
    dim = ops.h0.shape[0]
    prev_vec = None
    labels_e, labels_v = [], []
    for b in fields:
        w, v = np.linalg.eigh(ops.h0 + b * ops.vb)
        if prev_vec is not None:
            ov = np.abs(prev_vec.conj().T @ v)  # rows: previous labels, cols: new eigenvectors
            order = np.argmax(ov, axis=1)
            if len(set(order.tolist())) == dim:  # a clean permutation
                w, v = w[order], v[:, order]
        prev_vec = v
        labels_e.append(w)
        labels_v.append(v)
    e_arr = np.array(labels_e)
    out: list[ClockPoint] = []
    for i in range(dim):
        for j in range(i + 1, dim):
            dfdb = []
            for k, _ in enumerate(fields):
                v = labels_v[k]
                dfdb.append(np.real(v[:, j].conj() @ ops.vb @ v[:, j]
                                    - v[:, i].conj() @ ops.vb @ v[:, i]))
            dfdb_arr = np.array(dfdb)
            for k0 in np.nonzero(np.sign(dfdb_arr[:-1]) * np.sign(dfdb_arr[1:]) < 0)[0].tolist():
                kk = int(k0) if abs(dfdb_arr[k0]) < abs(dfdb_arr[k0 + 1]) else int(k0) + 1
                v = labels_v[kk]
                w_ = e_arr[kk]
                drive = max(abs(v[:, i].conj() @ op @ v[:, j]) ** 2
                            for op in (ops.sx, ops.sy, ops.sz))
                if drive < min_drive:
                    continue

                def second(idx: int, w_: FloatArray = w_, v: ComplexArray = v) -> float:
                    tot = 0.0
                    for m in range(dim):
                        if m == idx:
                            continue
                        gap = w_[idx] - w_[m]
                        if abs(gap) > 1.0:
                            tot += 2.0 * abs(v[:, m].conj() @ ops.vb @ v[:, idx]) ** 2 / gap
                    return tot

                curv = second(j) - second(i)  # Hz / T^2
                dfda = np.real(v[:, j].conj() @ ops.va @ v[:, j]
                               - v[:, i].conj() @ ops.va @ v[:, i])
                dfdd = np.real(v[:, j].conj() @ ops.vd @ v[:, j]
                               - v[:, i].conj() @ ops.vd @ v[:, i])
                out.append(ClockPoint(
                    theta_deg=theta_deg, phi_deg=phi_deg, field_mT=float(fields[kk] * 1e3),
                    freq_MHz=float(abs(w_[j] - w_[i]) / 1e6),
                    curvature_MHz_per_mT2=float(curv / 1e6 / 1e6),
                    dfdA=float(dfda), dfdD=float(dfdd), drive=float(drive), levels=(i, j),
                ))
    return out


def noise_at_clock(curvature_hz_per_t2: float, delta_b_rms_t: float) -> float:
    """rms frequency noise (Hz) at a clock point from Gaussian field noise of rms delta_B:
    f - <f> = 0.5 f'' (dB^2 - <dB^2>), rms = 0.5 |f''| sqrt(2) delta_B^2."""
    return 0.5 * abs(curvature_hz_per_t2) * math.sqrt(2.0) * delta_b_rms_t**2
