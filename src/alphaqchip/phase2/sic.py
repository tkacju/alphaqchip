"""SiC PL6 room-temperature register benchmark (Phase II candidate A).

**Register** (Ren et al., PRL 137, 100803 (2026); full text of arXiv:2609.13744v1):
- a shallow PL6 electron (S = 1, D = 1351 MHz) at B = 330 G along the c axis, with the qubit
  in m_s = {0, -1};
- two 29Si nuclei (I = 1/2): n1 at SiIIb (A_zz 9.6 MHz, ODNMR 9.18 MHz) and n2 at SiIIa (A_zz
  12.5 MHz, ODNMR 12.16 MHz).

The full hyperfine tensors, T1, Hahn T2 and the gate details are in the Supplemental Material,
which was not retrieved. A_perp is therefore a scanned unknown, and T1 comes from other single
PL6 centres:
- 149 +- 12 us (Li 2022, bulk);
- 146 +- 44 us (Hu 2024, film);
- 188 +- 43 us (Hu 2024, waveguide).

**What the benchmark reproduces.** Each measured coherence time is set by one mechanism:
- **e-n Bell, 1.06 us, and GHZ, 0.75 us.** Both coherences span electron levels 0 and -1, so
  the model takes the quasi-static electron dephasing (Gaussian, from T2* = 1.75 us) as their
  limit.
- **Stored nuclear Bell, 244 us, and nuclear-nuclear Bell, 296 us.** Both have the electron
  parked in m_s = -1. The coherence (|01> vs |10> of n1 n2) changes its precession rate by
  (A1 - A2) Delta m_s on every electron jump. With (A1 - A2) tau >> 1 each jump scrambles
  it, so the lifetime is 1/Gamma_exit(-1) = 3 T1 / (1 + r), where r = gamma/Omega is the
  unknown double-quantum ratio and T1 = 1/(3 Omega) (the NV convention).

The model's T1 convention is an assumption: the papers give "spin relaxation" fits without the
level model.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

from alphaqchip.phase2.en_memory import kron_c, liouvillian, spin_ops

GAMMA_E = 28.025e9  # Hz/T
GAMMA_29SI = -8.465e6  # Hz/T
TWO_PI = 2 * math.pi


@dataclass(frozen=True)
class PL6Register:
    d_hz: float = 1351e6
    b_t: float = 0.033
    a_zz: tuple[float, float] = (9.6e6, 12.5e6)
    a_perp: tuple[float, float] = (0.0, 0.0)  # unknown (Supplemental Material)
    t1: float = 149e-6  # Li 2022 (other centre); T1 = 1/(3 Omega)
    r_dq: float = 1.0  # gamma/Omega, unknown
    t2_star_e: float = 1.75e-6  # Ren 2026 (this centre)

    @property
    def omega(self) -> float:
        return 1.0 / (3.0 * self.t1)


def operators() -> dict[str, npt.NDArray[np.complex128]]:
    sz, sp, sm = spin_ops(1.0)
    iz, ip, im = spin_ops(0.5)
    e3, e2 = np.eye(3), np.eye(2)
    k = kron_c
    o: dict[str, npt.NDArray[np.complex128]] = {
        "Sz": k(k(sz, e2), e2), "Sp": k(k(sp, e2), e2), "Sm": k(k(sm, e2), e2)}
    o["Sx"] = (o["Sp"] + o["Sm"]) / 2
    o["Sy"] = (o["Sp"] - o["Sm"]) / 2j
    for n, (a, b) in enumerate(((iz, e2), (e2, iz))):
        o[f"I{n}z"] = k(k(e3, a), b)
    ix, iy = (ip + im) / 2, (ip - im) / 2j
    o["I0x"], o["I0y"] = k(k(e3, ix), e2), k(k(e3, iy), e2)
    o["I1x"], o["I1y"] = k(k(e3, e2), ix), k(k(e3, e2), iy)
    return o


def hamiltonian(reg: PL6Register, detuning_hz: float = 0.0) -> npt.NDArray[np.complex128]:
    o = operators()
    h = (reg.d_hz * o["Sz"] @ o["Sz"] + (GAMMA_E * reg.b_t + detuning_hz) * o["Sz"])
    for n in range(2):
        h = h + reg.a_zz[n] * o["Sz"] @ o[f"I{n}z"]
        h = h + reg.a_perp[n] * (o["Sx"] @ o[f"I{n}x"] + o["Sy"] @ o[f"I{n}y"])
        h = h - GAMMA_29SI * reg.b_t * o[f"I{n}z"]
    return TWO_PI * h


def jumps(reg: PL6Register) -> list[npt.NDArray[np.complex128]]:
    """0 <-> +-1 at Omega (S+- gives |<|S|>|^2 = 2, so g1 = Omega/2); -1 <-> +1 at gamma (S+-^2
    gives 4, so g2 = gamma/4)."""
    o = operators()
    g1 = reg.omega / 2.0
    g2 = reg.r_dq * reg.omega / 4.0
    out = [math.sqrt(g1) * o["Sp"], math.sqrt(g1) * o["Sm"]]
    if g2 > 0:
        out += [math.sqrt(g2) * o["Sp"] @ o["Sp"], math.sqrt(g2) * o["Sm"] @ o["Sm"]]
    return out


def _idx(ms: int, n0: int, n1: int) -> int:
    """|ms, n0, n1> with n = 0 (up, m_I = +1/2) or 1 (down)."""
    return (1 - ms) * 4 + n0 * 2 + n1


def coherence_lifetime(reg: PL6Register, a: tuple[int, int, int], b: tuple[int, int, int],
                       times: npt.NDArray[np.float64], quasi_static: bool) -> dict[str, Any]:
    """1/e time of |rho_ab| for the state (|a> + |b>)/sqrt2 under jumps (+ quasi-static
    electron detuning averaged with 21-point Gauss-Hermite if ``quasi_static``)."""
    ia, ib = _idx(*a), _idx(*b)
    psi = np.zeros(12, dtype=complex)
    psi[ia] = psi[ib] = 1 / math.sqrt(2)
    rho0 = np.outer(psi, psi.conj()).reshape(-1, order="F")
    sigma = math.sqrt(2.0) / (TWO_PI * reg.t2_star_e) if quasi_static else 0.0
    xs, ws = np.polynomial.hermite_e.hermegauss(21 if quasi_static else 1)
    ws = ws / ws.sum()
    acc = np.zeros(len(times), dtype=complex)
    ls = jumps(reg)
    for x, w in zip(xs, ws, strict=True):
        lv = liouvillian(hamiltonian(reg, sigma * x), ls)
        for k, t in enumerate(times):
            r = (expm(lv * t) @ rho0).reshape(12, 12, order="F")
            acc[k] += w * r[ia, ib]
    y = 2 * np.abs(acc)
    target = math.exp(-1)
    t_1e = math.inf
    for k in range(1, len(times)):
        if y[k] < target <= y[k - 1]:
            f = (math.log(y[k - 1]) - math.log(target)) / (math.log(y[k - 1]) - math.log(y[k]))
            t_1e = float(times[k - 1] + f * (times[k] - times[k - 1]))
            break
    return {"t_1e_s": t_1e, "exit_rate_minus1": reg.omega * (1 + reg.r_dq)}
