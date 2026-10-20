"""Route A (fullerene-NV hybrid) for the room-temperature ququart study (2026-10-20):
NV-assisted dissipative initialisation and four-outcome readout of one N@C60-C9H8O.

**Geometry.**
- The field B0 lies along the NV axis (z).
- The fullerene (full 12-level ``ququart.Quartet``) has its ZFS axis at (theta_f, phi_f) to B0.
- The NV-fullerene vector r is at (theta_r, phi_r) to B0.
- The coupling is the full point-dipole tensor, H_dd = J [S_F.S_A - 3 (S_F.n)(S_A.n)], with
  J = 52.04 MHz nm^3 / r^3; no secular approximation is made.

**The pumping primitive** |j>_F |0>_A <-> |j-1>_F |-1>_A:
- F levels are labelled j = 0..3 in energy order (j = 0 is m_S = -3/2 for g > 0).
- Energy conservation needs the fullerene line (j -> j-1) to equal the NV 0 <-> -1 line,
  D_NV - gamma B. For g = 2 this happens near 51 mT, a lab-frame level crossing.
- The matrix element comes from the S_F^- S_A^- ("double-flip") part of H_dd and scales as
  sin^2(theta_r). The calculation evaluates it exactly in the eigenbases.

**Pumping model.** Each step is: NV optical reset -> exchange at the matching field. The
exchange is a two-level problem per joint pair:
- coherent coupling g;
- Gaussian quasi-static detuning from the fullerene and NV T2*;
- Markovian damping from their echo T2.

It is wrapped in a population Markov chain:
- reverse pumping from the NV |-1> population left by an imperfect reset;
- fullerene population relaxation (``ququart.rate_matrix``, calibrated to the measured T1);
- optical backaction, with a probability per reset that the fullerene state is scrambled.

A full 12 x 3 Lindblad check of the exchange step is in the tests.

**Readout model.** NV-mediated two-bit phase estimation of m_S:
- the secular coupling makes the NV phase proportional to m_S;
- each bit is written into an NV nuclear memory;
- the bits are read by repetitive single-shot nuclear readout (demonstrated at room
  temperature for 13C by Drau et al., PRL 110, 060502 (2013): F = 96 +- 1.2 %).

The result is a 4 x 4 confusion matrix that includes fullerene T1 jumps during the extraction.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.optimize import brentq

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys.island_swap import MU_B_OVER_H, Eigen, spin_ops

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]

G_NV = 2.0028
D_NV_HZ = 2.870e9  # room temperature
DD_NV_DT = -74.2e3  # Hz / K near 300 K (Acosta et al., PRL 104, 070801 (2010))
MU0_4PI = 1e-7
MU_B = 9.2740100783e-24
H_PLANCK = 6.62607015e-34


def dipolar_j_hz(r_nm: float, g1: float = q.G_MEAS, g2: float = G_NV) -> float:
    """Point-dipole constant J = mu0/4pi g1 g2 muB^2 / (h r^3) in Hz (52.0 MHz at 1 nm)."""
    return MU0_4PI * g1 * g2 * MU_B**2 / (H_PLANCK * (r_nm * 1e-9) ** 3)


def unit(theta: float, phi: float) -> FloatArray:
    return np.array([math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi),
                     math.cos(theta)])


def nv_h0(b0_t: float, d_hz: float = D_NV_HZ) -> FloatArray:
    """NV ground state, field along its axis; basis m = (+1, 0, -1)."""
    sz, _, _ = spin_ops(1.0)
    return np.real(np.asarray(d_hz * (sz @ sz - 2 / 3 * np.eye(3)) + G_NV * MU_B_OVER_H * b0_t
                              * sz))


NV_INDEX = {1: 0, 0: 1, -1: 2}


@dataclass(frozen=True)
class Hybrid:
    """One N@C60-C9H8O next to one NV."""

    r_nm: float = 6.0
    theta_r: float = math.pi / 2
    phi_r: float = 0.0
    theta_f: float = math.radians(20.0)
    phi_f: float = 0.0
    isotope: str = "14N"
    d_nv_hz: float = D_NV_HZ

    def fullerene(self, b0_t: float) -> Eigen:
        return Eigen(q.Quartet(isotope=self.isotope, b0_t=b0_t, theta=self.theta_f,
                               phi=self.phi_f))

    def level(self, eg: Eigen, j: int, mi: float) -> int:
        """Eigenstate index of fullerene level j (0..3 = m_S -3/2..+3/2) in manifold m_I."""
        return eg.index(j - 1.5, mi)

    def nv_line_hz(self, b0_t: float) -> float:
        e = np.diag(nv_h0(b0_t, self.d_nv_hz))
        return float(e[NV_INDEX[-1]] - e[NV_INDEX[0]])

    def f_line_hz(self, b0_t: float, j: int, mi: float) -> float:
        eg = self.fullerene(b0_t)
        return float(eg.w[self.level(eg, j, mi)] - eg.w[self.level(eg, j - 1, mi)])

    def matching_field(self, j: int, mi: float, lo: float = 0.040, hi: float = 0.062,
                       first_order: bool = True) -> float:
        """Field where |j, 0> and |j-1, -1> are degenerate. With ``first_order`` the diagonal
        (secular) dipolar shifts of the two product states are included: the target state
        |j-1, -1> is shifted by about J (1 - 3 cos^2 theta_r) m_(j-1), comparable to the
        pumping element, so omitting it leaves the exchange detuned (exact 36-level check)."""

        def mismatch(b: float) -> float:
            d = self.f_line_hz(b, j, mi) - self.nv_line_hz(b)
            if first_order:
                d -= self.diagonal_shift_hz(b, j - 1, -1, mi) - self.diagonal_shift_hz(b, j, 0,
                                                                                        mi)
            return d

        return float(brentq(mismatch, lo, hi, xtol=1e-12))

    def diagonal_shift_hz(self, b0_t: float, jf: int, m_nv: int, mi: float) -> float:
        """First-order dipolar energy shift <jf, m_nv| H_dd |jf, m_nv> (Hz)."""
        eg = self.fullerene(b0_t)
        o = q.Quartet(isotope=self.isotope).ops()
        s_f = [np.asarray(eg.v.conj().T @ o[k] @ eg.v) for k in ("Sx", "Sy", "Sz")]
        sz, sx, sy = spin_ops(1.0)
        s_a = [sx, sy, sz]
        n = unit(self.theta_r, self.phi_r)
        t = np.eye(3) - 3 * np.outer(n, n)
        idx, ia = self.level(eg, jf, mi), NV_INDEX[m_nv]
        d = sum(t[i, k] * s_f[i][idx, idx] * s_a[k][ia, ia]
                for i, k in itertools.product(range(3), range(3)))
        return float(np.real(dipolar_j_hz(self.r_nm) * d))

    def couplings(self, b0_t: float, j: int, mi: float) -> dict[str, Any]:
        """Matrix elements (Hz) at field b0_t: the pumping element <j-1,-1|H_dd|j,0> and the
        secular NV-line shift per fullerene level (readout)."""
        eg = self.fullerene(b0_t)
        o = q.Quartet(isotope=self.isotope).ops()
        s_f = [np.asarray(eg.v.conj().T @ o[k] @ eg.v) for k in ("Sx", "Sy", "Sz")]
        sz, sx, sy = spin_ops(1.0)
        s_a = [sx, sy, sz]  # NV basis already diagonal in m
        n = unit(self.theta_r, self.phi_r)
        t = np.eye(3) - 3 * np.outer(n, n)
        jj = dipolar_j_hz(self.r_nm)
        a, b = self.level(eg, j, mi), self.level(eg, j - 1, mi)
        a0, am = NV_INDEX[0], NV_INDEX[-1]
        pump = sum(t[i, k] * s_f[i][b, a] * s_a[k][am, a0]
                   for i, k in itertools.product(range(3), range(3)))
        shifts = []
        for jl in range(4):
            idx = self.level(eg, jl, mi)
            d = sum(t[i, k] * (s_f[i][idx, idx] * (s_a[k][am, am] - s_a[k][a0, a0]))
                    for i, k in itertools.product(range(3), range(3)))
            shifts.append(float(np.real(jj * d)))
        return {"pump_hz": float(abs(jj * pump)), "nv_shift_per_level_hz": shifts,
                "J_hz": jj}


# ----------------------------------------------------------------------- exchange step
def exchange_probability(g_hz: float, t_s: float, sigma_hz: float = 0.0,
                         gamma_m: float = 0.0, delta0_hz: float = 0.0,
                         nodes: int = 40) -> float:
    """Population moved |e> -> |g> in a two-level exchange with coupling g (H = g sigma_x,
    Hz), Gaussian quasi-static detuning of rms sigma around delta0, and Markovian damping of
    the oscillation at rate gamma_m (1/s)."""
    if sigma_hz > 0:
        x, w = np.polynomial.hermite_e.hermegauss(nodes)
        deltas = delta0_hz + sigma_hz * x
        weights = w / w.sum()
    else:
        deltas, weights = np.array([delta0_hz]), np.array([1.0])
    big_w = np.sqrt(4 * g_hz**2 + deltas**2)
    amp = 4 * g_hz**2 / big_w**2
    osc = np.cos(2 * np.pi * big_w * t_s) * math.exp(-gamma_m * t_s)
    return float(np.sum(weights * amp * (1 - osc) / 2))


@dataclass(frozen=True)
class PumpSpec:
    """Inputs of one pumping campaign. Values are scenarios, not measurements, unless noted."""

    p0: float = 0.85  # NV m_S = 0 after optical reset (literature range ~0.8-0.9 at 300 K)
    t1_s: float = q.T1_RT_RANGE[0]  # fullerene T1, measured slow component (powder, 295 K)
    relax_model: str = "rank1"
    t2star_f_s: float = 2e-6  # single-molecule fullerene T2* (not measured)
    t2_f_s: float = q.T2_HAHN_RT  # fullerene echo T2 (measured, powder)
    t2star_a_s: float = 2e-6  # shallow NV T2* (typical range 1-5 us)
    t2_a_s: float = 20e-6  # shallow NV echo T2 at room temperature (typical range 5-100 us)
    t_reset_s: float = 1.5e-6  # laser pulse + metastable-state decay
    t_field_s: float = 0.0  # field step between pumping conditions
    t_int_s: float | None = None  # exchange time (None: the resonant pi time 1/(4g))
    p_scramble: float = 0.0  # probability per NV reset that the fullerene state is scrambled
    field_error_hz: float = 0.0  # residual mismatch of the resonance condition


def step_matrix(spec: PumpSpec, j: int, g_hz: float) -> tuple[FloatArray, float]:
    """4x4 population map of one pumping step on (j -> j-1) and its duration."""
    t_int = spec.t_int_s if spec.t_int_s is not None else 1.0 / (4.0 * g_hz)
    sigma = math.sqrt(1 / (2 * (math.pi * spec.t2star_f_s) ** 2)
                      + 1 / (2 * (math.pi * spec.t2star_a_s) ** 2))
    gamma_m = 1 / spec.t2_f_s + 1 / spec.t2_a_s
    qx = exchange_probability(g_hz, t_int, sigma, gamma_m, spec.field_error_hz)
    pm = (1 - spec.p0) / 2  # NV left in |-1> by the reset (|+1> is inert at this crossing)
    ex = np.eye(4)
    ex[j - 1, j] += qx * spec.p0  # forward: F j -> j-1 with NV 0 -> -1
    ex[j, j] -= qx * spec.p0
    ex[j, j - 1] += qx * pm  # reverse pumping: F j-1 -> j with NV -1 -> 0
    ex[j - 1, j - 1] -= qx * pm
    dur = spec.t_reset_s + spec.t_field_s + t_int
    w = q.rate_matrix(spec.relax_model)
    w *= (1.0 / spec.t1_s) / q.slowest_rate(w)
    gen = w.T - np.diag(w.sum(axis=1))
    ev, vec = np.linalg.eig(gen * dur)
    relax = np.real(vec @ np.diag(np.exp(ev)) @ np.linalg.inv(vec))
    scr = (1 - spec.p_scramble) * np.eye(4) + spec.p_scramble * np.full((4, 4), 0.25)
    return np.asarray(ex @ relax @ scr, dtype=np.float64), dur


def pump(spec: PumpSpec, g_by_step: dict[int, float], rounds: int = 200,
         start: FloatArray | None = None) -> dict[str, Any]:
    """Repeat rounds of steps j = 3, 2, 1. Returns P(j=0) after each round, the steady state
    and the time to reach 90 % of the steady-state gain over the start."""
    p = np.full(4, 0.25) if start is None else start.copy()
    mats = {j: step_matrix(spec, j, g_by_step[j]) for j in (3, 2, 1)}
    t_round = sum(m[1] for m in mats.values())
    hist = [float(p[0])]
    for _ in range(rounds):
        for j in (3, 2, 1):
            p = mats[j][0] @ p
        hist.append(float(p[0]))
    steady = hist[-1]
    target = hist[0] + 0.9 * (steady - hist[0])
    n90 = next((i for i, v in enumerate(hist) if v >= target), rounds)
    return {"P0_steady": steady, "populations_steady": p.tolist(), "t_round_us": t_round * 1e6,
            "rounds_to_90pc": n90, "t_90pc_us": n90 * t_round * 1e6, "history": hist[:60]}


def ideal_steady_state(p0: float) -> FloatArray:
    """Reverse-pumping limit (no relaxation, perfect exchange): P_j proportional to r^j,
    r = p_-1 / p_0 = (1 - p0) / (2 p0)."""
    r = (1 - p0) / (2 * p0)
    v = r ** np.arange(4)
    return np.asarray(v / v.sum(), dtype=np.float64)


# ------------------------------------------------------------------------- photon budget
SIGMA_NV_532 = 3.1e-17  # cm^2, NV- absorption cross-section at 532 nm (Wee et al. 2007)
EPS_C60_532 = 940.0  # M^-1 cm^-1, C60 in toluene at 532 nm (secondary table; derivative unknown)


def fullerene_photons_per_reset(n_nv: float, eps_m: float = EPS_C60_532,
                                sigma_nv: float = SIGMA_NV_532) -> float:
    """Photons absorbed by a fullerene in the same focal spot while the NV absorbs n_nv."""
    sigma_f = 1000 * math.log(10) * eps_m / 6.02214076e23
    return n_nv * sigma_f / sigma_nv


def scramble_probability(n_f: float, p_per_photon: float) -> float:
    return 1.0 - (1.0 - p_per_photon) ** n_f


# ------------------------------------------------------------------------------ readout
@dataclass(frozen=True)
class ReadoutSpec:
    """NV-mediated two-bit phase estimation of the fullerene m_S, bits stored in two NV
    nuclear memories, then repetitive single-shot nuclear readout. Scenario values.

    Each round is a DEER echo:
    - NV pi/2;
    - tau/2;
    - NV pi + fullerene inversion;
    - tau/2;
    - NV pi/2 (phase-corrected by memory 1 in round 2).

    The secular coupling gives an NV phase 2 pi J_zz tau per fullerene level."""

    j_zz_hz: float = 0.24e6  # secular NV-line shift per fullerene level (6 nm, r perp. B0)
    nv_prep_error: float = 0.15  # NV not in |0> at the start of a round (laser reset ~0.85)
    t2_nv_s: float = 20e-6  # NV echo coherence during the phase accumulation
    inversion_error: float = 0.02  # fullerene m -> -m inversion (hard or composite pulses)
    write_s: float = 30e-6  # electron -> nuclear write (rf CNOT) per bit
    write_error: float = 0.02
    nuclear_readout_fidelity: float = 0.96  # 13C at 300 K (Dreau et al. 2013)
    t1_s: float = q.T1_RT_RANGE[0]
    relax_model: str = "rank1"
    p_scramble_between: float = 0.0  # backaction if the NV is re-initialised optically


def _flip(p_right: float, err: float) -> float:
    return p_right * (1 - err) + (1 - p_right) * err


def memory_bit_error(spec: ReadoutSpec, tau: float) -> float:
    """Probability that the bit stored in the nuclear memory is wrong (before readout):
    NV preparation, NV decoherence over tau, fullerene inversion and write errors."""
    deco = 0.5 * (1 - math.exp(-tau / spec.t2_nv_s))
    e = 1 - _flip(1 - spec.nv_prep_error, deco)
    e = 1 - _flip(1 - e, spec.inversion_error)
    return 1 - _flip(1 - e, spec.write_error)


def confusion_matrix(spec: ReadoutSpec) -> FloatArray:
    """C[k', k] = P(read k' | prepared level k), k = 0..3 (m_S = k - 3/2).

    - Bit 1 is the parity of k, from phase J tau1 = 1/2.
    - Bit 2 is k >= 2, from J tau2 = 1/4 after a parity correction controlled by memory 1.
    - A wrong memory-1 bit (or a parity change of the fullerene between rounds) makes bit 2 a
      coin flip.
    - The fullerene may jump (T1 model) between the start, round 1 and round 2.
    - Each stored bit is then read with the nuclear single-shot fidelity."""
    tau1 = 1 / (2 * spec.j_zz_hz)
    tau2 = 1 / (4 * spec.j_zz_hz)
    w = q.rate_matrix(spec.relax_model)
    w *= (1.0 / spec.t1_s) / q.slowest_rate(w)
    gen = w.T - np.diag(w.sum(axis=1))

    def prop(t: float) -> FloatArray:
        ev, vec = np.linalg.eig(gen * t)
        return np.asarray(np.real(vec @ np.diag(np.exp(ev)) @ np.linalg.inv(vec)))

    p_r1 = prop(tau1 / 2)
    p_r2 = prop(tau1 / 2 + spec.write_s + tau2 / 2)
    e1, e2 = memory_bit_error(spec, tau1), memory_bit_error(spec, tau2)
    r = 1 - spec.nuclear_readout_fidelity
    scr = spec.p_scramble_between
    c = np.zeros((4, 4))
    for k in range(4):
        for k1, k2 in itertools.product(range(4), range(4)):
            pk = p_r1[k1, k] * ((1 - scr) * p_r2[k2, k1] + scr * 0.25)
            if pk == 0.0:
                continue
            for m1, m2 in itertools.product((0, 1), (0, 1)):
                pm1 = 1 - e1 if m1 == k1 % 2 else e1
                pm2 = (1 - e2 if m2 == k2 // 2 else e2) if m1 == k2 % 2 else 0.5
                for r1, r2 in itertools.product((0, 1), (0, 1)):
                    pr = (1 - r if r1 == m1 else r) * (1 - r if r2 == m2 else r)
                    c[r1 + 2 * r2, k] += pk * pm1 * pm2 * pr
    return c


def readout_time_s(spec: ReadoutSpec, nuclear_readout_s: float = 0.12) -> float:
    """Dark extraction (2 rounds + 2 writes) + nuclear repetitive readout (Drau et al.:
    about 120 ms, about 20 000 repetitions, for 13C at 0.2 T)."""
    return (1 / (2 * spec.j_zz_hz) + 1 / (4 * spec.j_zz_hz) + 2 * spec.write_s
            + nuclear_readout_s)
