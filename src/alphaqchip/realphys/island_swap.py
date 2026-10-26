"""Exact single-molecule electron-nitrogen swap in N@C60-C9H8O (island hypothesis H3).

The island assumed eps_swap = (t_swap / 2) / T2 = 1.2e-3 (``alphaqchip.arch.highfid.swap_budget``:
14N, B0 0.15 T, RF 6 mT, perfect and perfectly selective pulses). Here one swap is integrated
pulse by pulse.

**Molecule** (field along the molecular axis, the island's oriented film):
H0 = nu_e S_z + D (S_z^2 - 5/4) + E (S_x^2 - S_y^2) + A S.I - gamma_n B0 I_z,
D = 17.17 MHz, E = 0.39 MHz, A(14N) = 15.86 MHz (measured on this derivative), A(15N) =
-22.25 MHz (moment ratio; the 15N-labelled derivative is not reported), nuclear quadrupole 0 (not
measured).

**Swap** (one way, as in Brown et al. 2011): rf pi on (+1/2, m0) <-> (+1/2, m1), then a Gaussian
microwave pi on (-1/2, m0) <-> (+1/2, m0). The electron qubit {(+1/2, m0), (-1/2, m0)} ends in the
nuclear qubit {(+1/2, m0), (+1/2, m1)}. m0 = 0, m1 = +1 for 14N (the island's m_I = 0 class);
m0 = -1/2, m1 = +1/2 for 15N.

**rf pulse.** The full linear field B1 cos(2 pi f t + phi) (gamma_e S_x - gamma_n I_x) in the
interaction picture of H0, integrated in steps of 4 ps (``exact``): the ENDOR enhancement, the
Bloch-Siegert shifts of the electron levels, counter-rotating terms and every off-resonant nuclear
transition (for 14N the 0 <-> +1 and -1 <-> 0 lines in one electron manifold are split only by
second-order hyperfine terms, ~30 kHz at 0.15 T) are included. For long, weak pulses the
``rwa`` mode keeps the near-resonant nuclear terms and adds the electron Bloch-Siegert shifts at
second order; the two modes are cross-checked.

**Microwave pulse.** Gaussian envelope (+-3 sigma), rotating-wave in the eigenbasis, all
Delta m_S = +-1 lines (satellites at +-2D, other nitrogen manifolds at A m_I).

**Noise** (the island's own numbers, H1): quasi-static electron detuning, rms 12.6 kHz (Gauss-
Hermite nodes); Markovian electron dephasing T2 = 2.09 ms (applied by symmetric splitting, which is
exact to first order in t / T2); relative rf amplitude error as a parameter.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any, Protocol

import numpy as np
import numpy.typing as npt

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]
TWO_PI = 2.0 * math.pi
MU_B_OVER_H = 13.996245e9
ISOTOPES = {"14N": {"I": 1.0, "A": 15.86e6, "gamma": 3.0777e6, "m0": 0.0, "m1": 1.0},
            "15N": {"I": 0.5, "A": -22.25e6, "gamma": -4.3173e6, "m0": -0.5, "m1": 0.5}}


def spin_ops(s: float) -> tuple[ComplexArray, ComplexArray, ComplexArray]:
    m = np.arange(s, -s - 1, -1)
    n = len(m)
    sp = np.zeros((n, n), dtype=complex)
    for k in range(1, n):
        sp[k - 1, k] = math.sqrt(s * (s + 1) - m[k] * (m[k] + 1))
    sm = sp.conj().T
    c128 = np.complex128
    return (np.asarray(np.diag(m), dtype=c128), np.asarray((sp + sm) / 2, dtype=c128),
            np.asarray((sp - sm) / 2j, dtype=c128))


@dataclass(frozen=True)
class Molecule:
    isotope: str = "14N"
    b0_t: float = 0.15
    g: float = 2.0021
    d_hz: float = 17.17e6
    e_hz: float = 0.39e6
    quad_hz: float = 0.0

    def ops(self) -> dict[str, ComplexArray]:
        iso = ISOTOPES[self.isotope]
        sz, sx, sy = spin_ops(1.5)
        iz, ix, iy = spin_ops(iso["I"])
        ni = iz.shape[0]
        k = np.kron
        e4, ei = np.eye(4), np.eye(ni)
        out = {"Sz": k(sz, ei), "Sx": k(sx, ei), "Sy": k(sy, ei), "Iz": k(e4, iz),
               "Ix": k(e4, ix), "Iy": k(e4, iy)}
        return {name: np.asarray(op, dtype=np.complex128) for name, op in out.items()}

    def h0(self, delta_e_hz: float = 0.0) -> ComplexArray:
        iso = ISOTOPES[self.isotope]
        o = self.ops()
        nu_e = self.g * MU_B_OVER_H * self.b0_t
        sz, sx, sy = o["Sz"], o["Sx"], o["Sy"]
        n = sz.shape[0]
        h = ((nu_e + delta_e_hz) * sz + self.d_hz * (sz @ sz - 1.25 * np.eye(n))
             + self.e_hz * (sx @ sx - sy @ sy)
             + iso["A"] * (sz @ o["Iz"] + sx @ o["Ix"] + sy @ o["Iy"])
             - iso["gamma"] * self.b0_t * o["Iz"])
        if self.quad_hz:
            i = iso["I"]
            h = h + self.quad_hz * (o["Iz"] @ o["Iz"] - i * (i + 1) / 3 * np.eye(n))
        return np.asarray(h)

    def rf_operator(self) -> ComplexArray:
        """gamma . S per tesla of a linear field along x (Hz / T)."""
        o = self.ops()
        gamma_n = ISOTOPES[self.isotope]["gamma"]
        return np.asarray(self.g * MU_B_OVER_H * o["Sx"] - gamma_n * o["Ix"])


class SpinModel(Protocol):
    """Anything with a 12- (or 8-) level electron-nuclear Hamiltonian in the product basis."""

    def ops(self) -> dict[str, ComplexArray]: ...

    def h0(self, delta_e_hz: float = 0.0) -> ComplexArray: ...

    def rf_operator(self) -> ComplexArray: ...


class Eigen:
    """Eigenbasis of H0 with product-state labels."""

    def __init__(self, mol: SpinModel, delta_e_hz: float = 0.0) -> None:
        self.mol = mol
        h = mol.h0(delta_e_hz)
        w, v = np.linalg.eigh(h)
        o = mol.ops()
        self.w = w
        self.v = v
        self.ms = np.real(np.diag(v.conj().T @ o["Sz"] @ v))
        self.mi = np.real(np.diag(v.conj().T @ o["Iz"] @ v))
        self.sx = v.conj().T @ o["Sx"] @ v
        self.rf = v.conj().T @ mol.rf_operator() @ v
        self.sz_prod = np.real(np.diag(o["Sz"]))  # product basis S_z diagonal

    def index(self, ms: float, mi: float) -> int:
        return int(np.argmin((self.ms - ms) ** 2 + (self.mi - mi) ** 2))

    def to_eigen(self, rho_prod: ComplexArray) -> ComplexArray:
        return np.asarray(self.v.conj().T @ rho_prod @ self.v)

    def to_prod(self, rho_eig: ComplexArray) -> ComplexArray:
        return np.asarray(self.v @ rho_eig @ self.v.conj().T)


def _expm_herm(h: ComplexArray, dt: float) -> ComplexArray:
    w, v = np.linalg.eigh(h)
    return np.asarray((v * np.exp(-1j * TWO_PI * w * dt)) @ v.conj().T)


def rf_pulse_exact(eg: Eigen, b1_t: float, f_hz: float, duration: float, phase: float = 0.0,
                   dt: float = 4e-12, t0: float = 0.0) -> ComplexArray:
    """Interaction-picture propagator (eigenbasis of H0) of a rectangular linear rf pulse,
    without the rotating-wave approximation, starting at lab time t0."""
    n = len(eg.w)
    steps = max(1, round(duration / dt))
    dt = duration / steps
    u = np.eye(n, dtype=complex)
    m = b1_t * eg.rf
    w = eg.w
    for k in range(steps):
        t = t0 + (k + 0.5) * dt
        ph = np.exp(1j * TWO_PI * w * t)
        hi = math.cos(TWO_PI * f_hz * t + phase) * (ph[:, None] * m * ph.conj()[None, :])
        u = _expm_herm(hi, dt) @ u
    return u


def bloch_siegert_shifts(eg: Eigen, b1_t: float, f_hz: float, max_detuning: float = 3e6
                         ) -> FloatArray:
    """Second-order level shifts from every coupling not resonant within ``max_detuning``
    (and the counter-rotating part of the resonant ones), linear polarisation."""
    n = len(eg.w)
    m = b1_t * eg.rf
    de = eg.w[:, None] - eg.w[None, :]
    near = (np.abs(de - f_hz) < max_detuning) & (de > 0)
    off = ~np.eye(n, dtype=bool)
    # level a, partner b: terms 1/(E_a - E_b - f) and 1/(E_a - E_b + f); the resonant one of a
    # kept pair (E_a - E_b ~ +f for the upper level, ~ -f for the lower) is dynamic, not a shift
    with np.errstate(divide="ignore"):
        co = np.where(off & ~near, 1.0 / (de - f_hz), 0.0)
        counter = np.where(off & ~near.T, 1.0 / (de + f_hz), 0.0)
    co = np.nan_to_num(co, posinf=0.0, neginf=0.0)
    counter = np.nan_to_num(counter, posinf=0.0, neginf=0.0)
    return np.asarray(np.sum(np.abs(m) ** 2 / 4.0 * (co + counter), axis=1))


def _circular_shifts(eg: Eigen, b1_t: float, f_hz: float, near: npt.NDArray[np.bool_],
                     sense: int) -> FloatArray:
    """Second-order shifts for a circular field of the same co-rotating amplitude: only the
    co-rotating terms of transitions with the driven sense exist (no counter-rotating part)."""
    n = len(eg.w)
    m = b1_t * eg.rf
    de = eg.w[:, None] - eg.w[None, :]
    dmi = np.round(eg.mi[:, None] - eg.mi[None, :])
    dms = np.round(eg.ms[:, None] - eg.ms[None, :])
    # the driven sense raises m_I (sense = +1) or lowers it; electron terms follow the same sense
    # of rotation through S_x's matching component
    up = (np.sign(dmi + dms) == sense) & (de > 0)
    off = ~np.eye(n, dtype=bool)
    with np.errstate(divide="ignore"):
        a_up = np.where(off & up & ~near, 1.0 / (de - f_hz), 0.0)
        a_dn = np.where(off & up.T & ~near.T, 1.0 / (de + f_hz), 0.0)
    a_up = np.nan_to_num(a_up, posinf=0.0, neginf=0.0)
    a_dn = np.nan_to_num(a_dn, posinf=0.0, neginf=0.0)
    return np.asarray(np.sum(np.abs(m) ** 2 / 4.0 * (a_up + a_dn), axis=1))


def calibrated_rf(eg: Eigen, b1_t: float, a0: int, a1: int) -> float:
    """rf frequency resonant with the light-shifted transition a0 <-> a1 (two iterations)."""
    f = abs(eg.w[a1] - eg.w[a0])
    for _ in range(2):
        s = bloch_siegert_shifts(eg, b1_t, f)
        f = abs((eg.w[a1] + s[a1]) - (eg.w[a0] + s[a0]))
    return float(f)


def rf_pulse_rwa(eg: Eigen, b1_t: float, f_hz: float, duration: float, phase: float = 0.0,
                 t0: float = 0.0, max_detuning: float = 3e6, dt: float = 5e-9,
                 sense: int = 0) -> ComplexArray:
    """Rotating-wave propagator in the interaction picture of H0. Transitions within
    ``max_detuning`` of the rf are kept dynamically (co-rotating part; for 14N these include the
    -1 <-> 0 line 29 kHz away and the m_S = -1/2 lines ~1.1 MHz away); every other coupling,
    and the counter-rotating part of the kept ones, enters as its second-order (Bloch-Siegert)
    level shift |m|^2 / 4 [1 / (D - f) + 1 / (D + f)]."""
    n = len(eg.w)
    m = b1_t * eg.rf
    w = eg.w
    de = w[:, None] - w[None, :]
    near = (np.abs(de - f_hz) < max_detuning) & (de > 0)
    if sense:
        # circular polarisation: only upward transitions whose m_I changes with the resonant
        # sense are driven (with the Rabi frequency of the calibrated transition)
        dmi = np.round(eg.mi[:, None] - eg.mi[None, :])
        near = near & (np.sign(dmi) == sense)
    if sense:  # circular: the opposite rotation sense is neither driven nor shifted
        shift = _circular_shifts(eg, b1_t, f_hz, near, sense)
    else:
        shift = bloch_siegert_shifts(eg, b1_t, f_hz, max_detuning)
    ia, ib = np.nonzero(near)
    mab = 0.5 * m[ia, ib]
    det = de[ia, ib] - f_hz
    steps = max(1, math.ceil(duration / dt))
    dt = duration / steps
    u = np.eye(n, dtype=complex)
    base = np.diag(shift).astype(complex)
    for k in range(steps):
        t = t0 + (k + 0.5) * dt
        hi = base.copy()
        c = mab * np.exp(1j * TWO_PI * det * t - 1j * phase)
        hi[ia, ib] += c
        hi[ib, ia] += np.conj(c)
        u = _expm_herm(hi, dt) @ u
    return u


def mw_pulse_gaussian(eg: Eigen, f_hz: float, area: float = 0.5, length: float = 0.9e-6,
                      phase: float = 0.0, t0: float = 0.0, steps: int = 1800,
                      amp_scale: float = 1.0) -> ComplexArray:
    """Gaussian (+-3 sigma) microwave pulse, rotating-wave, all Delta m_S = +-1 lines. ``area``
    is the central-transition Rabi area (0.5 = pi). The drive is Omega(t) cos(2 pi f t + phi) S_x
    (Omega = central-transition Rabi frequency)."""
    n = len(eg.w)
    sigma = length / 6.0
    norm = sigma * math.sqrt(TWO_PI) * math.erf(3.0 / math.sqrt(2.0))
    omega0 = area / norm * amp_scale
    de = eg.w[:, None] - eg.w[None, :]
    dms = eg.ms[:, None] - eg.ms[None, :]
    lines = (np.abs(np.abs(dms) - 1.0) < 0.2) & (de > 0)
    dt = length / steps
    u = np.eye(n, dtype=complex)
    for k in range(steps):
        tl = (k + 0.5) * dt
        om = omega0 * math.exp(-((tl - length / 2) ** 2) / (2 * sigma**2))
        t = t0 + tl
        c = 0.5 * om * eg.sx * np.exp(1j * TWO_PI * (de - f_hz) * t - 1j * phase)
        hi = np.where(lines, c, 0.0)
        hi = hi + hi.conj().T
        u = _expm_herm(hi, dt) @ u
    return u


def free_phase(eg: Eigen, t: float) -> ComplexArray:
    return np.diag(np.exp(-1j * TWO_PI * eg.w * t))


def dephase(rho_prod: ComplexArray, sz_diag: FloatArray, t2: float, t: float,
            sigma_qs_hz: float = 0.0) -> ComplexArray:
    """Electron dephasing for time t, in the product basis: Markovian sqrt(2/T2) S_z, and the
    exact Gaussian average over a quasi-static detuning delta S_z of rms sigma_qs (valid because
    the rf Hamiltonian of the rotating-wave model commutes with S_z)."""
    if t <= 0:
        return rho_prod
    dm2 = (sz_diag[:, None] - sz_diag[None, :]) ** 2
    expo = np.zeros_like(dm2)
    if np.isfinite(t2):
        expo += dm2 * t / t2
    if sigma_qs_hz:
        expo += dm2 * 2.0 * math.pi**2 * sigma_qs_hz**2 * t**2
    return np.asarray(rho_prod * np.exp(-expo))


@dataclass(frozen=True)
class SwapSpec:
    b1_t: float = 6e-3
    rf_mode: str = "exact"  # or "rwa"
    polarization: str = "linear"  # or "circular": only the resonant rotation sense is driven
    rf_scale: float = 1.0  # relative rf amplitude (error) at fixed calibrated duration
    mw_length: float = 0.9e-6
    t2: float = 2.09e-3
    sigma_qs_hz: float = 12.6e3
    qs_nodes: int = 0  # 0: exact Gaussian average (rotating-wave model); n: Gauss-Hermite nodes
    wait: float = 0.0  # storage time between store and retrieve (two-way)


def _pure_inputs(eg: Eigen, m0: float) -> dict[str, ComplexArray]:
    i1, i0 = eg.index(0.5, m0), eg.index(-0.5, m0)
    vecs = {"+X": (1, 1), "-X": (1, -1), "+Y": (1, 1j), "-Y": (1, -1j), "+Z": (1, 0),
            "-Z": (0, 1)}
    out = {}
    for lab, (c0, c1) in vecs.items():
        psi = np.zeros(len(eg.w), dtype=complex)
        psi[i0], psi[i1] = c0, c1
        psi /= np.linalg.norm(psi)
        out[lab] = np.outer(psi, psi.conj())  # eigenbasis
    return out


def _bloch(rho: ComplexArray, i1: int, i0: int) -> FloatArray:
    c = rho[i0, i1]
    return np.array([2 * c.real, -2 * c.imag, np.real(rho[i0, i0] - rho[i1, i1])])


def _kabsch(a: dict[str, FloatArray], b: dict[str, FloatArray]) -> FloatArray:
    x = np.array([a[k] / max(np.linalg.norm(a[k]), 1e-12) for k in a])
    y = np.array([b[k] / max(np.linalg.norm(b[k]), 1e-12) for k in a])
    u, _, vt = np.linalg.svd(x.T @ y)
    d = np.sign(np.linalg.det(u @ vt))
    return np.asarray((u @ np.diag([1.0, 1.0, d]) @ vt).T)


def swap_unitaries(mol: Molecule, spec: SwapSpec, delta_e_hz: float,
                   exact_dt: float = 2e-12) -> dict[str, Any]:
    """Eigenbasis interaction-picture propagators of the store (rf, then mw) for one quasi-static
    detuning; the rf duration is calibrated on the noiseless molecule (fixed per spec)."""
    iso = ISOTOPES[mol.isotope]
    eg0 = Eigen(mol)
    a0, a1 = eg0.index(0.5, iso["m0"]), eg0.index(0.5, iso["m1"])
    f_bare = eg0.w[a1] - eg0.w[a0]
    f_rf = math.copysign(calibrated_rf(eg0, spec.b1_t, a0, a1), f_bare)
    rabi = abs(eg0.rf[a1, a0]) * spec.b1_t
    t_rf = 1.0 / (2.0 * rabi)
    b0_ = eg0.index(-0.5, iso["m0"])
    f_mw = eg0.w[a0] - eg0.w[b0_]
    eg = Eigen(mol, delta_e_hz)
    sense = 0
    if spec.polarization == "circular":
        sense = int(np.sign(round(eg0.mi[a1] - eg0.mi[a0]))) * (1 if f_rf > 0 else -1)
    if spec.rf_mode == "exact":
        u_rf = rf_pulse_exact(eg, spec.b1_t * spec.rf_scale, abs(f_rf), t_rf, dt=exact_dt)
    else:
        u_rf = rf_pulse_rwa(eg, spec.b1_t * spec.rf_scale, abs(f_rf), t_rf, sense=sense)
    u_mw = mw_pulse_gaussian(eg, f_mw, length=spec.mw_length, t0=t_rf)
    return {"eg": eg, "u_rf": u_rf, "u_mw": u_mw, "t_rf": t_rf, "f_rf": f_rf, "f_mw": f_mw,
            "rabi_rf": rabi, "a0": a0, "a1": a1, "b0": b0_}


def one_way(mol: Molecule, spec: SwapSpec, exact_dt: float = 2e-12) -> dict[str, Any]:
    """Average/process fidelity and leakage of the store map, averaged over the quasi-static
    noise, with the fixed frame rotation of the ideal map removed (Kabsch on the noiseless
    output)."""
    iso = ISOTOPES[mol.isotope]
    analytic_qs = spec.qs_nodes == 0
    if spec.qs_nodes > 1 and spec.sigma_qs_hz > 0:
        x, wq = np.polynomial.hermite.hermgauss(spec.qs_nodes)
        nodes = list(zip(math.sqrt(2) * spec.sigma_qs_hz * x, wq / math.sqrt(math.pi),
                         strict=True))
    else:
        nodes = [(0.0, 1.0)]
    ref = swap_unitaries(mol, replace(spec, rf_scale=1.0), 0.0, exact_dt)
    eg0 = ref["eg"]
    inputs = _pure_inputs(eg0, iso["m0"])
    target = {k: _bloch(r, eg0.index(0.5, iso["m0"]), eg0.index(-0.5, iso["m0"]))
              for k, r in inputs.items()}
    t_total = ref["t_rf"] + spec.mw_length

    t_rf_now = ref["t_rf"]

    def outputs(u_rf: ComplexArray, u_mw: ComplexArray, eg: Eigen, t2: float,
                ideal: bool = False) -> tuple[dict[str, FloatArray], float]:
        res, leak = {}, 0.0
        for lab, r_in in inputs.items():
            r = u_rf @ r_in @ u_rf.conj().T
            # Markovian dephasing of the electron / cross coherence: the whole rf pulse and half
            # of the microwave pulse (first order in t / T2; afterwards the qubit is nuclear)
            r = eg.to_eigen(dephase(eg.to_prod(r), eg.sz_prod, t2,
                                    t_rf_now + spec.mw_length / 2,
                                    spec.sigma_qs_hz if (analytic_qs and not ideal) else 0.0))
            r = u_mw @ r @ u_mw.conj().T
            i_up, i_dn = eg.index(0.5, iso["m1"]), eg.index(0.5, iso["m0"])
            res[lab] = _bloch(r, i_up, i_dn)
            leak += (1.0 - float(np.real(r[i_up, i_up] + r[i_dn, i_dn]))) / len(inputs)
        return res, leak

    ideal_out, _ = outputs(ref["u_rf"], ref["u_mw"], eg0, math.inf, ideal=True)
    rot = _kabsch(ideal_out, target)
    fid_acc = dict.fromkeys(inputs, 0.0)
    leak_acc = 0.0
    for d, wgt in nodes:
        sw = swap_unitaries(mol, spec, d, exact_dt)
        out, leak = outputs(sw["u_rf"], sw["u_mw"], sw["eg"], spec.t2)
        for k in inputs:
            fid_acc[k] += wgt * 0.5 * (1.0 + (rot @ out[k]) @ target[k])
        leak_acc += wgt * leak
    f_avg = float(np.mean(list(fid_acc.values())))
    ideal_f = float(np.mean([0.5 * (1 + (rot @ ideal_out[k]) @ target[k]) for k in inputs]))
    return {"isotope": mol.isotope, "B0_T": mol.b0_t, "B1_mT": spec.b1_t * 1e3,
            "rf_mode": spec.rf_mode, "polarization": spec.polarization,
            "t_rf_us": ref["t_rf"] * 1e6,
            "rf_rabi_kHz": ref["rabi_rf"] / 1e3, "mw_length_us": spec.mw_length * 1e6,
            "t_swap_us": t_total * 1e6, "F_avg": f_avg, "F_pro": 1.5 * f_avg - 0.5,
            "error": 1.5 * (1.0 - f_avg), "leakage": leak_acc,
            "noiseless_error": 1.5 * (1.0 - ideal_f),
            "assumed_error_t_over_2T2": t_total / 2.0 / spec.t2}


# --------------------------------------------------------------------- echo-protected swap
def mw_pulse_gaussian_multi(eg: Eigen, freqs: list[float], area: float = 0.5,
                            length: float = 0.9e-6, phase: float = 0.0, t0: float = 0.0,
                            steps: int = 1800) -> ComplexArray:
    """A multi-tone Gaussian microwave pulse (one tone per frequency, each with the given
    central-transition area), rotating-wave, all Delta m_S = +-1 lines."""
    n = len(eg.w)
    sigma = length / 6.0
    norm = sigma * math.sqrt(TWO_PI) * math.erf(3.0 / math.sqrt(2.0))
    omega0 = area / norm
    de = eg.w[:, None] - eg.w[None, :]
    dms = eg.ms[:, None] - eg.ms[None, :]
    lines = (np.abs(np.abs(dms) - 1.0) < 0.2) & (de > 0)
    dt = length / steps
    u = np.eye(n, dtype=complex)
    for k in range(steps):
        tl = (k + 0.5) * dt
        om = omega0 * math.exp(-((tl - length / 2) ** 2) / (2 * sigma**2))
        t = t0 + tl
        c = np.zeros((n, n), dtype=complex)
        for f in freqs:
            c += 0.5 * om * eg.sx * np.exp(1j * TWO_PI * (de - f) * t - 1j * phase)
        hi = np.where(lines, c, 0.0)
        hi = hi + hi.conj().T
        u = _expm_herm(hi, dt) @ u
    return u


def echo_swap_unitaries(mol: Molecule, spec: SwapSpec, delta_e_hz: float,
                        echo_length: float = 0.9e-6, phase3: float | None = None
                        ) -> dict[str, Any]:
    """Echo-protected store (15N): rf pi/2 on the m_S = +1/2 nuclear line, a two-tone
    microwave pi on both central lines (m0 and m1), rf pi/2 on the m_S = -1/2 nuclear line,
    then a selective microwave pi on the m1 central line. The electron-coherence phase of
    the first half is undone in the second half (quasi-static noise refocused)."""
    iso = ISOTOPES[mol.isotope]
    eg0 = Eigen(mol)
    up0, up1 = eg0.index(0.5, iso["m0"]), eg0.index(0.5, iso["m1"])
    dn0, dn1 = eg0.index(-0.5, iso["m0"]), eg0.index(-0.5, iso["m1"])
    f_up = calibrated_rf(eg0, spec.b1_t, up0, up1)
    f_dn = calibrated_rf(eg0, spec.b1_t, dn0, dn1)
    rabi_up = abs(eg0.rf[up1, up0]) * spec.b1_t
    rabi_dn = abs(eg0.rf[dn1, dn0]) * spec.b1_t
    t_up = 1.0 / (4.0 * rabi_up)  # pi/2
    t_dn = 1.0 / (4.0 * rabi_dn)
    s_up = int(np.sign(round(eg0.mi[up1] - eg0.mi[up0]))) * (1 if eg0.w[up1] > eg0.w[up0] else -1)
    s_dn = int(np.sign(round(eg0.mi[dn1] - eg0.mi[dn0]))) * (1 if eg0.w[dn1] > eg0.w[dn0] else -1)
    if spec.polarization != "circular":
        s_up = s_dn = 0
    f_c0 = eg0.w[up0] - eg0.w[dn0]
    f_c1 = eg0.w[up1] - eg0.w[dn1]
    eg = Eigen(mol, delta_e_hz)
    t = 0.0
    u1 = rf_pulse_rwa(eg, spec.b1_t * spec.rf_scale, f_up, t_up, t0=t, sense=s_up)
    t += t_up
    u2 = mw_pulse_gaussian_multi(eg, [f_c0, f_c1], length=echo_length, t0=t)
    t += echo_length
    t3 = t

    def third(ph: float) -> ComplexArray:
        return rf_pulse_rwa(eg, spec.b1_t * spec.rf_scale, f_dn, t_dn, phase=ph, t0=t3,
                            sense=s_dn)

    if phase3 is None:
        # calibrate the second half's rf phase so that it completes the nuclear flip of the
        # +1/2 component (on the noiseless molecule; an experimenter does the same)
        psi = np.zeros(len(eg.w), dtype=complex)
        psi[eg.index(0.5, iso["m0"])] = 1.0
        best = (-1.0, 0.0)
        for ph in np.linspace(0.0, 2 * math.pi, 73)[:-1]:
            v = third(ph) @ (u2 @ (u1 @ psi))
            pop = abs(v[eg.index(-0.5, iso["m1"])]) ** 2
            best = max(best, (pop, ph))
        lo = best[1] - 2 * math.pi / 72
        for ph in np.linspace(lo, lo + 4 * math.pi / 72, 41):
            v = third(ph) @ (u2 @ (u1 @ psi))
            pop = abs(v[eg.index(-0.5, iso["m1"])]) ** 2
            best = max(best, (pop, ph))
        phase3 = best[1]
    u3 = third(phase3)
    t += t_dn
    u4 = mw_pulse_gaussian(eg, f_c1, length=spec.mw_length, t0=t)
    return {"eg": eg, "us": [u1, u2, u3, u4], "t_coh": t_up + echo_length + t_dn,
            "t_total": t + spec.mw_length, "phase3": phase3}


def one_way_echo(mol: Molecule, spec: SwapSpec, nodes: int = 9) -> dict[str, Any]:
    """Average and process fidelity of the echo-protected store, the quasi-static detuning
    averaged with Gauss-Hermite nodes (the residual phase is small after the echo)."""
    iso = ISOTOPES[mol.isotope]
    ref = echo_swap_unitaries(mol, replace(spec, rf_scale=1.0), 0.0)
    eg0 = ref["eg"]
    inputs = _pure_inputs(eg0, iso["m0"])
    target = {k: _bloch(r, eg0.index(0.5, iso["m0"]), eg0.index(-0.5, iso["m0"]))
              for k, r in inputs.items()}

    def outputs(us: list[ComplexArray], eg: Eigen, t2: float, t_coh: float
                ) -> tuple[dict[str, FloatArray], float]:
        res, leak = {}, 0.0
        for lab, r_in in inputs.items():
            r = r_in
            for k, u in enumerate(us):
                r = u @ r @ u.conj().T
                if k == 2:  # Markovian dephasing of the electron coherence, whole echo window
                    r = eg.to_eigen(dephase(eg.to_prod(r), eg.sz_prod, t2,
                                            t_coh + spec.mw_length / 2))
            i_a, i_b = eg.index(0.5, iso["m1"]), eg.index(0.5, iso["m0"])
            res[lab] = _bloch(r, i_a, i_b)
            leak += (1.0 - float(np.real(r[i_a, i_a] + r[i_b, i_b]))) / len(inputs)
        return res, leak

    ideal, _ = outputs(ref["us"], eg0, math.inf, ref["t_coh"])
    rot = _kabsch(ideal, target)
    if spec.sigma_qs_hz > 0 and nodes > 1:
        x, wq = np.polynomial.hermite.hermgauss(nodes)
        pts = list(zip(math.sqrt(2) * spec.sigma_qs_hz * x, wq / math.sqrt(math.pi),
                       strict=True))
    else:
        pts = [(0.0, 1.0)]
    fid = dict.fromkeys(inputs, 0.0)
    leak_acc = 0.0
    for d, wgt in pts:
        sw = echo_swap_unitaries(mol, spec, d, phase3=ref["phase3"])
        out, leak = outputs(sw["us"], sw["eg"], spec.t2, sw["t_coh"])
        for k in inputs:
            fid[k] += wgt * 0.5 * (1.0 + (rot @ out[k]) @ target[k])
        leak_acc += wgt * leak
    f_avg = float(np.mean(list(fid.values())))
    ideal_f = float(np.mean([0.5 * (1 + (rot @ ideal[k]) @ target[k]) for k in inputs]))
    return {"isotope": mol.isotope, "B0_T": mol.b0_t, "B1_mT": spec.b1_t * 1e3,
            "polarization": spec.polarization, "t_store_us": ref["t_total"] * 1e6,
            "F_avg": f_avg, "error": 1.5 * (1.0 - f_avg), "leakage": leak_acc,
            "noiseless_error": 1.5 * (1.0 - ideal_f)}
