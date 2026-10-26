"""Exact spin dynamics of electron-nuclear state transfer in 15N@C60 (S = 3/2, I = 1/2).

This replaces two simplified estimates of Gate 0: the exponential floor exp(-2 t_rf / T2e) used
to decompose Brown et al. 2011, and the coherence-limited swap error t_swap / (2 T2) assumed by
the island (H3). Here the transfer is simulated pulse by pulse.

**System** (Brown et al., PRL 106, 110504 (2011), arXiv:1011.5157v2, main text and supplement):
8 levels |m_S> x |m_I>, m_S = 3/2 ... -3/2, m_I = 1/2, -1/2; isotropic hyperfine |a| = 22 MHz
(a < 0 for 15N, whose gyromagnetic ratio is negative), B0 = 0.35 T, X-band. The qubit is the
inner electron pair m_S = +-1/2 in m_I = -1/2 (states |1> = (+1/2, -1/2), |0> = (-1/2, -1/2)).

**Frame.** Doubly rotating frame at the microwave frequency (resonant with the m_I = -1/2 line)
and the rf frequency (resonant with the m_S = +1/2 nuclear transition). The secular energies are
replaced by the exact eigenvalues of the lab Hamiltonian nu_e S_z + nu_n I_z + a S.I (second-order
hyperfine shifts, ~a^2 / nu_e ~ 50 kHz); the ~1e-3 eigenvector mixing is neglected.

**Pulses** (rotating-wave): microwave nu_1 (cos phi S_x + sin phi S_y) on both nuclear manifolds
(the m_I = +1/2 line sits a = 22 MHz off resonance, so its off-resonant excitation is included);
rf Omega (cos phi I_x + sin phi I_y), resonant only in m_S = +1/2 (the other manifolds are >= 22
MHz away). Nominal durations: microwave pi 80 ns, rf pi 10 us (Brown 2011, p. 2).

**Decoherence** (Lindblad):
- electron dephasing sqrt(2 / T2e) S_z (inner coherence T2e);
- nuclear dephasing sqrt(2 / T2n) I_z (T2n = 135 ms at 10 K);
- outer-coherence loss sqrt(G_D) S_z^2: the supplement shows no outer (+-3/2 <-> +-1/2)
  coherence contributes to an echo beyond 70 us (Table II); a fluctuating zero-field splitting
  leaves the inner pair (equal m_S^2) untouched.
T1e (seconds at 10 K, Fig. 3) is neglected.

**Ensemble** (Gauss-Hermite quadrature): electron offsets (ESR linewidth < 0.6 MHz), nuclear
offsets (NMR linewidth 15 kHz), microwave and rf B1 scale factors (not reported: calibration
parameters).

**Observables.** The transfer sequence of Fig. 1d (pi/2 - tau_e1 - pi - tau_e1 - [rf pi (A),
mw pi (B)] - tau_n - rf pi - tau_n - [mw pi (B), rf pi (A)] - tau_e2 - pi - tau_e2 - echo) and
the reference Hahn echo with tau = tau_e1 + tau_e2 = 140 us. Inputs +-X, +-Y (phase of the pi/2),
+Z (a pi pulse), -Z (no pulse) as in the supplement. The state fidelity is
F = (1 + r_1 . r_0 / |r_0|^2) / 2 with r_1, r_0 the inner-pair Bloch vectors after the transfer
and the reference (after the fixed frame rotation that maps the ideal transfer onto the ideal
reference), which is the paper's normalisation against the reference echo.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]
TWO_PI = 2.0 * math.pi

MU_B_OVER_H = 13.996245e9  # Hz / T
GAMMA_15N = -4.3173e6  # Hz / T

# Brown et al. 2011, supplement Fig. 8 (two-way state fidelities) and Fig. 10 (BB1, +X)
BROWN_MEASURED = {"+X": 0.898, "+Y": 0.893, "+Z": 0.956, "-X": 0.895, "-Y": 0.899, "-Z": 0.940}
BROWN_BB1_PLUS_X = 0.937
BROWN_PROCESS_FIDELITY = 0.88
INPUTS = ("+X", "-X", "+Y", "-Y", "+Z", "-Z")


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


SZ, SX, SY = spin_ops(1.5)
IZ, IX, IY = spin_ops(0.5)
E4, E2 = np.eye(4), np.eye(2)
K = np.kron
OPS = {"Sz": K(SZ, E2), "Sx": K(SX, E2), "Sy": K(SY, E2), "Iz": K(E4, IZ), "Ix": K(E4, IX),
       "Iy": K(E4, IY)}
M_S = np.array([1.5, 0.5, -0.5, -1.5])
M_I = np.array([0.5, -0.5])
Q1, Q0 = 1 * 2 + 1, 2 * 2 + 1  # |1> = (+1/2, -1/2), |0> = (-1/2, -1/2)
N_UP, N_DN = 1 * 2 + 0, 1 * 2 + 1  # nuclear qubit in m_S = +1/2: m_I = +1/2, -1/2


@dataclass(frozen=True)
class Params:
    a_hz: float = -22.0e6
    b0_t: float = 0.35
    g: float = 2.0021
    t_mw_pi: float = 80e-9
    t_mw_sel: float = 80e-9  # the selective pi (B) on m_I = -1/2; "typical" 80 ns, not stated
    t_rf_pi: float = 10e-6
    t2e: float = 160e-6  # electron inner coherence during the rf / transfer pulses
    t2n: float = 0.135
    outer_t2: float = 2e-6  # outer coherences: gone well before 70 us (supplement, Table II)
    tau_e: float = 70e-6  # tau_e1 = tau_e2 (tau = 140 us)
    tau_n: float = 50e-6
    sigma_e_hz: float = 0.6e6 / 2.3548  # ESR linewidth < 0.6 MHz (FWHM)
    sigma_n_hz: float = 15e3 / 2.3548  # NMR linewidth 15 kHz (FWHM)
    sigma_mw: float = 0.0  # relative B1 spread, microwave (calibration parameter)
    sigma_rf: float = 0.0  # relative B1 spread, rf (calibration parameter)
    bb1: bool = False  # every microwave pulse replaced by BB1
    rf_composite: bool = False  # every rf pulse replaced by BB1 (an improvement, not in Brown)
    second_order: bool = True
    ideal_selectivity: bool = False  # budget switch: microwave acts on m_I = -1/2 only
    nodes: tuple[int, int, int, int] = (5, 5, 7, 7)  # quadrature: delta_e, delta_n, mw, rf

    @property
    def nu_e(self) -> float:
        return self.g * MU_B_OVER_H * self.b0_t

    @property
    def nu_n(self) -> float:
        return -GAMMA_15N * self.b0_t  # H_nZ = -gamma B I_z = +1.51 MHz I_z


# --------------------------------------------------------------------- static Hamiltonian
def rotating_energies(p: Params) -> FloatArray:
    """Diagonal of H/h (Hz) in the doubly rotating frame, product-basis order."""
    a = p.a_hz
    if p.second_order:
        h = (p.nu_e * OPS["Sz"] + p.nu_n * OPS["Iz"]
             + a * (OPS["Sz"] @ OPS["Iz"] + OPS["Sx"] @ OPS["Ix"] + OPS["Sy"] @ OPS["Iy"]))
        w, v = np.linalg.eigh(h)
        lab = np.empty(8)
        for k in range(8):  # assign eigenvalues to product states by overlap
            j = int(np.argmax(np.abs(v[k, :]) ** 2))
            lab[k] = w[j]
    else:
        lab = np.array([p.nu_e * ms + p.nu_n * mi + a * ms * mi for ms in M_S for mi in M_I])
    f_mw = (lab[Q1] - lab[Q0])  # resonant with the inner transition of m_I = -1/2
    f_rf = (lab[N_UP] - lab[N_DN])  # resonant with the m_S = +1/2 nuclear transition
    frame = np.array([f_mw * ms + f_rf * mi for ms in M_S for mi in M_I])
    e = lab - frame
    return np.asarray(e - e[Q0])


# --------------------------------------------------------------------- superoperators
def _dissipators(p: Params, outer: bool = True) -> list[ComplexArray]:
    """Lindblad operators. The outer-coherence term models a quasi-static zero-field-splitting
    spread (ESR linewidth < 0.6 MHz bounds it to ~0.1 MHz): it acts during free evolution and
    the 10 us rf pulses but not during the 80 ns microwave pulses (``outer=False``)."""
    ls = []
    if p.t2e and np.isfinite(p.t2e):
        ls.append(math.sqrt(2.0 / p.t2e) * OPS["Sz"])
    if p.t2n and np.isfinite(p.t2n):
        ls.append(math.sqrt(2.0 / p.t2n) * OPS["Iz"])
    if outer and p.outer_t2 and np.isfinite(p.outer_t2):
        # coherence decay rate (G/2) (m_i^2 - m_j^2)^2 = 2 G for outer pairs
        ls.append(math.sqrt(1.0 / (2.0 * p.outer_t2)) * OPS["Sz"] @ OPS["Sz"])
    return [np.asarray(x, dtype=np.complex128) for x in ls]


def liouvillian(h_hz: ComplexArray, ls: Sequence[ComplexArray]) -> ComplexArray:
    """Row-major vectorisation: vec(A rho B) = (A kron B^T) vec(rho)."""
    n = h_hz.shape[0]
    eye = np.eye(n)
    g = -1j * TWO_PI * (np.kron(h_hz, eye) - np.kron(eye, h_hz.T))
    for lk in ls:
        ld = lk.conj().T @ lk
        g += np.kron(lk, lk.conj()) - 0.5 * (np.kron(ld, eye) + np.kron(eye, ld.T))
    return g


def _diag_dissipation(p: Params) -> FloatArray:
    """Decay rate of every density-matrix element (all dissipators are diagonal)."""
    rates = np.zeros((8, 8))
    for lk in _dissipators(p):
        d = np.real(np.diag(lk))
        rates += 0.5 * (d[:, None] - d[None, :]) ** 2
    return rates


@dataclass
class Node:
    """One spin packet / pulse-amplitude configuration of the ensemble."""
    d_e: float
    d_n: float
    s_mw: float
    s_rf: float
    weight: float


def nodes(p: Params) -> list[Node]:
    def gh(n: int, sigma: float) -> tuple[FloatArray, FloatArray]:
        if n <= 1 or sigma == 0.0:
            return np.array([0.0]), np.array([1.0])
        x, w = np.polynomial.hermite.hermgauss(n)
        return math.sqrt(2.0) * sigma * x, w / math.sqrt(math.pi)

    xe, we = gh(p.nodes[0], p.sigma_e_hz)
    xn, wn = gh(p.nodes[1], p.sigma_n_hz)
    xm, wm = gh(p.nodes[2], p.sigma_mw)
    xr, wr = gh(p.nodes[3], p.sigma_rf)
    out = []
    for a, wa in zip(xe, we, strict=True):
        for b, wb in zip(xn, wn, strict=True):
            for c, wc in zip(xm, wm, strict=True):
                for d, wd in zip(xr, wr, strict=True):
                    out.append(Node(float(a), float(b), 1.0 + float(c), 1.0 + float(d),
                                    float(wa * wb * wc * wd)))
    return out


class Propagators:
    """Superoperators of the elementary steps for one node."""

    def __init__(self, p: Params, nd: Node) -> None:
        self.p = p
        self.nd = nd
        self.e = rotating_energies(p) + nd.d_e * np.real(np.diag(OPS["Sz"])) + nd.d_n * np.real(
            np.diag(OPS["Iz"]))
        self.h0 = np.asarray(np.diag(self.e), dtype=np.complex128)
        self.ls = _dissipators(p)
        self.ls_mw = _dissipators(p, outer=False)
        self.rates = _diag_dissipation(p)
        self._cache: dict[tuple[Any, ...], ComplexArray] = {}

    def free(self, t: float) -> ComplexArray:
        de = self.e[:, None] - self.e[None, :]
        f = np.exp(-1j * TWO_PI * de * t - self.rates * t)
        return np.diag(f.reshape(-1))

    def _pulse(self, kind: str, theta: float, phi: float) -> ComplexArray:
        key = (kind, round(theta, 12), round(phi, 12))
        if key in self._cache:
            return self._cache[key]
        p, nd = self.p, self.nd
        if kind in ("mw", "mwsel"):
            t_pi = p.t_mw_pi if kind == "mw" else p.t_mw_sel
            rabi = 0.5 / t_pi * nd.s_mw  # rotation angle 2 pi rabi t
            op = math.cos(phi) * OPS["Sx"] + math.sin(phi) * OPS["Sy"]
            if p.ideal_selectivity:
                proj = K(E4, np.diag([0.0, 1.0]).astype(complex))
                op = proj @ op @ proj
            t = theta / (TWO_PI * 0.5 / t_pi)
        else:
            rabi = 0.5 / p.t_rf_pi * nd.s_rf
            op = math.cos(phi) * OPS["Ix"] + math.sin(phi) * OPS["Iy"]
            t = theta / (TWO_PI * 0.5 / p.t_rf_pi)
        g = liouvillian(self.h0 + rabi * op, self.ls if kind == "rf" else self.ls_mw)
        u = expm(g * t)
        self._cache[key] = u
        return u

    def pulse(self, kind: str, theta: float, phi: float = 0.0) -> ComplexArray:
        """A nominal (theta, phi) pulse, or its BB1 version when configured."""
        composite = self.p.bb1 if kind != "rf" else self.p.rf_composite
        if not composite:
            return self._pulse(kind, theta, phi)
        f1 = math.acos(-theta / (4.0 * math.pi))
        seq = [(theta, phi), (math.pi, phi + f1), (2 * math.pi, phi + 3 * f1),
               (math.pi, phi + f1)]
        u = np.eye(64, dtype=complex)
        for th, ph in seq:
            u = self._pulse(kind, th, ph) @ u
        return u


# --------------------------------------------------------------------- sequences
Step = tuple[str, float, float]  # ("mw" | "rf" | "free", angle or time, phase)


def transfer_sequence(p: Params, phases: dict[str, float] | None = None) -> list[Step]:
    ph = {"A": 0.0, "B": 0.0, "R": 0.0, "pi": math.pi / 2, **(phases or {})}
    pi = math.pi
    return [("free", p.tau_e, 0.0), ("mw", pi, ph["pi"]), ("free", p.tau_e, 0.0),
            ("rf", pi, ph["A"]), ("mwsel", pi, ph["B"]),
            ("free", p.tau_n, 0.0), ("rf", pi, ph["R"]), ("free", p.tau_n, 0.0),
            ("mwsel", pi, ph["B"]), ("rf", pi, ph["A"]),
            ("free", p.tau_e, 0.0), ("mw", pi, ph["pi"]), ("free", p.tau_e, 0.0)]


def reference_sequence(p: Params, phases: dict[str, float] | None = None) -> list[Step]:
    ph = {"pi": math.pi / 2, **(phases or {})}
    return [("free", 2 * p.tau_e, 0.0), ("mw", math.pi, ph["pi"]), ("free", 2 * p.tau_e, 0.0)]


def preparation(label: str) -> list[Step]:
    """Input states as in the supplement: the phase of the pi/2 for +-X, +-Y; a pi for +Z; no
    pulse for -Z (thermal)."""
    if label == "-Z":
        return []
    if label == "+Z":
        return [("mw", math.pi, 0.0)]
    phase = {"+X": math.pi / 2, "-X": -math.pi / 2, "+Y": math.pi, "-Y": 0.0}[label]
    return [("mw", math.pi / 2, phase)]


def run(props: Propagators, steps: Sequence[Step]) -> ComplexArray:
    u = np.eye(64, dtype=complex)
    for kind, x, ph in steps:
        step = props.free(x) if kind == "free" else props.pulse(kind, x, ph)
        u = step @ u
    return u


def thermal_deviation() -> ComplexArray:
    return np.asarray(-OPS["Sz"], dtype=complex)


def qubit_bloch(rho: ComplexArray, i1: int = Q1, i0: int = Q0) -> FloatArray:
    """Bloch vector of the pair (|0> = i0, |1> = i1) from a (deviation) density matrix."""
    c = rho[i0, i1]
    return np.array([2 * c.real, -2 * c.imag, np.real(rho[i0, i0] - rho[i1, i1])])


def _vec(rho: ComplexArray) -> ComplexArray:
    return rho.reshape(-1)


def _mat(v: ComplexArray) -> ComplexArray:
    return v.reshape(8, 8)


def ensemble_bloch(p: Params, seq: Callable[[Params], list[Step]], labels: Sequence[str],
                   node_list: list[Node] | None = None) -> dict[str, FloatArray]:
    nl = node_list if node_list is not None else nodes(p)
    out = {lab: np.zeros(3) for lab in labels}
    rho0 = _vec(thermal_deviation())
    for nd in nl:
        pr = Propagators(p, nd)
        body = run(pr, seq(p))
        for lab in labels:
            u = body @ run(pr, preparation(lab))
            out[lab] += nd.weight * qubit_bloch(_mat(u @ rho0))
    return out


def _alignment(ideal_t: dict[str, FloatArray], ideal_r: dict[str, FloatArray]) -> FloatArray:
    """The rotation (orthogonal matrix) that maps the ideal transfer outputs onto the ideal
    reference outputs (a fixed frame change of the detection, Kabsch)."""
    a = np.array([ideal_t[k] / np.linalg.norm(ideal_t[k]) for k in ideal_t])
    b = np.array([ideal_r[k] / np.linalg.norm(ideal_r[k]) for k in ideal_t])
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    return np.asarray((u @ np.diag([1.0, 1.0, d]) @ vt).T)


@dataclass
class TransferResult:
    params: Params
    fidelities: dict[str, float]
    process_fidelity: float
    bloch_transfer: dict[str, list[float]] = field(default_factory=dict)
    bloch_reference: dict[str, list[float]] = field(default_factory=dict)

    def one_way_error(self) -> float:
        """If both directions contribute equally: 1 - sqrt(F_pro,2way)."""
        return 1.0 - math.sqrt(max(self.process_fidelity, 0.0))


def two_way_fidelities(p: Params, labels: Sequence[str] = INPUTS) -> TransferResult:
    ideal = replace(p, sigma_e_hz=0.0, sigma_n_hz=0.0, sigma_mw=0.0, sigma_rf=0.0,
                    t2e=math.inf, t2n=math.inf, nodes=(1, 1, 1, 1))
    it = ensemble_bloch(ideal, transfer_sequence, labels)
    ir = ensemble_bloch(ideal, reference_sequence, labels)
    rot = _alignment(it, ir)
    nl = nodes(p)
    bt = ensemble_bloch(p, transfer_sequence, labels, nl)
    br = ensemble_bloch(p, reference_sequence, labels, nl)
    fid = {}
    for lab in labels:
        r1 = rot @ bt[lab]
        r0 = br[lab]
        fid[lab] = float(0.5 * (1.0 + r1 @ r0 / (r0 @ r0)))
    f_avg = float(np.mean([fid[k] for k in labels]))
    return TransferResult(p, fid, 1.5 * f_avg - 0.5,
                          {k: (rot @ v).tolist() for k, v in bt.items()},
                          {k: v.tolist() for k, v in br.items()})


# --------------------------------------------------------------------- one-way swap
def one_way_swap(p: Params) -> dict[str, float]:
    """Electron inner qubit (m_I = -1/2) -> nuclear qubit (m_S = +1/2) by rf pi (A) then mw pi
    (B), for a pure input state of one molecule (no ensemble averaging unless p asks for it).
    Returns the average and process fidelities of the map, after the fixed frame rotation that
    maps the ideal output onto the input, and the population left outside the nuclear qubit."""
    labels = INPUTS
    pure = {"+X": (1, 1), "-X": (1, -1), "+Y": (1, 1j), "-Y": (1, -1j), "+Z": (1, 0),
            "-Z": (0, 1)}

    def rho_in(lab: str) -> ComplexArray:
        c0, c1 = pure[lab]
        psi = np.zeros(8, dtype=complex)
        psi[Q0], psi[Q1] = c0, c1
        psi /= np.linalg.norm(psi)
        return np.outer(psi, psi.conj())

    def outputs(pp: Params) -> tuple[dict[str, FloatArray], float]:
        res = {lab: np.zeros(3) for lab in labels}
        leak = 0.0
        for nd in nodes(pp):
            pr = Propagators(pp, nd)
            u = run(pr, [("rf", math.pi, 0.0), ("mwsel", math.pi, 0.0)])
            for lab in labels:
                r = _mat(u @ _vec(rho_in(lab)))
                res[lab] += nd.weight * qubit_bloch(r, N_DN, N_UP)
                leak += nd.weight * (1.0 - float(np.real(r[N_UP, N_UP] + r[N_DN, N_DN]))) / 6
        return res, leak

    ideal = replace(p, sigma_e_hz=0.0, sigma_n_hz=0.0, sigma_mw=0.0, sigma_rf=0.0,
                    t2e=math.inf, t2n=math.inf, outer_t2=math.inf, nodes=(1, 1, 1, 1))
    target = {lab: qubit_bloch(rho_in(lab)) for lab in labels}
    io, _ = outputs(ideal)
    rot = _alignment(io, target)
    out, leak = outputs(p)
    fid = [0.5 * (1.0 + (rot @ out[lab]) @ target[lab]) for lab in labels]
    f_avg = float(np.mean(fid))
    return {"F_avg": f_avg, "F_pro": 1.5 * f_avg - 0.5, "error": 1.5 * (1.0 - f_avg),
            "leakage": leak}
