"""Explicit room-temperature NV optical cycle with charge states, and the exact averaged channel
it imposes on any set of nuclear spins (Phase III, Part A3).

**Electronic levels** (a classical Markov chain; the optical cycle destroys electron
coherence):

| index | level | electron-spin projection seen by the nuclei |
|---|---|---|
| 0, 1, 2 | NV- ground, mS = 0, -1, +1 | 0, -1, +1 along the NV axis z |
| 3, 4, 5 | NV- excited, mS = 0, -1, +1 | 0, -chi_es, +chi_es along z |
| 6 | NV- singlet (lumped metastable) | 0 |
| 7, 8 | NV0 ground, m = +1/2, -1/2 | +-chi_0 / 2 along the field |
| 9 | NV0 excited (lumped) | 0 |

**Rates:**
- **NV- cycle:** Robledo et al., NJP 13, 025013 (2011), at 300 K: excited lifetimes 13.7 /
  7.3 ns, ISC 0.14 / 0.55, singlet 176 ns, singlet branching 1.15 : 1 to mS = 0 : +-1 (split
  equally between +1 and -1).
- **Charge cycle:** two-photon ionisation from the NV- excited states and recombination from
  the NV0 excited state. Each is a second photon, so its rate is ``sigma_ion`` (``sigma_rec``)
  times the excitation rate. These are NOT in the evidence base:
  - ``sigma_rec`` is fixed by the measured steady-state NV- fraction (0.753, Hopper 2020)
    given ``sigma_ion``;
  - ``sigma_ion`` is calibrated to Maurer 2012 (scripts/phase3_optics_validation.py).
- **NV0:**
  - excitation at ``eta_0`` times the NV- rate (assumption 1);
  - excited lifetime 20 ns (assumption, typical NV0 value);
  - ground-state spin flips at ``k_flip0`` (unmeasured; bracketed in the validation);
  - recombination lands in the NV- ground triplet with equal weights (assumption).

**Nuclei.** In level l a nucleus k sees H_l = -gamma_k B (b . I_k) + m_l (A_k . I_k), with A_k the
hyperfine row coupling the electron spin projection to I_k (the S_z row for NV-, the field row
for NV0), plus nucleus-nucleus dipolar terms. The excited-state and NV0 couplings of distant
13C are not measured; they are scaled by ``chi_es`` and ``chi_0`` (default 1, a point-dipole
assumption) and bracketed.

**Exact averaged channel.** With the electron classical, the level-resolved nuclear states rho_l
obey the hybrid master equation

    d rho_l / dt = -i 2 pi [H_l, rho_l] + sum_l' Q[l', l] rho_l' - (sum_l'' Q[l, l'']) rho_l,

a linear system of size L d^2 (L = 10, d = 2^n). Its propagator is exact within the rate model:
no Gaussian or fixed-variance assumption. MW pi pulses are instantaneous permutations of the
ground levels. A nuclear-state-selective readout pulse is modelled per readout branch, as the
readout nucleus is projected (the "flip" and "no flip" branches).

**Units:** Hz for couplings and frequencies, s for times, T for fields.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

from alphaqchip.spin.registers import GAMMA_N, point_dipole_tensor

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]

TWO_PI = 2.0 * math.pi
LEVELS = ("g0", "g-1", "g+1", "e0", "e-1", "e+1", "S", "N0+", "N0-", "N0e")
L = len(LEVELS)
G0, GM, GP, E0, EM, EP, SING, NP, NM, NE = range(L)

# Robledo et al. 2011 (300 K)
TAU_ES0, TAU_ES1 = 13.7e-9, 7.3e-9
P_ISC0, P_ISC1 = 0.14, 0.55
TAU_SINGLET_300K = 371e-9 * (1.0 - math.exp(-16.6e-3 / (8.617333e-5 * 300.0)))
SINGLET_RATIO = 1.15
NV_MINUS_STEADY = 0.753  # Hopper et al., PRA 13, 024016 (2020): nv.charge.nv_minus.steady


@dataclass(frozen=True)
class ChargeCycle:
    """Rate parameters of the optical cycle. ``excitation`` (1/s per ground level) is set by the
    laser power; the other numbers are material constants or labelled assumptions."""

    excitation: float = 50e6
    tau_es0: float = TAU_ES0
    tau_es1: float = TAU_ES1
    p_isc0: float = P_ISC0
    p_isc1: float = P_ISC1
    tau_singlet: float = TAU_SINGLET_300K
    singlet_ratio: float = SINGLET_RATIO
    sigma_ion: float = 2e-3  # ionisation rate / excitation rate, from NV- excited (calibrated)
    sigma_rec: float | None = None  # None: from the NV- steady-state fraction
    eta_0: float = 1.0  # NV0 excitation / NV- excitation (assumption)
    tau_nv0e: float = 20e-9  # NV0 excited-state lifetime (assumption)
    k_flip0: float = 1e7  # NV0 ground-state spin flips (1/s, unmeasured)
    chi_es: float = 1.0  # excited-state hyperfine / ground-state hyperfine (assumption)
    chi_0: float = 1.0  # NV0 hyperfine per unit spin / NV- (assumption)
    nv_minus_steady: float = NV_MINUS_STEADY
    t1: float = 5.36e-3  # ground-state T1 = 1/(3 Omega) (Cambria 2023 fit at 300 K)
    gamma_over_omega: float = 2.0  # double-quantum / single-quantum relaxation (measured ~2)

    def rec(self) -> float:
        """Recombination ratio giving the target NV- steady state (solved once, monotone)."""
        if self.sigma_rec is not None:
            return self.sigma_rec
        lo, hi = 1e-8, 10.0
        for _ in range(80):
            mid = math.sqrt(lo * hi)
            frac = nv_minus_fraction(replace(self, sigma_rec=mid))
            if frac < self.nv_minus_steady:
                lo = mid
            else:
                hi = mid
        return math.sqrt(lo * hi)


def rate_matrix(cyc: ChargeCycle, laser: bool = True) -> FloatArray:
    """Q[i, j]: rate i -> j (1/s). ``laser=False`` gives the dark cycle (no excitation,
    ionisation or recombination)."""
    q = np.zeros((L, L))
    k = cyc.excitation if laser else 0.0
    rec = cyc.sigma_rec if cyc.sigma_rec is not None else (cyc.rec() if laser else 0.0)
    for g, e in ((G0, E0), (GM, EM), (GP, EP)):
        q[g, e] = k
    q[E0, G0] = (1 - cyc.p_isc0) / cyc.tau_es0
    q[E0, SING] = cyc.p_isc0 / cyc.tau_es0
    for g, e in ((GM, EM), (GP, EP)):
        q[e, g] = (1 - cyc.p_isc1) / cyc.tau_es1
        q[e, SING] = cyc.p_isc1 / cyc.tau_es1
    f0 = cyc.singlet_ratio / (1 + cyc.singlet_ratio)
    q[SING, G0] = f0 / cyc.tau_singlet
    q[SING, GM] = q[SING, GP] = 0.5 * (1 - f0) / cyc.tau_singlet
    if laser:
        for e in (E0, EM, EP):  # ionisation: a second photon on the excited state
            q[e, NP] += 0.5 * cyc.sigma_ion * k
            q[e, NM] += 0.5 * cyc.sigma_ion * k
        for g0 in (NP, NM):
            q[g0, NE] = cyc.eta_0 * k
        for g in (G0, GM, GP):  # recombination from NV0 excited into the NV- ground triplet
            q[NE, g] = rec * k / 3.0
    q[NE, NP] = q[NE, NM] = 0.5 / cyc.tau_nv0e
    q[NP, NM] = q[NM, NP] = cyc.k_flip0
    if cyc.t1 > 0:  # ground-state spin-lattice relaxation (dark and illuminated)
        om = 1.0 / (3.0 * cyc.t1)
        for a, b in ((G0, GM), (G0, GP)):
            q[a, b] += om
            q[b, a] += om
        q[GM, GP] += cyc.gamma_over_omega * om
        q[GP, GM] += cyc.gamma_over_omega * om
    return q


def steady_state(q: FloatArray) -> FloatArray:
    g = q.T - np.diag(q.sum(axis=1))
    w, v = np.linalg.eig(g)
    i = int(np.argmin(np.abs(w)))
    p = np.real(v[:, i])
    return np.asarray(p / p.sum())


def nv_minus_fraction(cyc: ChargeCycle) -> float:
    p = steady_state(rate_matrix(cyc, laser=True))
    return float(p[:SING + 1].sum())


def radiative_rates(cyc: ChargeCycle) -> FloatArray:
    """Photon emission rate (1/s) from each level (NV- and NV0 radiative decays)."""
    r = np.zeros(L)
    r[E0] = (1 - cyc.p_isc0) / cyc.tau_es0
    r[EM] = r[EP] = (1 - cyc.p_isc1) / cyc.tau_es1
    r[NE] = 1.0 / cyc.tau_nv0e
    return r


# ------------------------------------------------------------------- nuclear Hamiltonians
@dataclass(frozen=True)
class Nucleus:
    """A nuclear spin I = 1/2 at ``position_nm`` from the electron (NV frame, z = NV axis) with
    its full electron-nuclear tensor (Hz). ``tensor`` defaults to the point dipole."""

    position_nm: tuple[float, float, float]
    isotope: str = "13C"
    tensor: tuple[tuple[float, ...], ...] | None = None

    def a(self) -> FloatArray:
        if self.tensor is not None:
            return np.asarray(self.tensor, dtype=float)
        return np.asarray(point_dipole_tensor(self.position_nm, 2.003, GAMMA_N[self.isotope]))

    @property
    def a_par(self) -> float:
        return float(self.a()[2, 2])

    @property
    def a_perp(self) -> float:
        t = self.a()
        return float(math.hypot(t[2, 0], t[2, 1]))


@dataclass(frozen=True)
class Field:
    """Static field: magnitude (T), polar tilt from the NV axis and azimuth (rad)."""

    tesla: float
    tilt: float = 0.0
    azimuth: float = 0.0

    def unit(self) -> FloatArray:
        return np.array([math.sin(self.tilt) * math.cos(self.azimuth),
                         math.sin(self.tilt) * math.sin(self.azimuth), math.cos(self.tilt)])


_SX = np.array([[0, 0.5], [0.5, 0]], dtype=complex)
_SY = np.array([[0, -0.5j], [0.5j, 0]], dtype=complex)
_SZ = np.array([[0.5, 0], [0, -0.5]], dtype=complex)


def _embed(op: ComplexArray, k: int, n: int) -> ComplexArray:
    out = np.array([[1.0 + 0j]])
    for j in range(n):
        out = np.kron(out, op if j == k else np.eye(2))
    return out


def spin_ops(n: int) -> list[tuple[ComplexArray, ComplexArray, ComplexArray]]:
    return [(_embed(_SX, k, n), _embed(_SY, k, n), _embed(_SZ, k, n)) for k in range(n)]


def nuclear_nuclear(nuclei: Sequence[Nucleus]) -> ComplexArray:
    """Full secular-free dipolar coupling between all nuclear pairs (Hz)."""
    n = len(nuclei)
    ops = spin_ops(n)
    d = 2**n
    h = np.zeros((d, d), dtype=complex)
    mu0_4pi, hbar = 1e-7, 1.054571817e-34
    for a in range(n):
        for b in range(a + 1, n):
            r = (np.asarray(nuclei[a].position_nm) - np.asarray(nuclei[b].position_nm)) * 1e-9
            dist = float(np.linalg.norm(r))
            u = r / dist
            ga = TWO_PI * GAMMA_N[nuclei[a].isotope]
            gb = TWO_PI * GAMMA_N[nuclei[b].isotope]
            j_hz = mu0_4pi * ga * gb * hbar / dist**3 / TWO_PI
            ia, ib = ops[a], ops[b]
            dot = sum(ia[i] @ ib[i] for i in range(3))
            ua = sum(u[i] * ia[i] for i in range(3))
            ub = sum(u[i] * ib[i] for i in range(3))
            h += j_hz * (dot - 3.0 * ua @ ub)
    return h


def level_hamiltonians(nuclei: Sequence[Nucleus], fld: Field, cyc: ChargeCycle,
                       include_nn: bool = True) -> list[ComplexArray]:
    """H_l (Hz) for every electronic level."""
    n = len(nuclei)
    ops = spin_ops(n)
    b = fld.unit()
    d = 2**n
    zeeman = np.zeros((d, d), dtype=complex)
    hz_row = np.zeros((d, d), dtype=complex)  # sum_k A_k(z row) . I_k
    hb_row = np.zeros((d, d), dtype=complex)  # sum_k (b . A_k) . I_k (NV0, quantised along b)
    for k, nuc in enumerate(nuclei):
        g = GAMMA_N[nuc.isotope] * fld.tesla
        zeeman -= g * sum(b[i] * ops[k][i] for i in range(3))
        a = nuc.a()
        hz_row += sum(a[2, i] * ops[k][i] for i in range(3))
        row_b = b @ a
        hb_row += sum(row_b[i] * ops[k][i] for i in range(3))
    hnn = nuclear_nuclear(nuclei) if (include_nn and n > 1) else np.zeros((d, d), dtype=complex)
    m = [0.0, -1.0, +1.0, 0.0, -cyc.chi_es, +cyc.chi_es, 0.0]
    raw = [zeeman + hnn + mi * hz_row for mi in m]
    raw += [zeeman + hnn + 0.5 * cyc.chi_0 * hb_row, zeeman + hnn - 0.5 * cyc.chi_0 * hb_row,
            zeeman + hnn]
    return [np.asarray(h, dtype=np.complex128) for h in raw]


# ----------------------------------------------------------------------- hybrid generator
def hybrid_generator(q: FloatArray, hs: Sequence[ComplexArray]) -> ComplexArray:
    """Generator on the stacked level-resolved nuclear states (row-major vec of rho_l)."""
    d = hs[0].shape[0]
    d2 = d * d
    eye = np.eye(d)
    g = np.zeros((L * d2, L * d2), dtype=complex)
    out = q.sum(axis=1)
    for lv in range(L):
        h = TWO_PI * hs[lv]
        blk = -1j * (np.kron(h, eye) - np.kron(eye, h.T))
        g[lv * d2:(lv + 1) * d2, lv * d2:(lv + 1) * d2] = blk - out[lv] * np.eye(d2)
        for src in range(L):
            if q[src, lv] != 0.0:
                g[lv * d2:(lv + 1) * d2, src * d2:(src + 1) * d2] += q[src, lv] * np.eye(d2)
    return g


def permutation(pairs: Sequence[tuple[int, int]], d: int) -> FloatArray:
    """Instantaneous level permutation (a MW pi pulse) on the stacked state."""
    perm = list(range(L))
    for a, b in pairs:
        perm[a], perm[b] = perm[b], perm[a]
    p = np.zeros((L, L))
    for src, dst in enumerate(perm):
        p[dst, src] = 1.0
    return np.asarray(np.kron(p, np.eye(d * d)), dtype=np.float64)


@dataclass
class ReadoutBlock:
    """One repetitive readout: ``repetitions`` x [conditional MW pi (if ``flips``), laser
    ``t_laser``, dark ``t_wait``]."""

    repetitions: int = 200
    t_laser: float = 0.3e-6
    t_wait: float = 1.0e-6
    t_mw: float = 0.0  # MW pulse duration counted as dark time (s)
    flips: bool = True


def block_propagator(cyc: ChargeCycle, hs: Sequence[ComplexArray], blk: ReadoutBlock
                     ) -> ComplexArray:
    d = hs[0].shape[0]
    g_on = hybrid_generator(rate_matrix(cyc, laser=True), hs)
    g_off = hybrid_generator(rate_matrix(cyc, laser=False), hs)
    # one repetition: pi pulse (if the branch flips), the pulse's dark time, laser, dark wait
    one = expm(g_off * blk.t_wait) @ expm(g_on * blk.t_laser) @ expm(g_off * blk.t_mw)
    if blk.flips:
        one = one @ permutation([(G0, GM)], d)
    return np.asarray(np.linalg.matrix_power(one, blk.repetitions))


def continuous_propagator(cyc: ChargeCycle, hs: Sequence[ComplexArray], t: float,
                          laser: bool) -> ComplexArray:
    return np.asarray(expm(hybrid_generator(rate_matrix(cyc, laser=laser), hs) * t))


def stack(rho: ComplexArray, level_probs: Sequence[float]) -> ComplexArray:
    return np.concatenate([p * rho.reshape(-1) for p in level_probs])


def unstack(v: ComplexArray, d: int) -> ComplexArray:
    """Average over levels: the nuclear state."""
    return np.asarray(v.reshape(L, d, d).sum(axis=0))


def nuclear_channel(prop: ComplexArray, d: int, start: Sequence[float]) -> ComplexArray:
    """Superoperator (d^2 x d^2, row-major vec) of the level-averaged nuclear channel for an
    electron starting in the level distribution ``start``."""
    out = np.zeros((d * d, d * d), dtype=complex)
    for j in range(d * d):
        e = np.zeros(d * d, dtype=complex)
        e[j] = 1.0
        out[:, j] = unstack(prop @ stack(e.reshape(d, d), start), d).reshape(-1)
    return out


def apply(chan: ComplexArray, rho: ComplexArray) -> ComplexArray:
    d = rho.shape[0]
    return np.asarray((chan @ rho.reshape(-1)).reshape(d, d))


# ------------------------------------------------------------------------- figures of merit
def single_metrics(chan: ComplexArray) -> dict[str, float]:
    """One nucleus: coherence |2 rho_01| from |+> (the deterministic phase removed) and the
    population change from |0> (depolarisation)."""
    plus = np.full((2, 2), 0.5, dtype=np.complex128)
    r = apply(chan, plus)
    up = np.array([[1, 0], [0, 0]], dtype=np.complex128)
    r0 = apply(chan, up)
    return {"coherence": float(2 * abs(r[0, 1])), "flip": float(np.real(r0[1, 1])),
            "phase_rad": float(np.angle(r[0, 1]))}


def pair_metrics(chan: ComplexArray) -> dict[str, float]:
    """Protected pair {|01>, |10>}: logical coherence from |0_L> + |1_L> (deterministic phase
    removed), leakage out of the subspace, logical bit flip."""
    d = 4
    i01, i10 = 1, 2
    plus = np.zeros((d, d), dtype=complex)
    for a in (i01, i10):
        for b in (i01, i10):
            plus[a, b] = 0.5
    r = apply(chan, plus)
    z = np.zeros((d, d), dtype=complex)
    z[i01, i01] = 1.0
    rz = apply(chan, z)
    return {"coherence": float(2 * abs(r[i01, i10])),
            "leakage": float(np.real(r[0, 0] + r[3, 3])),
            "logical_flip": float(np.real(rz[i10, i10])),
            "phase_rad": float(np.angle(r[i01, i10]))}


def ground_start(p0: float = 1.0) -> list[float]:
    s = [0.0] * L
    s[G0] = p0
    s[GM] = 1.0 - p0
    return s


@dataclass
class MemoryResult:
    label: str
    blocks: int
    metrics: dict[str, float] = field(default_factory=dict)


def readout_memory(nuclei: Sequence[Nucleus], fld: Field, cyc: ChargeCycle, blk: ReadoutBlock,
                   n_blocks: int, include_nn: bool = True) -> dict[str, Any]:
    """Nuclear memory after ``n_blocks`` readout blocks (both readout branches averaged with
    equal weight; the electron starts each block in mS = 0)."""
    hs = level_hamiltonians(nuclei, fld, cyc, include_nn)
    d = 2 ** len(nuclei)
    res: dict[str, Any] = {}
    for flips in (True, False):
        prop = block_propagator(cyc, hs, replace(blk, flips=flips))
        total = nuclear_channel(np.linalg.matrix_power(prop, n_blocks), d, ground_start())
        res["flip" if flips else "no_flip"] = (single_metrics(total) if d == 2
                                               else pair_metrics(total) if d == 4 else {})
    return res


# ------------------------------------------------------------ independent trajectory check
def trajectory_average(nuclei: Sequence[Nucleus], fld: Field, cyc: ChargeCycle,
                       blk: ReadoutBlock, rho0: ComplexArray, trajectories: int = 2000,
                       seed: int = 0) -> ComplexArray:
    """Average nuclear state after one readout block by explicit Gillespie trajectories of the
    electronic levels, with exact nuclear propagation between jumps. Independent of
    :func:`hybrid_generator` (used only to validate it): same physics, different method."""
    hs = level_hamiltonians(nuclei, fld, cyc)
    eig = [np.linalg.eigh(TWO_PI * h) for h in hs]
    q_on, q_off = rate_matrix(cyc, laser=True), rate_matrix(cyc, laser=False)
    rng = np.random.default_rng(seed)
    d = rho0.shape[0]
    acc = np.zeros((d, d), dtype=complex)

    def evolve(u: ComplexArray, level: int, dt: float) -> ComplexArray:
        w, v = eig[level]
        return np.asarray(v @ np.diag(np.exp(-1j * w * dt)) @ v.conj().T @ u)

    def run(u: ComplexArray, level: int, q: FloatArray, dur: float) -> tuple[ComplexArray, int]:
        out = q.sum(axis=1)
        t = 0.0
        while True:
            rate = out[level]
            dwell = rng.exponential(1.0 / rate) if rate > 0 else math.inf
            step = min(dwell, dur - t)
            u = evolve(u, level, step)
            t += step
            if t >= dur:
                return u, level
            level = int(rng.choice(L, p=q[level] / rate))

    for _ in range(trajectories):
        u = np.eye(d, dtype=complex)
        level = G0
        for _r in range(blk.repetitions):
            if blk.flips:
                level = {G0: GM, GM: G0}.get(level, level)
            u, level = run(u, level, q_off, blk.t_mw)
            u, level = run(u, level, q_on, blk.t_laser)
            u, level = run(u, level, q_off, blk.t_wait)
        acc += u @ rho0 @ u.conj().T
    return np.asarray(acc / trajectories, dtype=np.complex128)
