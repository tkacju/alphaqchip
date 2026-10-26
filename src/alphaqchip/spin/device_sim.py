"""Exact small-system spin dynamics of the N@C60 cell operations (deep simulation).

The strict evaluation (:mod:`alphaqchip.strict`) abstracts every spin as a two-level
qubit whose gate errors come from T1 and T2 alone. This module keeps the spins' full
multiplicity (the N@C60 electron S = 3/2, an S = 1 partner) and propagates them exactly
under their spin Hamiltonian, in one frame rotating at the drive frequency nu_d for
every electron spin::

    H/h = sum_k [delta_k Sz_k + D_k (Sz_k^2 - S_k (S_k + 1) / 3)]
        + sum_{k<l} J_kl [Sz_k Sz_l - (S+_k S-_l + S-_k S+_l) / 4]
        + sum_k c_k [e_x(t) Sx_k + e_y(t) Sy_k]

- ``delta_k = nu_k - nu_d`` is each spin's offset: Zeeman, field gradient, and the
  hyperfine shift A m_I of a 15N in a known state (the secular hyperfine A Sz Iz
  conserves m_I, so each nuclear state is a separate offset).
- ``D_k`` is an axial zero-field splitting along the field.
- ``J_kl`` is the secular dipolar coupling with its flip-flop part. It is exact for the
  cell geometries, where the field is along or perpendicular to every pair axis, so the
  pseudo-secular S+-Sz terms vanish.
- The microwave field is global. It drives every electron spin with
  ``c_k = g_k / 2 ~ 1``.

Dropped terms:
- counter-rotating and double-quantum terms, which oscillate at >= nu_d (~10 GHz) and
  change the errors by ~(J / nu_d)^2 < 1e-6;
- the second-order hyperfine shifts of the N@C60 lines, A^2 / 2 nu_d ~ 25 kHz.

Gates are scored in a two-level *encoding* of each spin, i.e. two of its levels, after
free (virtual) Z corrections:
- the average gate fidelity of the operation projected on the encoded subspace, which
  includes leakage (Pedersen, Moller and Molmer, Phys. Lett. A 367, 47 (2007));
- the leakage itself (Wood and Gambetta, Phys. Rev. A 97, 032306 (2018)).

:func:`nc60_collapse_operators` is a Lindblad model of the S = 3/2 relaxation that
reproduces the measured ratios T2(inner) = (2/3) T1 and T2(outer) = (2/3) T2(inner)
(Morton et al., J. Chem. Phys. 124, 014508 (2006)).
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from itertools import product

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm
from scipy.optimize import minimize

from alphaqchip.spin.hamiltonian import spin_operators

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]
TWO_PI = 2.0 * math.pi

#: Two levels (m_upper, m_lower) of one spin; |0> = m_upper, |1> = m_lower, Delta m = 1.
Encoding = tuple[float, float]
INNER: Encoding = (0.5, -0.5)  # N@C60, central transition
OUTER: Encoding = (1.5, 0.5)  # N@C60, an outer transition
PARTNER_S1: Encoding = (0.0, -1.0)  # S = 1 partner, its lower transition in a field along D


# ------------------------------------------------------------------ operators
def level_index(spin: float, m: float) -> int:
    """Index of level m in the basis m = S, S-1, ..., -S."""
    k = round(spin - m)
    if not 0 <= k <= round(2 * spin) or abs(spin - m - k) > 1e-9:
        raise ValueError(f"no level m = {m} for spin {spin}")
    return k


def transition_element(spin: float, m_lower: float) -> float:
    """<m+1|S+|m> = sqrt(S(S+1) - m(m+1)): the Rabi factor of the m -> m+1 transition."""
    return math.sqrt(spin * (spin + 1.0) - m_lower * (m_lower + 1.0))


def embed(op: ComplexArray, k: int, dims: Sequence[int]) -> ComplexArray:
    out = np.ones((1, 1), dtype=complex)
    for i, d in enumerate(dims):
        out = np.kron(out, op if i == k else np.eye(d, dtype=complex))
    return out


@dataclass(frozen=True)
class Site:
    """One electron spin of a cluster, in the frame rotating at the drive frequency."""

    spin: float
    offset_hz: float = 0.0  # nu_k - nu_d
    zfs_hz: float = 0.0  # axial D along the field
    drive: float = 1.0  # c_k = g_k / 2


@dataclass(frozen=True)
class Cluster:
    """Electron spins with secular dipolar couplings (k, l, J_kl in Hz)."""

    sites: tuple[Site, ...]
    couplings: tuple[tuple[int, int, float], ...] = ()
    flip_flop: bool = True

    @property
    def dims(self) -> list[int]:
        return [round(2 * s.spin + 1) for s in self.sites]

    @property
    def dim(self) -> int:
        return int(np.prod(self.dims))

    def ops(self, k: int) -> tuple[ComplexArray, ComplexArray, ComplexArray]:
        sx, sy, sz = spin_operators(self.sites[k].spin)
        d = self.dims
        return embed(sx, k, d), embed(sy, k, d), embed(sz, k, d)

    def static(self) -> ComplexArray:
        h = np.zeros((self.dim, self.dim), dtype=complex)
        for k, s in enumerate(self.sites):
            _, _, sz = self.ops(k)
            h += s.offset_hz * sz
            if s.zfs_hz:
                h += s.zfs_hz * (sz @ sz - s.spin * (s.spin + 1.0) / 3.0 * np.eye(self.dim))
        for k, k2, j in self.couplings:
            xk, yk, zk = self.ops(k)
            x2, y2, z2 = self.ops(k2)
            h += j * (zk @ z2)
            if self.flip_flop:  # -(S+S- + S-S+)/4 = -(SxSx + SySy)/2
                h -= 0.5 * j * (xk @ x2 + yk @ y2)
        return h

    def drive_ops(self) -> tuple[ComplexArray, ComplexArray]:
        dx = np.zeros((self.dim, self.dim), dtype=complex)
        dy = np.zeros_like(dx)
        for k, s in enumerate(self.sites):
            sx, sy, _ = self.ops(k)
            dx += s.drive * sx
            dy += s.drive * sy
        return dx, dy

    def encoded_basis(self, encodings: Sequence[Encoding]) -> ComplexArray:
        """Columns |b_1 ... b_n> of the encoded subspace (b = 0: m_upper), first site most
        significant."""
        if len(encodings) != len(self.sites):
            raise ValueError("one encoding per site")
        cols = []
        for bits in product((0, 1), repeat=len(self.sites)):
            v = np.ones(1, dtype=complex)
            for s, enc, b in zip(self.sites, encodings, bits, strict=True):
                e = np.zeros(round(2 * s.spin + 1), dtype=complex)
                e[level_index(s.spin, enc[b])] = 1.0
                v = np.kron(v, e)
            cols.append(v)
        return np.array(cols).T


# ------------------------------------------------------------------ propagation
def free_evolution(h: ComplexArray, t: float) -> ComplexArray:
    """exp(-i 2 pi H t) for a static H/h in Hz."""
    w, v = np.linalg.eigh(h)
    return np.asarray((v * np.exp(-1j * TWO_PI * w * t)) @ v.conj().T)


def propagator(
    h0: ComplexArray,
    dx: ComplexArray,
    dy: ComplexArray,
    ex: FloatArray,
    ey: FloatArray,
    dt: float,
    chunk: int = 256,
) -> ComplexArray:
    """U for H(t) = h0 + e_x(t) dx + e_y(t) dy (Hz), piecewise constant on steps dt (s)."""
    u = np.eye(h0.shape[0], dtype=complex)
    for start in range(0, len(ex), chunk):
        a = np.asarray(ex[start : start + chunk])[:, None, None]
        b = np.asarray(ey[start : start + chunk])[:, None, None]
        w, v = np.linalg.eigh(h0[None] + a * dx[None] + b * dy[None])
        steps = np.einsum("kij,kj,klj->kil", v, np.exp(-1j * TWO_PI * dt * w), v.conj())
        for step in steps:
            u = step @ u
    return u


def envelope(shape: str, duration: float, dt: float) -> tuple[FloatArray, float]:
    """Pulse envelope g(t) at step midpoints (peak 1) and the exact step used."""
    n = max(1, round(duration / dt))
    step = duration / n
    t = (np.arange(n) + 0.5) * step
    if shape == "square":
        g = np.ones(n)
    elif shape == "gaussian":  # sigma = T/4, shifted to start and end at zero
        sigma = duration / 4.0
        edge = math.exp(-((duration / 2.0) ** 2) / (2.0 * sigma**2))
        g = (np.exp(-((t - duration / 2.0) ** 2) / (2.0 * sigma**2)) - edge) / (1.0 - edge)
    elif shape == "hann":
        g = 0.5 * (1.0 - np.cos(TWO_PI * t / duration))
    else:
        raise ValueError(f"unknown pulse shape {shape!r}")
    return np.asarray(g, dtype=float), step


@dataclass(frozen=True)
class Pulse:
    """A microwave pulse that rotates one transition of one site by ``theta``.

    The amplitude is set by the target transition's Rabi factor <m+1|S+|m> and the
    site's drive factor c_k. ``phase`` is the rotation axis in the xy plane
    (0: x, pi/2: y). ``drag`` adds the quadrature drag * d(envelope)/dt (s), and
    ``carrier_hz`` offsets the carrier from the frame (a phase ramp).
    """

    target: int
    m_lower: float
    theta: float
    phase: float
    duration: float
    shape: str = "gaussian"
    drag: float = 0.0
    carrier_hz: float = 0.0
    carriers: tuple[float, ...] | None = None  # several tones, each at full amplitude

    def amplitudes(self, cluster: Cluster, dt: float) -> tuple[FloatArray, FloatArray, float]:
        site = cluster.sites[self.target]
        g, step = envelope(self.shape, self.duration, dt)
        factor = transition_element(site.spin, self.m_lower) * site.drive
        omega = self.theta / (TWO_PI * factor * float(np.sum(g)) * step)
        amp = omega * g
        quad = self.drag * np.gradient(amp, step) if self.drag else np.zeros_like(amp)
        t = (np.arange(len(g)) + 0.5) * step
        tones = self.carriers if self.carriers is not None else (self.carrier_hz,)
        ramp = sum(np.exp(1j * TWO_PI * c * t) for c in tones)
        cplx = (amp + 1j * quad) * np.exp(1j * self.phase) * ramp
        return np.real(cplx), np.imag(cplx), step


@dataclass(frozen=True)
class Free:
    duration: float


@dataclass(frozen=True)
class Ideal:
    """An instantaneous, perfect unitary: on one site's levels, or (target None) on the
    whole cluster."""

    unitary: ComplexArray = field(compare=False)
    target: int | None = None


Segment = Pulse | Free | Ideal


def run(cluster: Cluster, segments: Sequence[Segment], dt: float = 0.25e-9) -> ComplexArray:
    """Propagator of a sequence of pulses, free evolutions and ideal operations."""
    h0 = cluster.static()
    dx, dy = cluster.drive_ops()
    u = np.eye(cluster.dim, dtype=complex)
    for seg in segments:
        if isinstance(seg, Free):
            u = free_evolution(h0, seg.duration) @ u
        elif isinstance(seg, Pulse):
            ex, ey, step = seg.amplitudes(cluster, dt)
            u = propagator(h0, dx, dy, ex, ey, step) @ u
        else:
            u = _ideal(seg, cluster) @ u
    return u


def _ideal(seg: Ideal, cluster: Cluster) -> ComplexArray:
    if seg.target is None:
        return np.asarray(seg.unitary, dtype=complex)
    return embed(seg.unitary, seg.target, cluster.dims)


# ------------------------------------------------------------------ metrics
def rotation(theta: float, phase: float) -> ComplexArray:
    """exp(-i theta/2 (cos phase X + sin phase Y)) on one encoded qubit."""
    c, s = math.cos(theta / 2.0), math.sin(theta / 2.0)
    return np.array(
        [[c, -1j * s * np.exp(-1j * phase)], [-1j * s * np.exp(1j * phase), c]], dtype=complex
    )


CZ = np.diag([1.0, 1.0, 1.0, -1.0]).astype(complex)
CNOT_10 = np.array(  # control = second qubit, target = first
    [[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0]], dtype=complex
)
SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)


def average_gate_fidelity(m: ComplexArray, target: ComplexArray) -> float:
    """Average gate fidelity of the projected (possibly non-unitary) operation m."""
    d = target.shape[0]
    tr = np.trace(target.conj().T @ m)
    return float((np.real(np.trace(m.conj().T @ m)) + abs(tr) ** 2) / (d * (d + 1)))


def leakage(m: ComplexArray) -> float:
    """Average leakage out of the encoded subspace: 1 - tr(m^dagger m) / d."""
    return float(1.0 - np.real(np.trace(m.conj().T @ m)) / m.shape[0])


def _z_phases(params: FloatArray, n: int) -> tuple[ComplexArray, ComplexArray]:
    pre, post = params[:n], params[n:]
    d = 2**n
    a = np.zeros(d)
    b = np.zeros(d)
    for idx in range(d):
        bits = [(idx >> (n - 1 - q)) & 1 for q in range(n)]
        a[idx] = sum(p * bit for p, bit in zip(post, bits, strict=True))
        b[idx] = sum(p * bit for p, bit in zip(pre, bits, strict=True))
    return np.exp(1j * a), np.exp(1j * b)


def virtual_z(m: ComplexArray, target: ComplexArray) -> FloatArray:
    """Pre and post Z phases (one each per qubit) that maximise |tr(target^dag Z m Z)|."""
    n = round(math.log2(target.shape[0]))
    weights = target.conj() * m  # element (i, j): T*_ij m_ij

    def cost(p: FloatArray) -> float:
        post, pre = _z_phases(p, n)
        return -float(abs(np.sum(weights * post[:, None] * pre[None, :])))

    best: FloatArray | None = None
    best_val = math.inf
    for start in (np.zeros(2 * n), np.full(2 * n, math.pi / 2), np.full(2 * n, -math.pi / 2)):
        res = minimize(cost, start, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-14})
        if res.fun < best_val:
            best_val, best = float(res.fun), np.asarray(res.x)
    assert best is not None
    return best


def apply_virtual_z(m: ComplexArray, params: FloatArray) -> ComplexArray:
    n = round(math.log2(m.shape[0]))
    post, pre = _z_phases(params, n)
    return np.asarray(post[:, None] * m * pre[None, :])


@dataclass(frozen=True)
class GateScore:
    infidelity: float  # 1 - average gate fidelity (includes leakage)
    leakage: float
    z_params: tuple[float, ...]


def score(
    u: ComplexArray,
    basis: ComplexArray,
    target: ComplexArray,
    z_params: Sequence[float] | None = None,
) -> GateScore:
    """Score a propagator on the encoded subspace; virtual Z optimised unless given."""
    m = basis.conj().T @ u @ basis
    params = virtual_z(m, target) if z_params is None else np.asarray(z_params, dtype=float)
    mc = apply_virtual_z(m, params)
    return GateScore(
        infidelity=1.0 - average_gate_fidelity(mc, target),
        leakage=leakage(m),
        z_params=tuple(float(x) for x in params),
    )


# ------------------------------------------------------------------ open systems
def liouvillian(h: ComplexArray, c_ops: Sequence[ComplexArray]) -> ComplexArray:
    """Generator of d vec(rho)/dt (column stacking) for H/h in Hz and rates in 1/s."""
    n = h.shape[0]
    eye = np.eye(n, dtype=complex)
    lv = -1j * TWO_PI * (np.kron(eye, h) - np.kron(h.T, eye))
    for c in c_ops:
        cd_c = c.conj().T @ c
        lv += np.kron(c.conj(), c) - 0.5 * np.kron(eye, cd_c) - 0.5 * np.kron(cd_c.T, eye)
    return np.asarray(lv)


def run_open(
    cluster: Cluster,
    segments: Sequence[Segment],
    c_ops: Sequence[ComplexArray],
    dt: float = 0.25e-9,
) -> ComplexArray:
    """Superoperator (column stacking) of a sequence with Lindblad decoherence."""
    h0 = cluster.static()
    dx, dy = cluster.drive_ops()
    n = cluster.dim
    sup = np.eye(n * n, dtype=complex)
    for seg in segments:
        if isinstance(seg, Free):
            sup = expm(liouvillian(h0, c_ops) * seg.duration) @ sup
        elif isinstance(seg, Pulse):
            ex, ey, step = seg.amplitudes(cluster, dt)
            for a, b in zip(ex, ey, strict=True):
                sup = expm(liouvillian(h0 + a * dx + b * dy, c_ops) * step) @ sup
        else:
            u = _ideal(seg, cluster)
            sup = np.kron(u.conj(), u) @ sup
    return sup


def channel_score(
    sup: ComplexArray, basis: ComplexArray, target: ComplexArray, z_params: Sequence[float]
) -> GateScore:
    """Average gate fidelity (Wood-Gambetta, with leakage) of a superoperator on the
    encoded subspace, after the given virtual Z corrections."""
    n = basis.shape[0]
    d = basis.shape[1]
    post, pre = _z_phases(np.asarray(z_params, dtype=float), round(math.log2(d)))
    f_e = 0.0 + 0.0j
    kept = 0.0
    for i in range(d):
        for j in range(d):
            rho = np.outer(basis[:, i] * pre[i], basis[:, j].conj() * pre[j].conj())
            out = (sup @ rho.reshape(-1, order="F")).reshape(n, n, order="F")
            sub = basis.conj().T @ out @ basis
            sub = post[:, None] * sub * post.conj()[None, :]
            f_e += (target.conj().T @ sub @ target)[i, j]
            if i == j:
                kept += float(np.real(np.trace(sub)))
    leak = 1.0 - kept / d
    fe = float(np.real(f_e)) / d**2
    f_avg = (d * fe + 1.0 - leak) / (d + 1.0)
    return GateScore(
        infidelity=1.0 - f_avg, leakage=leak, z_params=tuple(float(x) for x in z_params)
    )


def _tensor_rank2(spin: float) -> dict[int, ComplexArray]:
    """Spherical rank-2 tensor operators T_2^q of one spin (q = -2..2)."""
    sx, sy, sz = spin_operators(spin)
    sp, sm = sx + 1j * sy, sx - 1j * sy
    s2 = sx @ sx + sy @ sy + sz @ sz
    return {
        0: (3.0 * sz @ sz - s2) / math.sqrt(6.0),
        1: -0.5 * (sp @ sz + sz @ sp),
        -1: 0.5 * (sm @ sz + sz @ sm),
        2: 0.5 * sp @ sp,
        -2: 0.5 * sm @ sm,
    }


@dataclass(frozen=True)
class NC60Relaxation:
    """Rates of the phenomenological S = 3/2 Lindblad model (1/s).

    ``f_rank1`` is the fraction of 1/T1 carried by magnetic-dipole-like jumps (S+, S-:
    Delta m = 1). The rest is carried by rank-2 (zero-field-splitting-like) jumps
    (Delta m = 1 on the outer transitions, Delta m = 2), with equal spectral density at nu and
    2 nu. Pure dephasing (Sz and T_2^0) fixes the two measured coherence ratios:
    ``inner_ratio`` = T2(inner) / T1 and ``outer_ratio`` = T2(outer) / T2(inner), both 2/3 for
    N@C60 (Morton et al. 2006). Those ratios bound f_rank1 (:attr:`max_rank1`, 0.2 for
    N@C60): more rank-1 relaxation would make T2(inner) shorter than measured.
    """

    t1: float
    f_rank1: float = 0.0
    inner_ratio: float = 2.0 / 3.0
    outer_ratio: float = 2.0 / 3.0

    def __post_init__(self) -> None:
        if not 0.0 <= self.f_rank1 <= self.max_rank1 + 1e-12:
            raise ValueError("f_rank1 outside the range allowed by the measured T2/T1 ratios")
        if self.gamma0 < -1e-12 * abs(1.0 / self.t1):
            raise ValueError("outer coherence ratio inconsistent with the relaxation model")

    @property
    def max_rank1(self) -> float:
        """Largest rank-1 fraction the inner ratio allows (0.2 for N@C60). A fraction, so at
        most 1: below an inner ratio of 2/7 the ratio no longer bounds it, and the extra
        dephasing goes to S_z (gamma_phi)."""
        return min(1.0, max(0.0, (1.0 / self.inner_ratio - 1.0) / 2.5))

    @property
    def gamma1(self) -> float:
        return self.f_rank1 / (2.0 * self.t1)

    @property
    def gamma2(self) -> float:
        return (1.0 - self.f_rank1) / (6.0 * self.t1)

    @property
    def gamma_phi(self) -> float:
        return 2.0 * (1.0 / self.inner_ratio - 1.0 - 2.5 * self.f_rank1) / self.t1

    @property
    def gamma0(self) -> float:
        r_i, r_o = self.inner_ratio, self.outer_ratio
        return (1.0 / (r_i * r_o) - 1.0 / r_i + self.f_rank1) / (3.0 * self.t1)

    def operators(self) -> list[ComplexArray]:
        sx, sy, sz = spin_operators(1.5)
        tq = _tensor_rank2(1.5)
        ops: list[ComplexArray] = []
        if self.gamma1 > 0:
            ops += [
                math.sqrt(self.gamma1) * (sx + 1j * sy),
                math.sqrt(self.gamma1) * (sx - 1j * sy),
            ]
        ops += [math.sqrt(self.gamma2) * tq[q] for q in (1, -1, 2, -2)]
        if self.gamma_phi > 0:
            ops.append(math.sqrt(self.gamma_phi) * sz)
        ops.append(math.sqrt(self.gamma0) * tq[0])
        return ops

    def jump_rates(self) -> FloatArray:
        """W[i, j]: population rate (1/s) from level i to level j (basis m = 3/2..-3/2)."""
        w = np.zeros((4, 4))
        for c in self.operators():
            a = np.abs(c) ** 2
            np.fill_diagonal(a, 0.0)
            w += a.T  # |<j|C|i>|^2 is the rate i -> j
        return w


def nc60_collapse_operators(
    relax: NC60Relaxation, k: int, dims: Sequence[int]
) -> list[ComplexArray]:
    return [embed(c, k, dims) for c in relax.operators()]


def s1_collapse_operators(t1: float, t2: float, k: int, dims: Sequence[int]) -> list[ComplexArray]:
    """S = 1 partner: jumps 0 <-> +-1 at rate W = 1/(3 T1) (the population of m = 0 relaxes
    at 3W) and Sz dephasing that sets T2 of the 0 <-> -1 coherence."""
    w = 1.0 / (3.0 * t1)
    gamma_phi = 2.0 * (1.0 / t2 - 1.5 * w)
    if gamma_phi < -1e-12:
        raise ValueError("T2 longer than the relaxation limit of the S = 1 model")
    ops = []
    for a, b in ((0, 1), (1, 0), (2, 1), (1, 2)):  # levels: index 0 = +1, 1 = 0, 2 = -1
        c = np.zeros((3, 3), dtype=complex)
        c[b, a] = math.sqrt(w)
        ops.append(embed(c, k, dims))
    if gamma_phi > 0:
        ops.append(embed(math.sqrt(gamma_phi) * spin_operators(1.0)[2], k, dims))
    return ops


# ------------------------------------------------- gate errors over line offsets
def lattice_offsets(
    j_nn_hz: float, shells: int = 6, bins: int = 2001
) -> tuple[FloatArray, FloatArray]:
    """Distribution of one spin's line shift from always-on secular couplings to every other
    spin of a square lattice (field along the normal, within ``shells``): J(r) = J_nn / r^3,
    each spin in one of its two encoded levels (Delta m = 1) with probability 1/2, so a shift
    of +-J(r)/2 about the mean. Returns (shifts in Hz, probabilities) on a uniform grid."""
    js = [
        abs(j_nn_hz) / (m * m + n * n) ** 1.5
        for m in range(-shells, shells + 1)
        for n in range(-shells, shells + 1)
        if m or n
    ]
    half = sum(js) / 2.0
    if half <= 0:
        return np.zeros(1), np.ones(1)
    grid = np.linspace(-half, half, bins)
    step = grid[1] - grid[0]
    prob = np.zeros(bins)
    prob[bins // 2] = 1.0
    for j in js:
        k = j / 2.0 / step
        lo = math.floor(k)
        frac = k - lo
        shifted = np.zeros_like(prob)
        for sign in (1, -1):  # +-J/2, split between the two nearest grid points
            for kk, w in ((lo, 1.0 - frac), (lo + 1, frac)):
                if w > 0:
                    shifted += 0.5 * w * np.roll(prob, sign * kk)
        prob = shifted
    return grid, prob / prob.sum()


def combine_offsets(
    a: tuple[FloatArray, FloatArray], b: tuple[FloatArray, FloatArray], bins: int = 2001
) -> tuple[FloatArray, FloatArray]:
    """Distribution of the sum of two independent shifts (re-binned on a uniform grid)."""
    xa, pa = a
    xb, pb = b
    xs = (xa[:, None] + xb[None, :]).ravel()
    ps = (pa[:, None] * pb[None, :]).ravel()
    keep = ps > 0
    xs, ps = xs[keep], ps[keep]
    lo, hi = float(np.min(xs)), float(np.max(xs))
    if hi - lo <= 0:
        return np.array([lo]), np.array([1.0])
    grid = np.linspace(lo, hi, bins)
    pos = (xs - lo) / (grid[1] - grid[0])
    i0 = np.clip(np.floor(pos).astype(int), 0, bins - 2)
    frac = pos - i0
    prob = np.zeros(bins)
    np.add.at(prob, i0, ps * (1.0 - frac))
    np.add.at(prob, i0 + 1, ps * frac)
    return grid, prob / prob.sum()


def corpse(theta: float) -> list[tuple[float, float]]:
    """CORPSE (Cummins and Jones, New J. Phys. 2, 6 (2000)): (angle, phase) of three square
    sub-pulses that cancel off-resonance errors to first order."""
    k = math.asin(math.sin(theta / 2.0) / 2.0)
    return [
        (2 * math.pi + theta / 2 - k, 0.0),
        (2 * math.pi - 2 * k, math.pi),
        (theta / 2 - k, 0.0),
    ]


#: area of the Gaussian envelope (:func:`envelope`) of unit duration and unit peak
GAUSSIAN_AREA = float(np.sum(envelope("gaussian", 1.0, 1e-4)[0]) * 1e-4)

PulseFamily = str  # "square", "gaussian" (with optional DRAG) or "corpse"


def pulse_train(
    target: int,
    m_lower: float,
    theta: float,
    family: PulseFamily,
    rabi_hz: float,
    *,
    phase: float = 0.0,
    carrier_hz: float = 0.0,
    drag: float = 0.0,
) -> list[Pulse]:
    """One gate of a pulse family at peak (two-level) Rabi frequency ``rabi_hz`` on the
    selected transition: square, Gaussian (duration set by its area) or CORPSE."""
    if family == "corpse":
        out, elapsed = [], 0.0
        for a, p in corpse(theta):
            duration = a / (TWO_PI * rabi_hz)
            # keep the carrier's phase continuous across the sub-pulses
            out.append(
                Pulse(
                    target,
                    m_lower,
                    a,
                    phase + p + TWO_PI * carrier_hz * elapsed,
                    duration,
                    "square",
                    carrier_hz=carrier_hz,
                )
            )
            elapsed += duration
        return out
    if family == "square":
        duration = theta / (TWO_PI * rabi_hz)
    elif family == "gaussian":
        duration = theta / (TWO_PI * rabi_hz * GAUSSIAN_AREA)
    else:
        raise ValueError(f"unknown pulse family {family!r}")
    return [
        Pulse(target, m_lower, theta, phase, duration, family, drag=drag, carrier_hz=carrier_hz)
    ]


@dataclass(frozen=True)
class OffsetGateError:
    isolated: float  # 1 - average gate fidelity at zero offset
    mean: float  # averaged over the offset distribution, best echo timing
    duration: float  # s
    tau: tuple[float, float]  # free evolution before / after the ideal gate, x duration
    carrier_hz: float = 0.0


def _single_site(spin: float, encoding: Encoding, zfs_hz: float, offset_hz: float) -> Cluster:
    """One spin in the frame of its selected (encoded) transition, shifted by ``offset_hz``."""
    return Cluster((Site(spin, -zfs_hz * (2.0 * encoding[1] + 1.0) + offset_hz, zfs_hz),))


def gate_error_over_offsets(
    spin: float,
    encoding: Encoding,
    theta: float,
    family: PulseFamily,
    rabi_hz: float,
    offsets: tuple[FloatArray, FloatArray] | None = None,
    *,
    zfs_hz: float = 0.0,
    points: int = 41,
    taus: Sequence[float] = tuple(np.linspace(0.0, 1.0, 21)),
    optimise_carrier: bool = False,
) -> OffsetGateError:
    """Error of one gate (rotation ``theta`` about x on the encoded transition) on a spin whose
    whole spectrum is shifted by a static offset drawn from ``offsets`` (the always-on
    couplings to spins in random states).

    The reference is the ideal gate with free evolution at the offset before and after it,
    for offset-independent times (the echo timing around the pulse, optimised on a grid):
    a pulse is not charged for the evolution an echo-refocused round removes anyway. Virtual
    Z corrections are calibrated at zero offset and kept fixed. Multi-level spins
    (S > 1/2) keep all their levels, with an axial splitting ``zfs_hz`` along the field; the
    carrier can be optimised at zero offset (AC Stark shifts of the other lines)."""
    target = rotation(theta, 0.0)

    def segments(carrier: float) -> list[Pulse]:
        return pulse_train(0, encoding[1], theta, family, rabi_hz, carrier_hz=carrier)

    def unitary(off: float, carrier: float) -> ComplexArray:
        segs = segments(carrier)
        dur = sum(s.duration for s in segs)
        cl = _single_site(spin, encoding, zfs_hz, off)
        return run(cl, segs, dt=min(0.25e-9, dur / 200))

    basis = _single_site(spin, encoding, zfs_hz, 0.0).encoded_basis([encoding])
    carriers = [0.0]
    # AC Stark shifts of the other lines: only meaningful for a selective pulse (lines
    # further apart than the drive); with nearly degenerate lines the gate fails regardless
    if optimise_carrier and spin > 0.5 and 2.0 * zfs_hz > rabi_hz:
        from scipy.optimize import minimize_scalar

        def err(c_mhz: float) -> float:
            return score(unitary(0.0, c_mhz * 1e6), basis, target).infidelity

        span = 0.25 * rabi_hz / 1e6
        res = minimize_scalar(
            err, bounds=(-span, span), method="bounded", options={"xatol": 1e-4, "maxiter": 40}
        )
        if float(res.fun) < err(0.0):  # a local search: a candidate only if it helps there
            carriers.append(float(res.x) * 1e6)
    results = [
        _over_offsets(unitary, basis, target, c, offsets, encoding, points, taus, segments)
        for c in carriers
    ]
    return min(results, key=lambda r: (r.mean, r.isolated))


def _over_offsets(
    unitary: Callable[[float, float], ComplexArray],
    basis: ComplexArray,
    target: ComplexArray,
    carrier: float,
    offsets: tuple[FloatArray, FloatArray] | None,
    encoding: Encoding,
    points: int,
    taus: Sequence[float],
    segments: Callable[[float], list[Pulse]],
) -> OffsetGateError:
    u0 = unitary(0.0, carrier)
    sc0 = score(u0, basis, target)
    duration = sum(s.duration for s in segments(carrier))
    if offsets is None:
        return OffsetGateError(sc0.infidelity, sc0.infidelity, duration, (0.5, 0.5), carrier)
    grid, prob = offsets
    keep = prob > 1e-12
    grid, prob = grid[keep], prob[keep] / prob[keep].sum()
    if grid.size == 1:
        pts = grid.copy()
    else:
        pts = np.linspace(float(np.min(grid)), float(np.max(grid)), points)
    m = np.array(encoding)
    taus_arr = np.asarray(taus, dtype=float)
    allowed = taus_arr[:, None] + taus_arr[None, :] <= 1.0 + 1e-9
    errs = np.full((taus_arr.size, taus_arr.size, pts.size), np.nan)
    d = target.shape[0]
    z = np.asarray(sc0.z_params, dtype=float)
    for k, off in enumerate(pts):
        mk = apply_virtual_z(basis.conj().T @ unitary(float(off), carrier) @ basis, z)
        kept = float(np.real(np.trace(mk.conj().T @ mk)))
        w = target.conj() * mk  # tr(R^dag M) = sum_ij conj(T_ij) M_ij e^{i(phi_b,i + phi_a,j)}
        ph = np.exp(1j * TWO_PI * off * duration * taus_arr[:, None] * m[None, :])  # (tau, 2)
        tr = ph @ w @ ph.T  # [b, a]: free evolution tau_a before, tau_b after the gate
        fid = (kept + np.abs(tr) ** 2) / (d * (d + 1))
        errs[:, :, k] = np.where(allowed, (1.0 - fid).T, np.nan)  # index [a, b]
    best = (math.inf, 0.5, 0.5)
    for i, a in enumerate(taus_arr):
        for j, b in enumerate(taus_arr):
            if np.isnan(errs[i, j, 0]):
                continue
            e = errs[i, j] if pts.size == 1 else np.interp(grid, pts, errs[i, j])
            mean = float(np.sum(prob * e))
            if mean < best[0]:
                best = (mean, float(a), float(b))
    return OffsetGateError(sc0.infidelity, best[0], duration, (best[1], best[2]), carrier)


def off_resonant_error(
    theta: float, family: PulseFamily, rabi_hz: float, detuning_hz: float
) -> float:
    """Error a pulse aimed at one spin inflicts on a two-level spin ``detuning_hz`` away
    (identity expected, virtual Z free): the selectivity of frequency-addressed pulses."""
    segs = pulse_train(0, -0.5, theta, family, rabi_hz)
    dur = sum(s.duration for s in segs)
    cl = Cluster((Site(0.5, offset_hz=detuning_hz),))
    u = run(cl, segs, dt=min(0.25e-9, dur / 200))
    return score(u, cl.encoded_basis([(0.5, -0.5)]), np.eye(2, dtype=complex)).infidelity
