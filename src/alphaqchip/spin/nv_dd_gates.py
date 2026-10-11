"""Electron-nuclear gates of an NV register by dynamical decoupling (DD), exact per branch.

**The gate.** The electron (mS = 0 and -1 as the qubit) runs a CPMG-type sequence
(tau - pi - 2 tau - pi - tau)^N. Between pulses, each ¹³C precesses about a field set by the
electron's branch:
- in mS = 0, along z at the Larmor frequency;
- in mS = m (m = -1 or +1), about the tilted field (larmor + m A_par) z + m A_perp x.

When 2 tau matches an odd multiple of the nuclear half-period, the nucleus rotates about
opposite axes in the two branches. That is a conditional rotation (CROT), the standard gate for
weakly coupled ¹³C (Taminiau et al., PRL 109, 137602 (2012)). Every other ¹³C, off resonance,
should end with the same rotation in both branches.

**Error measures.** Everything is exact for ideal instantaneous pulses and a secular electron,
which holds when D and the electron Zeeman energy far exceed the hyperfine. For a pair of branch
propagators (U0, U1), the conditional part is W = U0^dagger U1 = exp(-i Theta m.sigma / 2).
- For a CROT, the target wants Theta = pi.
- A spectator wants Theta = 0. After its known local part is removed, the residual is a
  correlated error, Z_e (x) (m.sigma) with probability sin^2(Theta / 4).

**Leakage.** If the electron is in mS = +1, which the pulses on the 0 <-> -1 transition do not
touch, every nucleus precesses about its +1 field for the whole sequence instead of the
toggling one. That is a coherent error on all data at once (:func:`plus_one_error`).

**Units.** Couplings and frequencies in Hz; H = f_z I_z + f_x I_x with I = sigma / 2, so U =
exp(-i 2 pi t H).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from alphaqchip.spin.registers import GAMMA_N

ComplexArray = npt.NDArray[np.complex128]
_PAULI = (
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
)


def larmor_hz(field_t: float, isotope: str = "13C") -> float:
    """Nuclear Larmor frequency |gamma| B (Hz)."""
    return abs(GAMMA_N[isotope]) * field_t


def branch_field(
    a_par: npt.ArrayLike, a_perp: npt.ArrayLike, larmor: float, m: int
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """(f_z, f_x) of the nuclear Hamiltonian in electron branch m (Hz)."""
    return larmor + m * np.asarray(a_par, dtype=float), m * np.asarray(a_perp, dtype=float)


def precession(fz: npt.ArrayLike, fx: npt.ArrayLike, t: float) -> ComplexArray:
    """exp(-i 2 pi t (fz I_z + fx I_x)) for arrays of fields: shape (..., 2, 2)."""
    fz = np.asarray(fz, dtype=float)
    fx = np.asarray(fx, dtype=float)
    f = np.hypot(fz, fx)
    ang = math.pi * f * t  # half the rotation angle 2 pi f t
    c, s = np.cos(ang), np.sin(ang)
    with np.errstate(invalid="ignore", divide="ignore"):
        nz = np.where(f > 0, fz / f, 1.0)
        nx = np.where(f > 0, fx / f, 0.0)
    u = np.empty((*f.shape, 2, 2), dtype=complex)
    u[..., 0, 0] = c - 1j * s * nz
    u[..., 1, 1] = c + 1j * s * nz
    u[..., 0, 1] = -1j * s * nx
    u[..., 1, 0] = -1j * s * nx
    return u


def dd_unit(
    a_par: npt.ArrayLike, a_perp: npt.ArrayLike, larmor: float, tau: float, start: int
) -> ComplexArray:
    """Nuclear propagator of one unit tau - pi - 2 tau - pi - tau, with the electron starting in
    branch ``start`` (0 or -1) and toggling between 0 and -1 at each pi pulse."""
    other = -1 if start == 0 else 0
    fz0, fx0 = branch_field(np.asarray(a_par), np.asarray(a_perp), larmor, start)
    fz1, fx1 = branch_field(np.asarray(a_par), np.asarray(a_perp), larmor, other)
    u_out = precession(fz0, fx0, tau)
    u_mid = precession(fz1, fx1, 2 * tau)
    return u_out @ u_mid @ u_out


def rotation_angle(u: ComplexArray) -> npt.NDArray[np.float64]:
    """Rotation angle in [0, 2 pi] of SU(2) elements (up to a global phase)."""
    tr = np.abs(np.trace(u, axis1=-2, axis2=-1)) / 2.0
    return np.asarray(2.0 * np.arccos(np.clip(tr, 0.0, 1.0)))


def conditional_angle(u0: ComplexArray, u1: ComplexArray) -> npt.NDArray[np.float64]:
    """Theta of W = U0^dagger U1 (the electron-conditional part)."""
    w = np.conj(np.swapaxes(u0, -1, -2)) @ u1
    return rotation_angle(w)


def resonance_tau(a_par: float, a_perp: float, larmor: float, order: int) -> float:
    """First-order estimate of the k-th DD resonance: 2 tau (f0 + f1) = 2k - 1."""
    f0 = abs(larmor)
    f1 = math.hypot(larmor - a_par, a_perp)
    return (2 * order - 1) / (2.0 * (f0 + f1))


def su2_params(u: ComplexArray) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """(q0, q) with U = e^{i phase} (q0 I - i q.sigma), q0^2 + |q|^2 = 1, for arrays (..., 2, 2)."""
    det = np.linalg.det(u)
    v = u / np.sqrt(det)[..., None, None]
    q0 = np.real(np.trace(v, axis1=-2, axis2=-1)) / 2.0
    q = np.stack([np.real(0.5j * np.trace(p @ v, axis1=-2, axis2=-1)) for p in _PAULI], axis=-1)
    return np.asarray(q0), np.asarray(q)


def _qmul(
    a0: npt.NDArray[np.float64],
    a: npt.NDArray[np.float64],
    b0: npt.NDArray[np.float64],
    b: npt.NDArray[np.float64],
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """(a0 - i a.sigma)(b0 - i b.sigma) = c0 - i c.sigma."""
    c0 = a0 * b0 - np.sum(a * b, axis=-1)
    c = a0[..., None] * b + b0[..., None] * a + np.cross(a, b)
    return c0, c


def _power(
    q0: npt.NDArray[np.float64], q: npt.NDArray[np.float64], n: npt.NDArray[np.int64]
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """(q0, q)^n for SU(2) elements: rotation angle times n about the same axis."""
    half = np.arccos(np.clip(q0, -1.0, 1.0))
    s = np.sin(half)
    with np.errstate(invalid="ignore", divide="ignore"):
        axis = np.where(s[..., None] > 1e-15, q / s[..., None], np.array([0.0, 0.0, 1.0]))
    return np.cos(n * half), np.sin(n * half)[..., None] * axis


@dataclass(frozen=True)
class DDGate:
    """A CROT on one target nucleus."""

    tau: float  # half inter-pulse spacing (s)
    units: int  # number of DD units
    duration: float  # 4 tau units
    target_theta: float  # achieved conditional angle on the target (pi is ideal)
    spectator_theta: tuple[float, ...]  # conditional angles on the other nuclei
    spectator_error: tuple[float, ...]  # sin^2(Theta / 4) per spectator

    @property
    def target_error(self) -> float:
        """Error of the conditional angle on the target as a probability, sin^2((Theta - pi)/4)."""
        return math.sin((self.target_theta - math.pi) / 4.0) ** 2


def design_crot(
    target: int,
    a_par: npt.ArrayLike,
    a_perp: npt.ArrayLike,
    larmor: float,
    order: int = 1,
    timing_resolution: float = 0.0,
    window: float = 0.01,
    scan: int = 2001,
    unit_range: tuple[float, float] = (0.5, 2.0),
) -> DDGate:
    """Choose tau near the k-th resonance of ``target`` (on the AWG grid ``timing_resolution`` if
    > 0) and the number of units N minimising

        sin^2((Theta_target - pi) / 4) + sum over spectators of sin^2(Theta_s / 4),

    with N within ``unit_range`` times pi / Theta_1(resonance) (the resonant estimate). All
    conditional angles are exact for N units (closed-form SU(2) powers of the single-unit branch
    propagators), so a detuned tau is scored by what it really does."""
    a_par = np.asarray(a_par, dtype=float)
    a_perp = np.asarray(a_perp, dtype=float)
    t0 = resonance_tau(float(a_par[target]), float(a_perp[target]), larmor, order)
    fine = t0 * (1.0 + np.linspace(-window, window, scan))
    # resonance: the tau at which the two branch rotation axes are most nearly antiparallel
    qa = su2_params(
        np.stack([dd_unit(a_par[target], a_perp[target], larmor, float(t), 0) for t in fine])
    )
    qb = su2_params(
        np.stack([dd_unit(a_par[target], a_perp[target], larmor, float(t), -1) for t in fine])
    )
    na = qa[1] / np.linalg.norm(qa[1], axis=-1, keepdims=True)
    nb = qb[1] / np.linalg.norm(qb[1], axis=-1, keepdims=True)
    i_res = int(np.argmin(np.sum(na * nb, axis=-1)))
    tau_res = float(fine[i_res])
    w0, _ = _qmul(qa[0][i_res], -qa[1][i_res], qb[0][i_res], qb[1][i_res])
    theta1 = 2.0 * math.acos(min(1.0, abs(float(w0))))
    n_est = math.pi / theta1
    ns = np.arange(max(1, int(unit_range[0] * n_est)), int(unit_range[1] * n_est) + 2)
    if timing_resolution > 0:
        lo = math.floor(tau_res * (1 - window) / timing_resolution)
        hi = math.ceil(tau_res * (1 + window) / timing_resolution)
        taus = np.arange(lo, hi + 1) * timing_resolution
    else:
        taus = tau_res * (1.0 + np.linspace(-1e-3, 1e-3, 201))
    spect = [k for k in range(len(a_par)) if k != target]
    best = (math.inf, tau_res, round(n_est))
    for tau in taus:
        p0, p = su2_params(dd_unit(a_par, a_perp, larmor, float(tau), 0))
        r0, r = su2_params(dd_unit(a_par, a_perp, larmor, float(tau), -1))
        a0, a = _power(p0[:, None], p[:, None, :], ns[None, :])  # (nuclei, N)
        b0, b = _power(r0[:, None], r[:, None, :], ns[None, :])
        c0, _ = _qmul(a0, -a, b0, b)
        theta = 2.0 * np.arccos(np.clip(np.abs(c0), 0.0, 1.0))
        cost = np.sin((theta[target] - math.pi) / 4.0) ** 2
        for k in spect:
            cost = cost + np.sin(theta[k] / 4.0) ** 2
        j = int(np.argmin(cost))
        if cost[j] < best[0] - 1e-15:
            best = (float(cost[j]), float(tau), int(ns[j]))
    _, tau, units = best
    u0n = np.linalg.matrix_power(dd_unit(a_par, a_perp, larmor, tau, 0), units)
    u1n = np.linalg.matrix_power(dd_unit(a_par, a_perp, larmor, tau, -1), units)
    theta_all = conditional_angle(u0n, u1n)
    return DDGate(
        tau=tau,
        units=units,
        duration=4.0 * tau * units,
        target_theta=float(theta_all[target]),
        spectator_theta=tuple(float(theta_all[k]) for k in spect),
        spectator_error=tuple(float(math.sin(theta_all[k] / 4.0) ** 2) for k in spect),
    )


def plus_one_error(
    a_par: npt.ArrayLike, a_perp: npt.ArrayLike, larmor: float, tau: float, units: int
) -> npt.NDArray[np.float64]:
    """Error probability (Pauli-twirled, sin^2(angle/2) of the error rotation) of each nucleus if
    the electron sits in mS = +1 for a whole DD gate instead of toggling between 0 and -1.
    Compared with the mS = 0 start (the spectators' intended evolution)."""
    a_par = np.asarray(a_par, dtype=float)
    a_perp = np.asarray(a_perp, dtype=float)
    intended = np.linalg.matrix_power(dd_unit(a_par, a_perp, larmor, tau, 0), units)
    fz, fx = branch_field(a_par, a_perp, larmor, +1)
    leaked = precession(fz, fx, 4.0 * tau * units)
    err = np.conj(np.swapaxes(intended, -1, -2)) @ leaked
    return np.asarray(np.sin(rotation_angle(err) / 2.0) ** 2)


def pauli_decomposition(u: ComplexArray) -> npt.NDArray[np.float64]:
    """|<sigma_j, U>/2|^2 for j = I, X, Y, Z: the Pauli-twirled probabilities of a 2x2 unitary."""
    basis = (np.eye(2, dtype=complex), *_PAULI)
    return np.array([abs(np.trace(b.conj().T @ u) / 2.0) ** 2 for b in basis])


# ----------------------------------------------------------- lattice registers
DIAMOND_A_NM = 0.35668  # cubic lattice constant (nm)


def diamond_sites(radius_nm: float) -> npt.NDArray[np.float64]:
    """Carbon sites (nm) within ``radius_nm`` of the vacancy, in the NV frame (z along [111]),
    excluding the vacancy and the nitrogen (at a/4 [111])."""
    a = DIAMOND_A_NM
    n = math.ceil(radius_nm / a) + 1
    basis = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
    cells = np.array(
        [[i, j, k] for i in range(-n, n + 1) for j in range(-n, n + 1) for k in range(-n, n + 1)],
        dtype=float,
    )
    pts = (cells[:, None, :] + basis[None, :, :]).reshape(-1, 3)
    pts = np.concatenate([pts, pts + 0.25]) * a
    nitrogen = np.array([0.25, 0.25, 0.25]) * a
    keep = (np.linalg.norm(pts, axis=1) > 1e-6) & (np.linalg.norm(pts - nitrogen, axis=1) > 1e-6)
    pts = pts[keep]
    z = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    x = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    rot = np.vstack([x, np.cross(z, x), z])
    pts = pts @ rot.T
    return np.asarray(pts[np.linalg.norm(pts, axis=1) <= radius_nm])


def lattice_register(
    seed: int,
    n_data: int = 5,
    concentration: float = 0.011,
    field_t: float = 0.62,
    timing_resolution: float = 1e-10,
    orders: tuple[int, ...] = (1, 3, 5, 7, 9),
    max_error: float = 1e-2,
    window_hz: tuple[float, float] = (2e3, 40e3),
    min_aperp_hz: float = 2e3,
    min_separation_hz: float = 2e3,
    radius_nm: float = 2.0,
) -> dict[str, object]:
    """A computed register: random 13C occupation of the lattice (``concentration``), point-dipole
    couplings (valid beyond ~0.7 nm), ``n_data`` data nuclei chosen greedily by A_perp with
    |A_par| separated by ``min_separation_hz``, and a CROT per target at the lowest DD order whose
    target + data-crosstalk error is <= ``max_error`` (else the best order). Bath 13C outside the
    register are not included as spectators (optimistic)."""
    from alphaqchip.spin.registers import point_dipole_tensor

    rng = np.random.default_rng(seed)
    sites = diamond_sites(radius_nm)
    occ = sites[rng.random(len(sites)) < concentration]
    r = np.linalg.norm(occ, axis=1)
    tens = np.array([point_dipole_tensor(p, 2.003, GAMMA_N["13C"]) for p in occ])
    apar = tens[:, 2, 2]
    aperp = np.hypot(tens[:, 2, 0], tens[:, 2, 1])
    ok = (
        (r > 0.7)
        & (np.abs(apar) > window_hz[0])
        & (np.abs(apar) < window_hz[1])
        & (aperp > min_aperp_hz)
    )
    cand = np.where(ok)[0]
    chosen: list[int] = []
    for c in cand[np.argsort(-aperp[cand])]:
        if all(abs(apar[c] - apar[s]) > min_separation_hz for s in chosen):
            chosen.append(int(c))
        if len(chosen) == n_data:
            break
    if len(chosen) < n_data:
        return {"ok": False, "candidates": len(cand), "n_13c": len(occ)}
    ap, ae = apar[chosen], aperp[chosen]
    larmor = larmor_hz(field_t)
    gates = []
    for t in range(n_data):
        best: DDGate | None = None
        best_order = orders[-1]
        for k in orders:
            g = design_crot(t, ap, ae, larmor, order=k, timing_resolution=timing_resolution)
            err = g.target_error + sum(g.spectator_error)
            if best is None or err < best.target_error + sum(best.spectator_error):
                best, best_order = g, k
            if err <= max_error:
                best, best_order = g, k
                break
        assert best is not None
        spect = list(best.spectator_error)
        row = [0.0 if j == t else spect.pop(0) for j in range(n_data)]
        gates.append(
            {
                "order": best_order,
                "tau": best.tau,
                "units": best.units,
                "duration": best.duration,
                "target_error": best.target_error,
                "spectator_error": row,
            }
        )
    return {
        "ok": True,
        "seed": seed,
        "n_13c_within_radius": len(occ),
        "candidates": len(cand),
        "positions_nm": occ[chosen].tolist(),
        "a_par_hz": ap.tolist(),
        "a_perp_hz": ae.tolist(),
        "field_t": field_t,
        "timing_resolution_s": timing_resolution,
        "gates": gates,
    }
