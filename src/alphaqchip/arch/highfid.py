"""Stage-2 (high-fidelity) checks of the Stage-1 conditional survivors: islands of S = 3/2
N@C60-C9H8O molecules at <= 10 K, with the data stored in the molecular nitrogen during NV
readout.

**1. Spectral crowding** (:func:`line_spectrum`, :func:`selective_gaps`). A molecule in nitrogen
manifold m_I has its central line at A m_I and its satellites at A m_I +- 2 D'(theta), where
D'(theta) is the axial splitting along the field. Lines of different manifolds interleave, so
the gap between a central line and the nearest other line sets the fastest selective pulse.
- 14N (I = 1): A = 15.86 MHz, measured on this derivative.
- 15N (I = 1/2): A(15N) = A(14N) gamma(15N)/gamma(14N) = 1.4028 x 15.86 = 22.25 MHz. This is a
  declared isotope transfer: the Fermi-contact ratio is fixed by the nuclear moments up to the
  hyperfine anomaly (below 1e-3).

**2. Two-molecule CZ** (:func:`cz_gate`). Exact 16-level simulation of two S = 3/2 spins:
- Hamiltonian: D' (S_z^2 - 5/4) on each spin, a class offset Delta on the second, the full
  secular dipolar coupling J [S_z S_z - (S+ S- + S- S+)/4], quasi-static frequency noise, and
  multi-tone Gaussian pi pulses from one shared microwave line.
- Sequences: free evolution with virtual-Z corrections, or an echo (free t/2, pi on both
  centrals, free t/2, pi on both); the free time is calibrated.
- Errors reported: leakage out of the {+-1/2}^2 subspace and the average gate fidelity of the
  projected map up to local Z phases.

**3. Electron-nitrogen swap** (:func:`nuclear_rabi`, :func:`swap_budget`).
- The RF field drives the nitrogen directly (gamma_n) and through the electron's
  hyperfine-mixed admixture, the ENDOR enhancement. The nuclear Rabi frequency per tesla of RF
  is computed from exact eigenstates of the 12-level molecule.
- A SWAP needs two selective RF pi pulses and one selective MW pi pulse. The electron carries
  the qubit for about half that time, so eps_swap ~ (t_swap / 2) / T2_dd, plus the selectivity
  error.

**4. Storage back-action** (:func:`storage_shift`). While the qubit sits in the nitrogen, a
nearby NV under optical readout flips between states. Through the molecule's electron (frozen
in an eigenstate) this shifts the nitrogen frequency. Only non-secular dipolar terms couple:
the shift per NV flip and the phase error per readout are computed by exact diagonalisation.
"""

from __future__ import annotations

import functools
import math
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

ComplexArray = npt.NDArray[np.complex128]

A14_HZ = 15.86e6
GAMMA_RATIO_15_14 = 1.4028  # |gamma(15N) / gamma(14N)| (nuclear moments)
A15_HZ = A14_HZ * GAMMA_RATIO_15_14
D_HZ, E_HZ = 17.17e6, 0.39e6  # measured on N@C60-C9H8O
GAMMA_E_HZ_T = 28.025e9
GAMMA_14N_HZ_T = 3.077e6
GAMMA_15N_HZ_T = -4.316e6


def spin_matrices(s: float) -> tuple[ComplexArray, ComplexArray, ComplexArray]:
    """S_z, S_+, S_- for spin s, basis m = s, s - 1, ..., -s."""
    m = np.arange(s, -s - 1, -1)
    dim = len(m)
    sz = np.diag(m).astype(complex)
    sp = np.zeros((dim, dim), dtype=complex)
    for i in range(1, dim):
        sp[i - 1, i] = math.sqrt(s * (s + 1) - m[i] * (m[i] + 1))
    return sz, sp, sp.conj().T


def d_prime(theta_deg: float, d_hz: float = D_HZ, e_hz: float = E_HZ, phi_deg: float = 0.0
            ) -> float:
    """First-order axial splitting along the field: D (3 cos^2 - 1)/2 + (3/2) E sin^2 cos 2phi."""
    t, p = math.radians(theta_deg), math.radians(phi_deg)
    return d_hz * (3 * math.cos(t) ** 2 - 1) / 2 + 1.5 * e_hz * math.sin(t) ** 2 * math.cos(2 * p)


# ------------------------------------------------------------------- 1. spectral crowding
def line_spectrum(isotope: str, dprime_hz: float) -> list[dict[str, Any]]:
    """All allowed electron lines (first order): centrals at A m_I, satellites at A m_I +- 2D'."""
    mis: tuple[float, ...]
    if isotope == "14N":
        a, mis = A14_HZ, (1.0, 0.0, -1.0)
    elif isotope == "15N":
        a, mis = A15_HZ, (0.5, -0.5)
    else:
        raise ValueError(isotope)
    out = []
    for mi in mis:
        out.append({"m_I": mi, "kind": "central", "f_hz": a * mi})
        for sgn in (1, -1):
            out.append({"m_I": mi, "kind": "satellite", "f_hz": a * mi + sgn * 2 * dprime_hz})
    return out


def selective_gaps(isotope: str, dprime_hz: float) -> list[dict[str, Any]]:
    """For each central line: the gap to the nearest other line (any manifold, any kind), the
    largest Rabi frequency for kappa = 10 selectivity, and the pi-pulse time at that Rabi."""
    lines = line_spectrum(isotope, dprime_hz)
    out = []
    for ln in lines:
        if ln["kind"] != "central":
            continue
        others = [abs(o["f_hz"] - ln["f_hz"]) for o in lines if o is not ln]
        gap = min(others)
        rabi = gap / 10.0
        out.append({"m_I": ln["m_I"], "gap_MHz": gap / 1e6, "rabi_max_MHz": rabi / 1e6,
                    "t_pi_ns": 1e9 / (2 * rabi) if rabi > 0 else math.inf})
    return out


# ------------------------------------------------------------------- 2. two-molecule CZ
@functools.lru_cache(maxsize=1)
def _ops2() -> dict[str, ComplexArray]:
    sz, sp, sm = spin_matrices(1.5)
    i4 = np.eye(4, dtype=complex)
    k = np.kron
    sx, sy = (sp + sm) / 2, (sp - sm) / (2j)
    return {"sz1": k(sz, i4), "sz2": k(i4, sz), "sx1": k(sx, i4), "sx2": k(i4, sx),
            "sy1": k(sy, i4), "sy2": k(i4, sy), "q1": k(sz @ sz - 1.25 * np.eye(4), i4),
            "q2": k(i4, sz @ sz - 1.25 * np.eye(4)),
            "ff": k(sp, sm) + k(sm, sp), "zz": k(sz, sz)}


def _h_static(j_hz: float, delta_hz: float, dprime_hz: float, d1: float, d2: float
              ) -> ComplexArray:
    o = _ops2()
    h = (dprime_hz * (o["q1"] + o["q2"]) + (delta_hz + d2) * o["sz2"] + d1 * o["sz1"]
         + j_hz * (o["zz"] - 0.25 * o["ff"]))
    return 2 * math.pi * h


def _pulse(h0: ComplexArray, rabi_hz: float, delta_hz: float, t0: float, steps: int = 200
           ) -> tuple[ComplexArray, float]:
    """Two-tone Gaussian pi pulse (central transitions of both molecules), from one shared line
    acting on both spins. Tone k at the central frequency f_k = 0, delta: in the common rotating
    frame its field is (Omega(t)/2)(cos 2 pi f t S_x + sin 2 pi f t S_y) on each spin."""
    o = _ops2()
    x = np.linspace(-2.5, 2.5, steps)
    env = np.exp(-x * x / 2.0)
    dur = 1.0 / (2.0 * rabi_hz * float(np.mean(env)))
    dt = dur / steps
    sx = o["sx1"] + o["sx2"]
    sy = o["sy1"] + o["sy2"]
    u = np.eye(16, dtype=complex)
    for n, a in enumerate(env):
        t = t0 + (n + 0.5) * dt
        hd = np.zeros_like(h0)
        for f in (0.0, delta_hz):
            ph = 2 * math.pi * f * t
            hd = hd + 2 * math.pi * 0.5 * rabi_hz * a * (math.cos(ph) * sx + math.sin(ph) * sy)
        u = expm(-1j * dt * (h0 + hd)) @ u
    return u, dur


QUBIT_IDX = [5, 6, 9, 10]  # |+1/2,+1/2>, |+1/2,-1/2>, |-1/2,+1/2>, |-1/2,-1/2>


def _reference_frame(u: ComplexArray) -> ComplexArray:
    """The exact CZ-equivalent diagonal unitary closest to the projected map of ``u``: local Z
    phases and a global phase are free (virtual Z), the conditional phase is pi. The phases
    are taken from the noise-free gate, so a fixed calibration, not a per-shot one."""
    q = u[np.ix_(QUBIT_IDX, QUBIT_IDX)]
    ph = np.angle(np.diag(q))
    delta = ((ph[0] - ph[1] - ph[2] + ph[3]) - math.pi + math.pi) % (2 * math.pi) - math.pi
    eps = delta / 4.0 * np.array([1.0, -1.0, -1.0, 1.0])
    return np.diag(np.exp(1j * (ph - eps)))


def _projected_fidelity(u: ComplexArray, ref: ComplexArray | None = None
                        ) -> tuple[float, float]:
    """(leakage, average gate fidelity of the projected map against ``ref``, an exact
    CZ-equivalent; default: the closest one to ``u`` itself, i.e. a calibrated frame)."""
    q = u[np.ix_(QUBIT_IDX, QUBIT_IDX)]
    leak = 1.0 - float(np.mean(np.sum(np.abs(q) ** 2, axis=0)))
    v = _reference_frame(u) if ref is None else ref
    f_pro = abs(np.trace(v.conj().T @ q)) ** 2 / 16.0
    f_avg = (4 * f_pro + (1 - leak)) / 5.0
    return leak, float(f_avg)


def _cz_unitary(j_hz: float, delta_hz: float, dprime_hz: float, rabi_hz: float, mode: str,
                t_free: float, d1: float = 0.0, d2: float = 0.0) -> tuple[ComplexArray, float]:
    h0 = _h_static(j_hz, delta_hz, dprime_hz, d1, d2)
    if mode == "free":
        return expm(-1j * h0 * t_free), t_free
    u_half = expm(-1j * h0 * t_free / 2)
    p1, tp = _pulse(h0, rabi_hz, delta_hz, t_free / 2)
    p2, _ = _pulse(h0, rabi_hz, delta_hz, t_free + tp)
    return p2 @ u_half @ p1 @ u_half, t_free + 2 * tp


def cz_gate(j_hz: float, delta_hz: float, dprime_hz: float = D_HZ, rabi_hz: float = 1e6,
            mode: str = "free", sigma_hz: float = 0.0, shots: int = 1, seed: int = 0,
            calibrate: bool = True) -> dict[str, Any]:
    """CZ between two S = 3/2 molecules (module doc).

    - ``mode="free"``: free evolution under the coupling; the static offsets are removed by
      virtual Z (the fidelity is taken up to local Z phases), so quasi-static noise is not
      refocused.
    - ``mode="echo"``: free t/2, two-tone pi on both centrals, free t/2, pi on both.

    ``calibrate``: the free time is tuned (noise-free) for the best fidelity. Without it,
    t = 1/(2J). ``sigma_hz``: rms quasi-static frequency noise per molecule, averaged over
    ``shots``."""
    t0 = 1.0 / (2.0 * abs(j_hz))
    if calibrate:
        from scipy.optimize import minimize_scalar

        def infid(x: float) -> float:
            u, _ = _cz_unitary(j_hz, delta_hz, dprime_hz, rabi_hz, mode, x * t0)
            return 1.0 - _projected_fidelity(u)[1]

        lo = 0.05 if mode == "echo" else 0.5
        res = minimize_scalar(infid, bounds=(lo, 1.5), method="bounded",
                              options={"xatol": 1e-5})
        t_free = float(res.x) * t0
    else:
        t_free = t0
    rng = np.random.default_rng(seed)
    u0, _ = _cz_unitary(j_hz, delta_hz, dprime_hz, rabi_hz, mode, t_free)
    ref = _reference_frame(u0)  # calibrated once, without noise (virtual-Z frame)
    leaks, fids = [], []
    dur = 0.0
    for _ in range(shots):
        d1, d2 = (rng.normal(0, sigma_hz, 2) if sigma_hz > 0 else (0.0, 0.0))
        u, dur = _cz_unitary(j_hz, delta_hz, dprime_hz, rabi_hz, mode, t_free, d1, d2)
        lk, f = _projected_fidelity(u, ref)
        leaks.append(lk)
        fids.append(f)
    return {"mode": mode, "J_MHz": j_hz / 1e6, "Delta_MHz": delta_hz / 1e6,
            "Dprime_MHz": dprime_hz / 1e6, "rabi_MHz": rabi_hz / 1e6,
            "sigma_kHz": sigma_hz / 1e3, "t_free_over_ideal": t_free / t0,
            "duration_ns": dur * 1e9, "leakage": float(np.mean(leaks)),
            "infidelity": float(1 - np.mean(fids)), "infidelity_std": float(np.std(fids)),
            "flipflop_estimate": (j_hz / delta_hz) ** 2, "shots": shots}


# ------------------------------------------------------------------- 3. electron-nitrogen swap
def _molecule_h(isotope: str, b0_t: float, dprime_hz: float = D_HZ, quad_hz: float = 0.0
                ) -> tuple[ComplexArray, dict[str, ComplexArray]]:
    """Lab-frame Hamiltonian (Hz) of S = 3/2 x I (field along z, molecule axis along z)."""
    sz, sp, sm = spin_matrices(1.5)
    if isotope == "14N":
        iz, ip, im = spin_matrices(1.0)
        a, gn = A14_HZ, GAMMA_14N_HZ_T
    else:
        iz, ip, im = spin_matrices(0.5)
        a, gn = A15_HZ * (1 if GAMMA_15N_HZ_T > 0 else -1), GAMMA_15N_HZ_T
    ni = iz.shape[0]
    k = np.kron
    i4, ii = np.eye(4), np.eye(ni)
    sx, sy = (sp + sm) / 2, (sp - sm) / (2j)
    ix, iy = (ip + im) / 2, (ip - im) / (2j)
    h = (GAMMA_E_HZ_T * b0_t * k(sz, ii) + dprime_hz * k(sz @ sz - 1.25 * i4, ii)
         + a * (k(sz, iz) + k(sx, ix) + k(sy, iy)) - gn * b0_t * k(i4, iz)
         + quad_hz * k(i4, iz @ iz - (ni * ni - 1) / 12.0 * ii))
    ops = {"Sx": k(sx, ii), "Ix": k(i4, ix), "Sz": k(sz, ii), "Iz": k(i4, iz),
           "gn": np.array(gn)}
    return h, ops


def nuclear_rabi(isotope: str = "14N", b0_t: float = 0.34, m_s: float = 0.5,
                 m_i_pair: tuple[float, float] = (0.0, 1.0)) -> dict[str, Any]:
    """Nuclear transition (m_s; m_I pair) frequency and Rabi frequency per tesla of RF field
    (linear polarisation along x, rotating-wave), with the hyperfine enhancement from the
    exact eigenstates."""
    h, ops = _molecule_h(isotope, b0_t)
    w, v = np.linalg.eigh(h)
    sz_e = np.real(np.diag(v.conj().T @ ops["Sz"] @ v))
    iz_e = np.real(np.diag(v.conj().T @ ops["Iz"] @ v))

    def find(ms: float, mi: float) -> int:
        d = (sz_e - ms) ** 2 + (iz_e - mi) ** 2
        return int(np.argmin(d))

    a, b = find(m_s, m_i_pair[0]), find(m_s, m_i_pair[1])
    coupling = (GAMMA_E_HZ_T * ops["Sx"] - float(ops["gn"]) * ops["Ix"])
    me = abs(v[:, a].conj() @ coupling @ v[:, b])
    bare = abs(float(ops["gn"])) * abs(v[:, a].conj() @ ops["Ix"] @ v[:, b])
    # RWA: a linear field B1 cos(wt) gives Rabi = |<a|gamma.S|b>| B1 (Hz per T)
    return {"isotope": isotope, "B0_T": b0_t, "m_s": m_s, "m_I": m_i_pair,
            "f_MHz": abs(w[a] - w[b]) / 1e6, "rabi_Hz_per_T": float(me),
            "bare_rabi_Hz_per_T": float(bare), "enhancement": float(me / bare)}


def swap_budget(isotope: str = "14N", b0_t: float = 0.34, b1_t: float = 1e-3,
                t2_dd: float = 2.1e-3, mw_rabi_hz: float = 1.5e6) -> dict[str, Any]:
    """Duration and decoherence error of an electron-nitrogen SWAP (two selective RF pi pulses
    and one selective MW pi pulse; the electron carries the qubit for about half the time)."""
    nr = nuclear_rabi(isotope, b0_t)
    rabi_n = nr["rabi_Hz_per_T"] * b1_t
    t_rf = 1.0 / (2.0 * rabi_n)
    t_mw = 1.0 / (2.0 * mw_rabi_hz)
    t_swap = 2 * t_rf + t_mw
    return {"nuclear_rabi_kHz": rabi_n / 1e3, "t_rf_pi_us": t_rf * 1e6, "t_swap_us": t_swap * 1e6,
            "eps_decoherence": (t_swap / 2.0) / t2_dd, "B1_mT": b1_t * 1e3,
            "T2_dd_ms": t2_dd * 1e3, "enhancement": nr["enhancement"]}


# ------------------------------------------------------------------- 4. storage back-action
def storage_shift(isotope: str = "14N", b0_t: float = 0.34, j_hz: float = 6.5e6,
                  nonsecular_fraction: float = 1.0) -> dict[str, Any]:
    """Change of the stored nitrogen transition frequency (electron frozen in m_s = +1/2) when
    the NV changes state: the NV's dipolar field adds J m_NV (S_z + f S_x) to the molecule. The
    S_x part (non-secular, f ~ 1) tilts the electron's quantisation axis by about J / nu_e.
    Returns the shift per unit NV spin change and the phase acquired per 8 us dwell."""
    h, ops = _molecule_h(isotope, b0_t)

    def nuc_freq(field_hz: float) -> float:
        hh = h + field_hz * (ops["Sz"] + nonsecular_fraction * ops["Sx"])
        w, v = np.linalg.eigh(hh)
        sz_e = np.real(np.diag(v.conj().T @ ops["Sz"] @ v))
        iz_e = np.real(np.diag(v.conj().T @ ops["Iz"] @ v))
        a = int(np.argmin((sz_e - 0.5) ** 2 + (iz_e - 0.0) ** 2))
        b = int(np.argmin((sz_e - 0.5) ** 2 + (iz_e - (1.0 if isotope == "14N" else -0.5)) ** 2))
        return float(abs(w[a] - w[b]))

    f0 = nuc_freq(0.0)
    f1 = nuc_freq(j_hz)
    shift = abs(f1 - f0)
    dwell = 8.1e-6
    return {"J_MHz": j_hz / 1e6, "nuclear_f_MHz": f0 / 1e6, "shift_Hz": shift,
            "phase_per_dwell_rad": 2 * math.pi * shift * dwell}
