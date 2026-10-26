"""Single-molecule ququart model of N@C60-C9H8O for the room-temperature study (2026-10-20).

The full 12-level electron (S = 3/2) x 14N (I = 1) Hamiltonian at an arbitrary field direction,
before any reduction to a four-level electron subspace:

    H0 = nu_e S_z + S.D_lab.S + A S.I - gamma_n B0 I_z (+ P (I_z^2 - I(I+1)/3)),

with D_lab the zero-field-splitting (ZFS) tensor rotated into the frame z || B0.

**Measured inputs.**
- Source: Chen et al., ChemRxiv 2026, doi 10.26434/chemrxiv.15006604/v1, v1 preprint.
- Conditions: powder, 295 K, X band.
- Values:
  - g = 2.00165;
  - D = +17.17 MHz (sign from room-temperature ENDOR);
  - E = 0.39 MHz;
  - A(14N) = 15.86 MHz, isotropic;
  - ZFS principal axis along the addend.

**Not measured** (zero here, and flagged wherever they matter):
- the 14N quadrupole;
- hyperfine and g anisotropy;
- the 15N-labelled derivative. A(15N) = -22.25 MHz comes from the nuclear moment ratio.

**Contents.**
- ``Quartet``: the Hamiltonian at polar/azimuthal field angles (theta, phi) in the ZFS frame. It
  plugs into ``island_swap.Eigen`` and its pulse propagators.
- ``lines`` / ``crowding``: every transition with its S_x matrix element, the nearest drivable
  neighbour of each allowed line, and the Gaussian selective-pulse length for a crosstalk
  budget.
- ``lie_dimension`` and the control sets: dimension of the dynamical Lie algebra
  (controllability), for microwave-only, microwave + forbidden, and microwave + rf (ENDOR)
  control.
- The six electron coherences:
  - first-order sensitivities to field and ZFS noise;
  - the population-relaxation (T1, phonon) floor for two relaxation-operator models;
  - the order scaling implied by the measured single-, double- and triple-quantum times.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.realphys.island_swap import (
    ISOTOPES,
    MU_B_OVER_H,
    Eigen,
    mw_pulse_gaussian,
    spin_ops,
)

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]

G_MEAS = 2.00165
D_MEAS = 17.17e6
E_MEAS = 0.39e6
X_BAND_HZ = 9.6e9  # the pulsed spectrometer of Chen et al. (EPR100, 9.60 GHz)

# Measured room-temperature relaxation of the powder (Chen et al. 2026, 295 K, X band). The
# T1 values are the slow component of a biexponential inversion recovery on four transitions.
T1_RT_RANGE = (174e-6, 273e-6)
T2_HAHN_RT = 7.63e-6
T2_CPMG_RT = 38.2e-6
T2_DQ_RT = 3.68e-6  # Delta m_S = 2 coherence, m_I = +1 manifold
T2_TQ_RT = 2.27e-6  # Delta m_S = 3 ("cat") coherence, m_I = +1 manifold


def field_for(freq_hz: float = X_BAND_HZ, g: float = G_MEAS) -> float:
    """Resonance field (T) of a free g-factor electron at ``freq_hz``."""
    return freq_hz / (g * MU_B_OVER_H)


def zfs_lab(d_hz: float, e_hz: float, theta: float, phi: float) -> FloatArray:
    """Traceless ZFS tensor in the lab frame (z || B0), for B0 at polar angle theta and azimuth
    phi in the ZFS principal frame: D_mol = diag(-D/3 + E, -D/3 - E, 2D/3)."""
    st, ct, sp, cp = math.sin(theta), math.cos(theta), math.sin(phi), math.cos(phi)
    m = np.array([[ct * cp, ct * sp, -st],  # lab x in molecular coordinates
                  [-sp, cp, 0.0],  # lab y
                  [st * cp, st * sp, ct]])  # lab z = B0 direction
    d_mol = np.diag([-d_hz / 3 + e_hz, -d_hz / 3 - e_hz, 2 * d_hz / 3])
    return np.asarray(m @ d_mol @ m.T, dtype=np.float64)


@dataclass(frozen=True)
class Quartet:
    """N@C60-C9H8O, S = 3/2 x nitrogen, at field b0_t along (theta, phi) of the ZFS frame."""

    isotope: str = "14N"
    b0_t: float = field_for()
    theta: float = 0.0
    phi: float = 0.0
    g: float = G_MEAS
    d_hz: float = D_MEAS
    e_hz: float = E_MEAS
    quad_hz: float = 0.0

    def ops(self) -> dict[str, ComplexArray]:
        iso = ISOTOPES[self.isotope]
        sz, sx, sy = spin_ops(1.5)
        iz, ix, iy = spin_ops(iso["I"])
        ei = np.eye(iz.shape[0])
        e4 = np.eye(4)
        k = np.kron
        out = {"Sz": k(sz, ei), "Sx": k(sx, ei), "Sy": k(sy, ei), "Iz": k(e4, iz),
               "Ix": k(e4, ix), "Iy": k(e4, iy)}
        return {name: np.asarray(op, dtype=np.complex128) for name, op in out.items()}

    def h0(self, delta_e_hz: float = 0.0) -> ComplexArray:
        iso = ISOTOPES[self.isotope]
        o = self.ops()
        nu_e = self.g * MU_B_OVER_H * self.b0_t
        s = (o["Sx"], o["Sy"], o["Sz"])
        dl = zfs_lab(self.d_hz, self.e_hz, self.theta, self.phi)
        n = s[0].shape[0]
        h = (nu_e + delta_e_hz) * o["Sz"]
        for i, j in itertools.product(range(3), range(3)):
            if dl[i, j]:
                h = h + dl[i, j] * (s[i] @ s[j])
        h = h + iso["A"] * (o["Sz"] @ o["Iz"] + o["Sx"] @ o["Ix"] + o["Sy"] @ o["Iy"])
        h = h - iso["gamma"] * self.b0_t * o["Iz"]
        if self.quad_hz:
            i_n = iso["I"]
            h = h + self.quad_hz * (o["Iz"] @ o["Iz"] - i_n * (i_n + 1) / 3 * np.eye(n))
        return np.asarray(h, dtype=np.complex128)

    def rf_operator(self) -> ComplexArray:
        """gamma . S per tesla of a linear field along lab x (Hz / T)."""
        o = self.ops()
        gamma_n = ISOTOPES[self.isotope]["gamma"]
        return np.asarray(self.g * MU_B_OVER_H * o["Sx"] - gamma_n * o["Ix"])


# ------------------------------------------------------------------ transitions and crowding
@dataclass(frozen=True)
class Line:
    upper: int
    lower: int
    f_hz: float
    sx: float  # |<upper|S_x|lower>| (1.0 for the high-field central line, sqrt(3)/2 satellites)
    ms: tuple[float, float]
    mi: tuple[float, float]
    rf: float = 0.0  # |<upper|gamma_e S_x - gamma_n I_x|lower>| (Hz / T): drive strength per tesla

    @property
    def kind(self) -> str:
        dms = round(self.ms[0] - self.ms[1])
        dmi = round(self.mi[0] - self.mi[1])
        if abs(dms) == 1 and dmi == 0:
            return "allowed"
        if abs(dms) == 1:
            return "forbidden_nuclear"
        if dms == 0 and dmi != 0:
            return "nmr"
        return "multi_quantum"

    def label(self) -> str:
        return (f"({self.ms[1]:+.1f},{self.mi[1]:+.0f})->({self.ms[0]:+.1f},"
                f"{self.mi[0]:+.0f})")


def lines(eg: Eigen, min_sx: float = 1e-6, min_rf: float = 1e4) -> list[Line]:
    """Every transition of H0 with |<a|S_x|b>| >= min_sx, or (nuclear lines) with an rf matrix
    element >= min_rf Hz/T. Product-state labels come from expectation values; at X band they
    are within 1e-3 of half-integers."""
    out = []
    n = len(eg.w)
    for a in range(n):
        for b in range(n):
            if eg.w[a] <= eg.w[b]:
                continue
            amp = float(abs(eg.sx[a, b]))
            rf = float(abs(eg.rf[a, b]))
            dms = abs(eg.ms[a] - eg.ms[b])
            if amp < min_sx and not (dms < 0.5 and rf >= min_rf):
                continue
            out.append(Line(a, b, float(eg.w[a] - eg.w[b]), amp,
                            (round(2 * eg.ms[a]) / 2, round(2 * eg.ms[b]) / 2),
                            (round(2 * eg.mi[a]) / 2, round(2 * eg.mi[b]) / 2), rf))
    return sorted(out, key=lambda ln: ln.f_hz)


def gaussian_crosstalk(kappa: float, detuning_hz: float, length_s: float) -> float:
    """First-order off-resonant excitation probability of a spectator line (relative matrix
    element kappa) by a +-3 sigma Gaussian pi pulse of total length ``length_s``."""
    sigma = length_s / 6.0
    amp = (math.pi * kappa / 2) * math.exp(-((2 * math.pi * detuning_hz * sigma) ** 2) / 2)
    return amp**2


def selective_length(kappa: float, detuning_hz: float, eps: float = 1e-3) -> float:
    """Shortest +-3 sigma Gaussian pi pulse keeping the spectator excitation below eps."""
    pref = (math.pi * kappa / 2) ** 2
    if pref <= eps:
        return 0.0
    sigma = math.sqrt(math.log(pref / eps)) / (2 * math.pi * abs(detuning_hz))
    return 6.0 * sigma


def crowding(eg: Eigen, eps: float = 1e-3, min_sx: float = 1e-4) -> list[dict[str, Any]]:
    """For each allowed line: nearest drivable neighbour, and the selective Gaussian pi length
    that keeps the excitation of every other line below ``eps`` (first order)."""
    all_lines = lines(eg, min_sx)
    allowed = [ln for ln in all_lines if ln.kind == "allowed"]
    rows = []
    for t in allowed:
        best_len, limiting, nearest = 0.0, None, math.inf
        for s in all_lines:
            if (s.upper, s.lower) == (t.upper, t.lower):
                continue
            det = s.f_hz - t.f_hz
            nearest = min(nearest, abs(det))
            need = selective_length(s.sx / t.sx, det, eps) if det else math.inf
            if need > best_len:
                best_len, limiting = need, s
        rows.append({"line": t.label(), "f_hz": t.f_hz, "sx": t.sx,
                     "nearest_MHz": nearest / 1e6,
                     "limiting": limiting.label() if limiting else None,
                     "limiting_kind": limiting.kind if limiting else None,
                     "limiting_detuning_MHz": ((limiting.f_hz - t.f_hz) / 1e6
                                               if limiting else None),
                     "pi_length_us": best_len * 1e6})
    return rows


def pi_pulse_error(eg: Eigen, line: Line, length_s: float, steps: int = 1500) -> dict[str, float]:
    """Exact (rotating-wave, every Delta m_S = +-1 line of the 12-level system) Gaussian pi
    pulse on ``line``. Errors after the free virtual-Z (diagonal phase) correction:
    the average gate infidelity on all 12 levels, and the population left behind."""
    u = mw_pulse_gaussian(eg, line.f_hz, area=0.5 / line.sx, length=length_s, steps=steps)
    n = u.shape[0]
    perm = np.arange(n)
    perm[line.upper], perm[line.lower] = line.lower, line.upper
    w = u[perm, :]  # rows permuted: ideal pi = permutation x diagonal phases
    f_pro = float(np.sum(np.abs(np.diag(w)))) ** 2 / n**2
    f_avg = (n * f_pro + 1) / (n + 1)
    return {"infidelity": 1.0 - f_avg,
            "transfer_error": 1.0 - float(abs(u[line.lower, line.upper]) ** 2)}


# ---------------------------------------------------------------------- controllability
def lie_dimension(generators: list[ComplexArray], tol: float = 1e-8,
                  max_dim: int | None = None) -> int:
    """Dimension (over R) of the Lie algebra generated by the anti-Hermitian matrices i*G
    for the Hermitian ``generators``, by commutator closure with Gram-Schmidt."""
    n = generators[0].shape[0]
    cap = max_dim or n * n
    basis: list[FloatArray] = []
    mats: list[ComplexArray] = []

    def vec(m: ComplexArray) -> FloatArray:
        return np.concatenate([m.real.ravel(), m.imag.ravel()])

    def add(m: ComplexArray) -> bool:
        nrm0 = float(np.linalg.norm(m))
        if nrm0 == 0.0:
            return False
        v = vec(m) / nrm0
        for _ in range(2):
            for b in basis:
                v = v - (b @ v) * b
        nrm = float(np.linalg.norm(v))
        if nrm < tol:
            return False
        basis.append(v / nrm)
        half = n * n
        mats.append(np.asarray((v[:half] + 1j * v[half:]).reshape(n, n) / nrm))
        return True

    for g in generators:
        add(np.asarray(1j * g, dtype=np.complex128))
    i = 0
    while i < len(mats) and len(mats) < cap:
        for j in range(i):
            c = mats[i] @ mats[j] - mats[j] @ mats[i]
            add(np.asarray(c, dtype=np.complex128))
            if len(mats) >= cap:
                break
        i += 1
    return len(mats)


def tone_generators(eg: Eigen, picked: list[Line]) -> list[ComplexArray]:
    """Independent I and Q control of each picked transition (multi-tone AWG in the rotating
    frame, rotating-wave): X_ab and Y_ab with the true matrix elements."""
    n = len(eg.w)
    out = []
    for ln in picked:
        x = np.zeros((n, n), dtype=np.complex128)
        x[ln.upper, ln.lower] = ln.sx
        x[ln.lower, ln.upper] = ln.sx
        y = np.zeros((n, n), dtype=np.complex128)
        y[ln.upper, ln.lower] = 1j * ln.sx
        y[ln.lower, ln.upper] = -1j * ln.sx
        out += [x, y]
    return out


def control_sets(eg: Eigen) -> dict[str, dict[str, Any]]:
    """Lie-algebra dimension of the 12-level system for three hardware control sets (drift =
    the diagonal eigenenergies, i.e. free virtual-Z rotations, included in each).
    su(4)+su(4)+su(4) plus relative phases has dimension 3*15 + 2 = 47; u(12) has 144."""
    n = len(eg.w)
    all_lines = lines(eg, 1e-9, 1e4)
    drift = np.diag(eg.w - eg.w.mean()).astype(np.complex128) / 1e6
    phases = [np.diag((np.arange(n) == k).astype(float)).astype(np.complex128)
              for k in range(n)]
    allowed = [ln for ln in all_lines if ln.kind == "allowed"]
    forb = [ln for ln in all_lines if ln.kind == "forbidden_nuclear"]
    nmr = [ln for ln in all_lines if ln.kind == "nmr"]
    cases = {
        "microwave, allowed lines only": allowed,
        "microwave, allowed + forbidden (Delta m_I != 0) lines": allowed + forb,
        "microwave + rf (ENDOR) lines": allowed + nmr,
    }
    out = {}
    for name, picked in cases.items():
        gens = [drift, *phases, *tone_generators(eg, picked)]
        dim = lie_dimension(gens)
        mw = [ln.sx for ln in picked if ln.kind != "nmr"]
        rf = [ln.rf for ln in picked if ln.kind == "nmr"]
        out[name] = {"lie_dimension": dim, "lines": len(picked),
                     "weakest_microwave_sx": min(mw) if mw else None,
                     "weakest_rf_hz_per_T": min(rf) if rf else None}
    return out


def four_level_algebra(d_prime_hz: float, detuning_hz: float = 0.0) -> int:
    """Rotating-frame four-level electron model with one carrier (I and Q control of a single
    tone): drift detuning*S_z + D'(S_z^2 - 5/4), controls S_x, S_y. D' = 0 gives only spin
    rotations (su(2), dimension 3); D' != 0 gives su(4) (dimension 15) or u(4)."""
    sz, sx, sy = spin_ops(1.5)
    drift = (detuning_hz * sz + d_prime_hz * (sz @ sz - 1.25 * np.eye(4))) / 1e6
    return lie_dimension([np.asarray(drift, dtype=np.complex128), sx, sy])


# --------------------------------------------------------------------- the six coherences
COHERENCES = [(-1.5, -0.5), (-0.5, 0.5), (0.5, 1.5), (-1.5, 0.5), (-0.5, 1.5), (-1.5, 1.5)]


def coherence_table() -> list[dict[str, Any]]:
    """First-order sensitivities of each electron coherence |m><m'|: to a field fluctuation
    (proportional to Delta m) and to a ZFS fluctuation delta D (Delta(m^2))."""
    rows = []
    for m, mp in COHERENCES:
        rows.append({"coherence": f"{m:+.1f} <-> {mp:+.1f}", "order": round(mp - m),
                     "field_sensitivity": mp - m, "zfs_sensitivity": mp**2 - m**2})
    return rows


def rate_matrix(model: str, w1: float = 1.0, w2: float = 1.0) -> FloatArray:
    """4x4 population rate matrix W[i, j] = rate i -> j (high-temperature limit, equal up and
    down rates) for m = (-3/2, -1/2, +1/2, +3/2).

    - ``rank1``: a fluctuating field coupling to S_x, S_y (|Delta m| = 1, rates
      proportional to |<m+1|S+|m>|^2; the operator used by Brown et al. 2011).
    - ``rank2``: a fluctuating ZFS (librations / phonon modulation of D), |Delta m| = 1 through
      {S_z, S_+-} and |Delta m| = 2 through S_+-^2, weights w1, w2.
    """
    m = np.array([-1.5, -0.5, 0.5, 1.5])
    s = 1.5
    w = np.zeros((4, 4))
    for i, j in itertools.product(range(4), range(4)):
        if i == j:
            continue
        dm = m[j] - m[i]
        lo = min(m[i], m[j])
        if model == "rank1" and abs(dm) == 1:
            w[i, j] = w1 * (s * (s + 1) - lo * (lo + 1))
        elif model == "rank2" and abs(dm) == 1:
            w[i, j] = w1 * (2 * lo + 1) ** 2 * (s * (s + 1) - lo * (lo + 1))
        elif model == "rank2" and abs(dm) == 2:
            a = (s * (s + 1) - lo * (lo + 1)) * (s * (s + 1) - (lo + 1) * (lo + 2))
            w[i, j] = w2 * a
    return w


def slowest_rate(w: FloatArray) -> float:
    """Smallest nonzero population-recovery rate (the slow component of inversion recovery)."""
    gen = w.T - np.diag(w.sum(axis=1))
    ev = np.sort(-np.real(np.linalg.eigvals(gen)))
    return float(ev[ev > 1e-12 * ev.max()][0])


def t1_floor(model: str, t1_s: float, w2_over_w1: float = 1.0) -> list[dict[str, Any]]:
    """Coherence lifetimes allowed by population relaxation alone, with the rate matrix scaled
    so that its slowest recovery rate equals 1/T1 (the measured slow component).
    Gamma(m, m') = (sum of out-rates of m + of m') / 2 (Redfield, no pure dephasing)."""
    w = rate_matrix(model, 1.0, w2_over_w1)
    w *= (1.0 / t1_s) / slowest_rate(w)
    out_rate = w.sum(axis=1)
    idx = {-1.5: 0, -0.5: 1, 0.5: 2, 1.5: 3}
    rows = []
    for m, mp in COHERENCES:
        g = 0.5 * (out_rate[idx[m]] + out_rate[idx[mp]])
        rows.append({"coherence": f"{m:+.1f} <-> {mp:+.1f}", "order": round(mp - m),
                     "t_floor_us": 1e6 / g})
    return rows


def order_scaling(t_sq: float = T2_HAHN_RT, t_dq: float = T2_DQ_RT,
                  t_tq: float = T2_TQ_RT) -> dict[str, float]:
    """Exponent alpha in T(k) = T(1) k^-alpha implied by the measured single-, double- and
    triple-quantum decay times. alpha = 1 for slow (quasi-static or dilute-bath) field noise,
    alpha = 2 for fast (Markovian) field noise; ZFS noise would spare the Delta(m^2) = 0 cat."""
    return {"alpha_from_DQ": math.log(t_sq / t_dq) / math.log(2.0),
            "alpha_from_TQ": math.log(t_sq / t_tq) / math.log(3.0)}


# ------------------------------------------------------------------------ clock transitions
def clock_transitions(theta: float, b_min: float = 0.2e-3, b_max: float = 30e-3,
                      step: float = 0.01e-3, min_sx: float = 0.1) -> list[dict[str, Any]]:
    """Field-insensitive points (df/dB = 0) of the 12-level spectrum between b_min and b_max,
    for transitions with |<a|S_x|b>| >= min_sx (perpendicular-mode drivable). Levels are
    tracked by energy index (avoided crossings make the curves smooth; a true crossing gives a
    kink, which is rejected by requiring a smooth second derivative). Reports the curvature and
    the first-order sensitivity to D and E (the zero-field-splitting noise that a magnetic
    clock transition does not remove)."""
    bs = np.arange(b_min, b_max, step)

    def spectrum(b: float, d: float = D_MEAS, e: float = E_MEAS) -> tuple[FloatArray, Any]:
        eg = Eigen(Quartet(b0_t=b, theta=theta, d_hz=d, e_hz=e))
        return eg.w, eg

    w_all = np.array([spectrum(b)[0] for b in bs])
    n = w_all.shape[1]
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            f = w_all[:, b] - w_all[:, a]
            df = np.gradient(f, bs)
            d2 = np.gradient(df, bs)
            idx = np.flatnonzero(np.sign(df[:-1]) != np.sign(df[1:]))
            for i in (int(x) for x in idx):
                if i < 2 or i > len(bs) - 3:
                    continue
                if np.max(np.abs(np.diff(d2[i - 2:i + 3]))) > 5 * abs(d2[i]) + 1e-3:
                    continue  # kink (true crossing), not a smooth extremum
                b0 = float(bs[i] - df[i] * (bs[i + 1] - bs[i]) / (df[i + 1] - df[i]))
                w0, eg = spectrum(b0)
                sx = float(abs(eg.sx[b, a]))
                if sx < min_sx:
                    continue
                wd, _ = spectrum(b0, d=D_MEAS + 1e3)
                we, _ = spectrum(b0, e=E_MEAS + 1e3)
                out.append({"B_mT": b0 * 1e3, "f_MHz": float(w0[b] - w0[a]) / 1e6,
                            "curvature_MHz_per_mT2": float(d2[i]) / 1e6 * 1e-6,
                            "df_dD": float((wd[b] - wd[a]) - (w0[b] - w0[a])) / 1e3,
                            "df_dE": float((we[b] - we[a]) - (w0[b] - w0[a])) / 1e3,
                            "sx": sx, "levels": (a, b)})
    return out
