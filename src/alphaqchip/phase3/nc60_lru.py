"""A physically specified leakage detection and repair operation for S = 3/2 N@C60-derivative
registers at 5-10 K (Phase III, Part B2).

**The operation** ("dipolar-flag conditional satellite repair"): a flag spin F couples to the
target molecule T by the secular dipolar term J S_z^T S_z^F. Leakage of T means its electron is
in |+-3/2> instead of the qubit levels |+-1/2>. The steps are:
1. **F prepared** in a known reference state, or an ancilla molecule in |+1/2> after its reset.
   For the NV, the reference is |0> (optical, 5 K resonant initialisation) or, as recommended,
   |-1> (`nv_reference = -1`: that initialisation plus a pi pulse). With |-1>, the flag shifts
   T's lines by J during the whole operation. That detunes T from same-class neighbours and
   suppresses their resonant flip-flop in the long repair window: 0.9 % -> 1.8e-4 induced
   leakage with a parked neighbour at 25 nm (`scripts/phase3_nc60_lru.py`).
2. **Flag pulses.** Two Gaussian pi pulses on F at the transition frequencies F has when
   m_T = +3/2 and when m_T = -3/2. F's transition is shifted by J m_T, so the four lines (m_T =
   +-1/2, +-3/2) are J apart. F flips only if T has leaked.
3. **Repair pulses.** Gaussian pi pulses on T's satellite transitions (+3/2 <-> +1/2 and
   -3/2 <-> -1/2) at the frequencies they have when F is flipped. F's flip shifts T's lines by
   J, which makes the repair conditional on the flag.
4. **F read out** (the erasure flag for the decoder), **then reset** (optical for the NV; a
   measurement-based reset for an ancilla molecule).

A flag is not a reset: step 3 is what returns T. T returns in a random computational state, an
erasure at a known location when F is read.

**The exact model** (secular, rotating frames per species, Gaussian pulses, time-stepped):
- **T:** S = 3/2 with D' = 17.17 MHz along the field, and its 15N (A = 22.25 MHz, m_I known
  after the swap, here +1/2).
- **F:** the NV (S = 1, qubit 0 <-> -1) or a second molecule (S = 3/2, central transition).
- **S:** one same-class spectator molecule (S = 3/2), parked in |+3/2> or active. It couples to
  T with the full same-class form J[S_z S_z - (S+ S- + S- S+)/4] and to F with S_z S_z.
- **Noise:** quasi-static detuning of F (NV T2*) and of T and S (the 2H bath), averaged by
  Gauss-Hermite quadrature.

**Outputs:** detection probability; false-positive and false-negative probabilities; repair
success; the repair-induced error on a non-leaked qubit (leakage it creates, process fidelity
with the deterministic phases calibrated out); spectator disturbance; and the added time.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm

ComplexArray = npt.NDArray[np.complex128]
TWO_PI = 2.0 * math.pi
J0_HZ_NM3 = 52.04e6
D_PRIME = 17.17e6
A15 = 22.25e6


def spin(s: float) -> tuple[ComplexArray, ComplexArray, ComplexArray]:
    m = np.arange(s, -s - 1, -1)
    d = len(m)
    sz = np.diag(m).astype(complex)
    sp = np.zeros((d, d), dtype=complex)
    for k in range(1, d):
        sp[k - 1, k] = math.sqrt(s * (s + 1) - m[k] * (m[k] + 1))
    return sz, sp, sp.conj().T


@dataclass(frozen=True)
class LRUConfig:
    flag: str = "nv"  # "nv" or "molecule"
    nv_reference: float = 0.0  # NV flag reference state: 0 (flips to -1) or -1 (flips to 0)
    r_tf_nm: float = 4.0  # target-flag distance
    r_ts_nm: float = 25.0  # target-spectator (same class) distance
    r_sf_nm: float = 25.0  # spectator-flag distance
    angular_tf: float = 1.0  # (1 - 3 cos^2 theta) / 2 factors relative to the axis-free J0
    spectator: str = "parked"  # "parked" (|+3/2>) or "active" (|+1/2>) or "none"
    flag_widths: float = 3.0  # Gaussian pulse length in units of 1/J (sigma ~ len/5)
    repair_widths: float = 3.0
    sigma_flag_hz: float = 80e3  # NV quasi-static (T2* ~ 2.8 us) or molecule (12.6 kHz)
    sigma_mol_hz: float = 12.6e3
    t_flag_readout: float = 206e-6  # majority NV readout (Phase II readout audit)
    p_flag_readout: float = 0.0049
    t_reset: float = 5e-6

    @property
    def j_tf(self) -> float:
        return self.angular_tf * J0_HZ_NM3 / self.r_tf_nm**3


class System:
    """T (S = 3/2 x 15N) x F (NV or S = 3/2) x S (S = 3/2): operators and the static
    Hamiltonian in the rotating frames (T at its central line with m_I = +1/2, F at its
    qubit line, S like T)."""

    def __init__(self, cfg: LRUConfig):
        self.cfg = cfg
        self.dt_ = 4
        self.dn = 2
        self.df = 3 if cfg.flag == "nv" else 4
        self.ds = 1 if cfg.spectator == "none" else 4
        tz, tp, tm = spin(1.5)
        iz, _, _ = spin(0.5)
        if cfg.flag == "nv":
            fz, fp, fm = spin(1.0)
        else:
            fz, fp, fm = spin(1.5)
        if self.ds == 4:
            sz, sp, sm = spin(1.5)
        else:
            sz = sp = sm = np.zeros((1, 1), dtype=np.complex128)
        dims = [self.dt_, self.dn, self.df, self.ds]

        def emb(op: ComplexArray, k: int) -> ComplexArray:
            out = np.array([[1.0 + 0j]])
            for j, dj in enumerate(dims):
                out = np.kron(out, op if j == k else np.eye(dj))
            return out

        self.dim = int(np.prod(dims))
        self.Tz, self.Tp, self.Tm = emb(tz, 0), emb(tp, 0), emb(tm, 0)
        self.Iz = emb(iz, 1)
        self.Fz, self.Fp, self.Fm = emb(fz, 2), emb(fp, 2), emb(fm, 2)
        if self.ds == 4:
            self.Sz, self.Sp, self.Sm = emb(sz, 3), emb(sp, 3), emb(sm, 3)
        j_tf = cfg.j_tf
        j_ts = J0_HZ_NM3 / cfg.r_ts_nm**3
        j_sf = J0_HZ_NM3 / cfg.r_sf_nm**3
        h = D_PRIME * (self.Tz @ self.Tz) + A15 * (self.Tz @ self.Iz) - A15 * 0.5 * self.Tz
        if cfg.flag == "nv":
            # NV in the frame of its 0 <-> -1 line: D Sz^2 + gamma B Sz -> keep only the
            # splitting of +1 (far away: a large offset suppresses it)
            h = h + 2.0e9 * (self.Fz @ self.Fz + self.Fz) / 2.0
        else:
            h = h + D_PRIME * (self.Fz @ self.Fz)
        h = h + j_tf * (self.Tz @ self.Fz)
        if self.ds == 4:
            h = h + D_PRIME * (self.Sz @ self.Sz)
            h = h + j_ts * (self.Tz @ self.Sz - 0.25 * (self.Tp @ self.Sm + self.Tm @ self.Sp))
            h = h + j_sf * (self.Sz @ self.Fz)
        self.h0 = h

    # ----------------------------------------------------------------- basis states
    def index(self, m_t: float, m_i: float, m_f: float, m_s: float) -> int:
        it = round(1.5 - m_t)
        ii = round(0.5 - m_i)
        jf = round((1.0 if self.df == 3 else 1.5) - m_f)
        js = 0 if self.ds == 1 else round(1.5 - m_s)
        return ((it * self.dn + ii) * self.df + jf) * self.ds + js

    def ket(self, m_t: float, m_f: float, m_s: float, m_i: float = 0.5) -> ComplexArray:
        v = np.zeros(self.dim, dtype=complex)
        v[self.index(m_t, m_i, m_f, m_s)] = 1.0
        return v

    def energy(self, m_t: float, m_f: float, m_s: float, m_i: float = 0.5) -> float:
        i = self.index(m_t, m_i, m_f, m_s)
        return float(np.real(self.h0[i, i]))


def flag_states(cfg: LRUConfig) -> tuple[float, float]:
    """(reference, flagged) levels of the flag spin."""
    if cfg.flag == "nv":
        return (0.0, -1.0) if cfg.nv_reference == 0.0 else (-1.0, 0.0)
    return 0.5, -0.5


def gaussian_pulse(sysm: System, h_static: ComplexArray, drive_p: ComplexArray, f_hz: float,
                   area: float, length: float, steps: int) -> ComplexArray:
    """Time-stepped Gaussian pulse (envelope over +-2.5 sigma) at frequency f_hz in the frame
    of the driven species: H(t) = H0 + w(t) (e^{-i 2 pi f t} S+ + h.c.)/2, scaled to
    ``area`` (the rotation angle of a transition with matrix element 1)."""
    # resolve the drive: at least 16 steps per period of the drive frequency
    steps = max(steps, math.ceil(abs(f_hz) * length * 16))
    x = np.linspace(-2.5, 2.5, steps)
    env = np.exp(-x * x / 2.0)
    dt = length / steps
    amp = area / (TWO_PI * float(np.sum(env)) * dt)
    u = np.eye(sysm.dim, dtype=complex)
    t = 0.0
    for e in env:
        ph = np.exp(-1j * TWO_PI * f_hz * (t + dt / 2))
        hd = 0.5 * amp * e * (ph * drive_p + np.conj(ph) * drive_p.conj().T)
        u = np.asarray(expm(-1j * TWO_PI * (h_static + hd) * dt)) @ u
        t += dt
    return u


def lru_unitary(cfg: LRUConfig, det_f: float = 0.0, det_t: float = 0.0, det_s: float = 0.0,
                steps: int = 240) -> tuple[ComplexArray, System, dict[str, Any]]:
    """The coherent part (flag pulses + repair pulses) of the operation for given quasi-static
    detunings. Pulse frequencies are calibrated from the noiseless energies."""
    sysm = System(cfg)
    h = sysm.h0 + det_f * sysm.Fz + det_t * sysm.Tz
    if sysm.ds == 4:
        h = h + det_s * sysm.Sz
    m_s = {"parked": 1.5, "active": 0.5, "none": 0.0}[cfg.spectator]
    j = abs(cfg.j_tf)
    t_flag = cfg.flag_widths / j
    t_rep = cfg.repair_widths / j
    # F transition frequencies with T in +-3/2 (F qubit line: NV 0 -> -1; molecule +1/2 -> -1/2)
    fa, fb = flag_states(cfg)
    # the flag transition fa -> fb: lowering if fb < fa (m = +1, 0, -1 ordering), else raising
    f_drive = sysm.Fm if fb < fa else sysm.Fp
    freqs_flag = [sysm.energy(mt, fb, m_s) - sysm.energy(mt, fa, m_s) for mt in (1.5, -1.5)]
    # matrix element of F's transition: NV |<-1|S-|0>| = sqrt2, molecule central = 2
    me_f = math.sqrt(2.0) if cfg.flag == "nv" else 2.0
    u = np.eye(sysm.dim, dtype=complex)
    for f in freqs_flag:
        u = gaussian_pulse(sysm, h, f_drive, f, math.pi / me_f, t_flag, steps) @ u
    # T satellite transitions with F flipped: +3/2 -> +1/2 (lowering) and -3/2 -> -1/2 (raising)
    f_up = sysm.energy(0.5, fb, m_s) - sysm.energy(1.5, fb, m_s)
    f_dn = sysm.energy(-0.5, fb, m_s) - sysm.energy(-1.5, fb, m_s)
    me_sat = math.sqrt(3.0)
    u = gaussian_pulse(sysm, h, sysm.Tm, f_up, math.pi / me_sat, t_rep, steps) @ u
    u = gaussian_pulse(sysm, h, sysm.Tp, f_dn, math.pi / me_sat, t_rep, steps) @ u
    timing = {"t_flag_pulses_s": 2 * t_flag, "t_repair_pulses_s": 2 * t_rep,
              "j_tf_hz": cfg.j_tf, "freqs_flag_hz": freqs_flag, "f_repair_hz": [f_up, f_dn]}
    return u, sysm, timing


def characterise(cfg: LRUConfig, gh: int = 5, steps: int = 240) -> dict[str, Any]:
    """Detection, false positive / negative, repair success, induced leakage and qubit process
    fidelity (non-leaked input), spectator disturbance, averaged over quasi-static detunings."""
    xs, ws = np.polynomial.hermite_e.hermegauss(gh)
    ws = ws / ws.sum()
    m_s = {"parked": 1.5, "active": 0.5, "none": 0.0}[cfg.spectator]
    fa, fb = flag_states(cfg)
    acc = {"p_flag_given_leak": 0.0, "p_repaired": 0.0, "p_flag_given_ok": 0.0,
           "p_leak_induced": 0.0, "qubit_fidelity": 0.0, "spectator_disturbance": 0.0}
    timing: dict[str, Any] = {}
    for xf, wf in zip(xs, ws, strict=True):
        for xt, wt in zip(xs, ws, strict=True):
            w = wf * wt
            u, sysm, timing = lru_unitary(cfg, det_f=cfg.sigma_flag_hz * xf,
                                          det_t=cfg.sigma_mol_hz * xt,
                                          det_s=cfg.sigma_mol_hz * xt, steps=steps)
            flag_proj = np.zeros(sysm.dim)
            f_levels = (1.0, 0.0, -1.0) if sysm.df == 3 else (1.5, 0.5, -0.5, -1.5)
            comp = np.zeros(sysm.dim)
            for mt in (1.5, 0.5, -0.5, -1.5):
                for mi in (0.5, -0.5):
                    for msx in ((1.5, 0.5, -0.5, -1.5) if sysm.ds == 4 else (0.0,)):
                        flag_proj[sysm.index(mt, mi, fb, msx)] = 1.0
                        if abs(mt) < 1:
                            for mf in f_levels:
                                comp[sysm.index(mt, mi, mf, msx)] = 1.0
            # leaked inputs
            pf = pr = 0.0
            for mt in (1.5, -1.5):
                out = u @ sysm.ket(mt, fa, m_s)
                pr_ = float(np.sum(np.abs(out) ** 2 * comp))
                pf += 0.5 * float(np.sum(np.abs(out) ** 2 * flag_proj))
                pr += 0.5 * pr_
            # non-leaked input: the qubit (+1/2, -1/2) superpositions
            i_up, i_dn = sysm.index(0.5, 0.5, fa, m_s), sysm.index(-0.5, 0.5, fa, m_s)
            blk = u[np.ix_([i_up, i_dn], [i_up, i_dn])]
            # induced leakage / flag from |+1/2> and |-1/2>
            pfo = pli = 0.0
            for i in (i_up, i_dn):
                out = u[:, i]
                pfo += 0.5 * float(np.sum(np.abs(out) ** 2 * flag_proj))
                pli += 0.5 * float(np.sum(np.abs(out) ** 2 * (1 - comp)))
            # process fidelity of the qubit block with its diagonal phases calibrated out
            ph = np.diag(np.exp(-1j * np.angle(np.diag(blk))))
            fid = float(abs(np.trace(ph @ blk)) ** 2 / 4.0)
            # spectator: parked |+3/2> stays (unshelving probability)
            sd = 0.0
            if sysm.ds == 4:
                out = u @ sysm.ket(0.5, fa, m_s)
                keep = np.zeros(sysm.dim)
                for mt in (1.5, 0.5, -0.5, -1.5):
                    for mi in (0.5, -0.5):
                        for mf in ((1.0, 0.0, -1.0) if sysm.df == 3 else (1.5, 0.5, -0.5, -1.5)):
                            keep[sysm.index(mt, mi, mf, m_s)] = 1.0
                sd = 1.0 - float(np.sum(np.abs(out) ** 2 * keep))
            for k, v in (("p_flag_given_leak", pf), ("p_repaired", pr),
                         ("p_flag_given_ok", pfo), ("p_leak_induced", pli),
                         ("qubit_fidelity", fid), ("spectator_disturbance", sd)):
                acc[k] += w * v
    pro = cfg.p_flag_readout
    detection = acc["p_flag_given_leak"] * (1 - pro) + (1 - acc["p_flag_given_leak"]) * pro
    false_pos = acc["p_flag_given_ok"] * (1 - pro) + (1 - acc["p_flag_given_ok"]) * pro
    t_total = timing["t_flag_pulses_s"] + timing["t_repair_pulses_s"] + cfg.t_flag_readout \
        + cfg.t_reset
    return {**acc, "detection_probability": detection, "false_negative": 1 - detection,
            "false_positive": false_pos, "repair_success": acc["p_repaired"],
            "repair_induced_error": 1 - acc["qubit_fidelity"] + acc["p_leak_induced"],
            "added_time_s": t_total, "added_time_coherent_s": t_total - cfg.t_flag_readout,
            **timing, "config": cfg.__dict__}


def scan(base: LRUConfig, **variations: list[Any]) -> list[dict[str, Any]]:
    out = []
    for key, values in variations.items():
        for v in values:
            out.append({"vary": key, "value": v, **characterise(replace(base, **{key: v}))})
    return out
