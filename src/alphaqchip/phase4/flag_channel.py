"""The complete channel of the Phase III leakage repair (Phase IV, Task 1).

Phase III (`alphaqchip.phase3.nc60_lru.characterise`) evaluated the repair with three
simplifications that this module removes:
1. **The flag always started in its pure reference state.** Here every initial flag level is
   propagated: reference, flagged (a residual from an imperfect reset) and the other levels
   (NV +1; molecule +-3/2).
2. **The random quasi-static phase was calibrated out per noise realisation**
   (``ph = diag(exp(-i angle(diag(blk))))`` inside the noise loop). An experiment can only
   remove the deterministic phase, measured once. Here the reference is the noise-free
   unitary, and the qubit process fidelity is averaged over the noise.
3. **The flag was never reset.** Here the reset is an explicit channel: the NV by optical
   pumping (Robledo 2011: 0.3 +- 0.1 % preparation error at 8.6 K), the molecular flag by
   an NV-mediated conditional reset (simulated with the same exact few-body dynamics), or
   by measurement and feed-forward (Protocol B).

**Optional echo:** a pi pulse on the target's central transition between the flag pulses and
the repair pulses, and another at the end. With equal flag and repair durations, the
target's static detuning cancels, and the net qubit operation is the identity.

**Output** of ``transfer_table``: for each initial (target, flag) class, the joint probability
of the final (target leaked or not, flag class), and the qubit process fidelity with the flag
and spectator traced out. These are the inputs of the island sampler's per-molecule Markov
model (``island_sampler``) and of the repeated-cycle simulation (``repeated_cycles``).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.phase3.nc60_lru import (
    J0_HZ_NM3,
    LRUConfig,
    System,
    flag_states,
    gaussian_pulse,
    spin,
)

ComplexArray = npt.NDArray[np.complex128]
TWO_PI = 2.0 * math.pi
T_LEVELS = (1.5, 0.5, -0.5, -1.5)
COMP = (0.5, -0.5)
LEAK = (1.5, -1.5)


def flag_levels(sysm: System) -> tuple[float, ...]:
    return (1.0, 0.0, -1.0) if sysm.df == 3 else (1.5, 0.5, -0.5, -1.5)


def flag_class(cfg: LRUConfig, m_f: float) -> str:
    fa, fb = flag_states(cfg)
    if abs(m_f - fa) < 1e-9:
        return "ref"
    if abs(m_f - fb) < 1e-9:
        return "flagged"
    return "other"


def lru_unitary_full(cfg: LRUConfig, det_f: float = 0.0, det_t: float = 0.0,
                     det_s: float = 0.0, echo: bool = False, t_echo: float = 0.4e-6,
                     steps: int = 240) -> tuple[ComplexArray, System, dict[str, Any]]:
    """The coherent repair (as in Phase III) with an optional echo on the target's central
    transition: flag pulses -> pi -> repair pulses -> pi. Pulse frequencies are calibrated
    from the noise-free energies with the flag in its reference state."""
    sysm = System(cfg)
    h = sysm.h0 + det_f * sysm.Fz + det_t * sysm.Tz
    if sysm.ds == 4:
        h = h + det_s * sysm.Sz
    m_s = {"parked": 1.5, "active": 0.5, "none": 0.0}[cfg.spectator]
    j = abs(cfg.j_tf)
    t_flag = cfg.flag_widths / j
    t_rep = cfg.repair_widths / j
    fa, fb = flag_states(cfg)
    f_drive = sysm.Fm if fb < fa else sysm.Fp
    freqs_flag = [sysm.energy(mt, fb, m_s) - sysm.energy(mt, fa, m_s) for mt in LEAK]
    me_f = math.sqrt(2.0) if cfg.flag == "nv" else 2.0
    u = np.eye(sysm.dim, dtype=complex)
    for f in freqs_flag:
        u = gaussian_pulse(sysm, h, f_drive, f, math.pi / me_f, t_flag, steps) @ u
    f_central = sysm.energy(-0.5, fa, m_s) - sysm.energy(0.5, fa, m_s)
    if echo:
        u = gaussian_pulse(sysm, h, sysm.Tm, f_central, math.pi / 2.0, t_echo, steps) @ u
    f_up = sysm.energy(0.5, fb, m_s) - sysm.energy(1.5, fb, m_s)
    f_dn = sysm.energy(-0.5, fb, m_s) - sysm.energy(-1.5, fb, m_s)
    me_sat = math.sqrt(3.0)
    u = gaussian_pulse(sysm, h, sysm.Tm, f_up, math.pi / me_sat, t_rep, steps) @ u
    u = gaussian_pulse(sysm, h, sysm.Tp, f_dn, math.pi / me_sat, t_rep, steps) @ u
    if echo:
        u = gaussian_pulse(sysm, h, sysm.Tm, f_central, math.pi / 2.0, t_echo, steps) @ u
    t_coh = 2 * t_flag + 2 * t_rep + (2 * t_echo if echo else 0.0)
    timing = {"t_flag_pulses_s": 2 * t_flag, "t_repair_pulses_s": 2 * t_rep,
              "t_echo_s": 2 * t_echo if echo else 0.0, "t_coherent_pulses_s": t_coh,
              "j_tf_hz": cfg.j_tf}
    return u, sysm, timing


@dataclass(frozen=True)
class ChannelSpec:
    cfg: LRUConfig
    echo: bool = False
    gh: int = 5
    steps: int = 240


def _classify(sysm: System, cfg: LRUConfig) -> tuple[dict[str, npt.NDArray[np.float64]],
                                                     npt.NDArray[np.float64]]:
    """Projectors (as 0/1 vectors over the basis) for the flag classes and the target-leaked
    set, summed over the nitrogen and spectator."""
    ms_levels = (1.5, 0.5, -0.5, -1.5) if sysm.ds == 4 else (0.0,)
    fcls: dict[str, npt.NDArray[np.float64]] = {k: np.zeros(sysm.dim)
                                                  for k in ("ref", "flagged", "other")}
    leaked = np.zeros(sysm.dim)
    for mt in T_LEVELS:
        for mi in (0.5, -0.5):
            for mf in flag_levels(sysm):
                for msx in ms_levels:
                    i = sysm.index(mt, mi, mf, msx)
                    fcls[flag_class(cfg, mf)][i] = 1.0
                    if abs(mt) > 1:
                        leaked[i] = 1.0
    return fcls, leaked


def transfer_table(spec: ChannelSpec) -> dict[str, Any]:
    """Joint P(target leaked after, flag class after | target class before, flag level before)
    and the qubit process fidelity (flag, spectator and nitrogen traced out) for every initial
    flag level, averaged over quasi-static detunings of flag, target and spectator.

    The process fidelity is relative to the noise-free unitary's qubit block (its
    deterministic phases), not to a per-realisation calibration."""
    cfg = spec.cfg
    xs, ws = np.polynomial.hermite_e.hermegauss(spec.gh)
    ws = ws / ws.sum()
    m_s = {"parked": 1.5, "active": 0.5, "none": 0.0}[cfg.spectator]
    u0, sysm, timing = lru_unitary_full(cfg, echo=spec.echo, steps=spec.steps)
    fcls, leaked = _classify(sysm, cfg)
    f_init = flag_levels(sysm)
    ms_out = (1.5, 0.5, -0.5, -1.5) if sysm.ds == 4 else (0.0,)
    # deterministic qubit phases from the noise-free unitary, flag in reference
    fa, _ = flag_states(cfg)
    i_up, i_dn = sysm.index(0.5, 0.5, fa, m_s), sysm.index(-0.5, 0.5, fa, m_s)
    blk0 = u0[np.ix_([i_up, i_dn], [i_up, i_dn])]
    v0 = np.diag(np.exp(1j * np.angle(np.diag(blk0))))
    table: dict[str, dict[str, float]] = {}
    fid: dict[str, float] = {}
    fid_cal: dict[str, float] = {}
    for mf0 in f_init:
        cls0 = flag_class(cfg, mf0)
        key0 = f"{cls0}:{mf0:+.1f}"
        for tcls in ("comp", "leak"):
            table[f"{tcls}|{key0}"] = {f"{lk}|{fc}": 0.0 for lk in ("ok", "leaked")
                                        for fc in ("ref", "flagged", "other")}
        fid[key0] = 0.0
        fid_cal[key0] = 0.0
    for xf, wf in zip(xs, ws, strict=True):
        for xt, wt in zip(xs, ws, strict=True):
            w = wf * wt
            u, _, _ = lru_unitary_full(cfg, det_f=cfg.sigma_flag_hz * xf,
                                       det_t=cfg.sigma_mol_hz * xt,
                                       det_s=cfg.sigma_mol_hz * xt, echo=spec.echo,
                                       steps=spec.steps)
            for mf0 in f_init:
                key0 = f"{flag_class(cfg, mf0)}:{mf0:+.1f}"
                for tcls, tlevels in (("comp", COMP), ("leak", LEAK)):
                    acc = table[f"{tcls}|{key0}"]
                    for mt in tlevels:
                        p = np.abs(u[:, sysm.index(mt, 0.5, mf0, m_s)]) ** 2
                        for fc, proj in fcls.items():
                            pl = float(np.sum(p * proj * leaked))
                            po = float(np.sum(p * proj * (1 - leaked)))
                            acc[f"leaked|{fc}"] += w * 0.5 * pl
                            acc[f"ok|{fc}"] += w * 0.5 * po
                # qubit process fidelity, everything else traced out
                cols = [sysm.index(0.5, 0.5, mf0, m_s), sysm.index(-0.5, 0.5, mf0, m_s)]
                f_pro = 0.0
                f_pro_cal = 0.0
                for mi in (0.5, -0.5):
                    for mf in flag_levels(sysm):
                        for msx in ms_out:
                            rows = [sysm.index(0.5, mi, mf, msx), sysm.index(-0.5, mi, mf, msx)]
                            k = u[np.ix_(rows, cols)]
                            f_pro += abs(np.trace(v0.conj().T @ k)) ** 2 / 4.0
                            # Phase III-style: phases calibrated per realisation (diagonal only)
                            ph = np.diag(np.exp(-1j * np.angle(np.diag(k) + 1e-300)))
                            f_pro_cal += abs(np.trace(ph @ k)) ** 2 / 4.0
                fid[key0] += w * f_pro
                fid_cal[key0] += w * f_pro_cal
    return {"table": table, "process_fidelity": fid,
            "process_fidelity_per_realisation_calibrated": fid_cal,
            "timing": timing, "echo": spec.echo, "config": cfg.__dict__}


# ------------------------------------------------------------------------- resets


def nv_reset(eps_init: float = 3e-3, eps_pi: float = 1e-3, reference: float = -1.0,
             p_nv0: float = 0.0) -> dict[str, float]:
    """Post-reset NV level distribution: optical pumping into 0 with preparation error
    ``eps_init`` (Robledo 2011: 0.3 +- 0.1 %, split evenly into +-1), then a pi pulse 0 -> -1
    if the reference is -1. ``p_nv0``: probability that the NV is left in NV0 (no spin
    flag; treated as an inert flag)."""
    p = {1.0: eps_init / 2, 0.0: 1 - eps_init, -1.0: eps_init / 2}
    if reference == -1.0:
        p0, pm = p[0.0], p[-1.0]
        p[-1.0] = p0 * (1 - eps_pi) + pm * eps_pi
        p[0.0] = pm * (1 - eps_pi) + p0 * eps_pi
    out = {f"{k:+.1f}": v * (1 - p_nv0) for k, v in p.items()}
    out["nv0"] = p_nv0
    return out


@dataclass(frozen=True)
class MolResetConfig:
    """NV-mediated conditional reset of a molecular flag F (S = 3/2, qubit +1/2 / -1/2) by its
    own NV (S = 1, levels 0 / -1) at distance r_nm: (1) NV initialised in 0; (2) selective NV
    pi (0 -> -1) at the NV frequency for m_F = -1/2 (flagged); (3) selective F pi (central
    transition) at the F frequency for m_NV = -1; (4) NV optical reset. The entropy leaves
    through the NV's optical cycle."""
    r_nf_nm: float = 4.0
    angular: float = 1.0
    sigma_nv_hz: float = 50e3
    sigma_mol_hz: float = 12.6e3
    widths: float = 2.0  # pulse length in units of 1 / J
    eps_nv_init: float = 3e-3
    t_nv_init: float = 2e-6
    steps: int = 240

    @property
    def j(self) -> float:
        return self.angular * J0_HZ_NM3 / self.r_nf_nm**3


def molecule_reset_channel(rc: MolResetConfig, gh: int = 5) -> dict[str, Any]:
    """P(F after | F before) for F in {+3/2, +1/2 (reference), -1/2 (flagged), -3/2}, averaged
    over NV and molecule quasi-static noise, with the imperfect NV initialisation."""
    from scipy.linalg import expm  # noqa: F401  (gaussian_pulse uses it)

    fz, fp, _ = spin(1.5)
    nz, _, nm = spin(1.0)
    d_prime = 17.17e6
    dims = (4, 3)

    def emb(op: ComplexArray, k: int) -> ComplexArray:
        out = np.kron(op, np.eye(3)) if k == 0 else np.kron(np.eye(4), op)
        return np.asarray(out, dtype=np.complex128)

    Fz, Fp = emb(fz, 0), emb(fp, 0)
    Nz, Nm = emb(nz, 1), emb(nm, 1)
    h0 = d_prime * Fz @ Fz + 2.0e9 * (Nz @ Nz + Nz) / 2.0 + rc.j * (Fz @ Nz)

    class _S:  # minimal stand-in for gaussian_pulse's interface
        dim = 12

    def idx(m_f: float, m_n: float) -> int:
        return round(1.5 - m_f) * 3 + round(1.0 - m_n)

    def energy(m_f: float, m_n: float) -> float:
        i = idx(m_f, m_n)
        return float(np.real(h0[i, i]))

    t_p = rc.widths / abs(rc.j)
    f_nv = energy(-0.5, -1.0) - energy(-0.5, 0.0)  # NV 0 -> -1 with F flagged
    # F -1/2 -> +1/2 with the NV in -1 (frequency = E_target - E_source)
    f_f = energy(0.5, -1.0) - energy(-0.5, -1.0)
    xs, ws = np.polynomial.hermite_e.hermegauss(gh)
    ws = ws / ws.sum()
    f_in = (1.5, 0.5, -0.5, -1.5)
    out = {f"{a:+.1f}": {f"{b:+.1f}": 0.0 for b in f_in} for a in f_in}
    nv_init = {0.0: 1 - rc.eps_nv_init, -1.0: rc.eps_nv_init / 2, 1.0: rc.eps_nv_init / 2}
    for xn, wn in zip(xs, ws, strict=True):
        for xm, wm in zip(xs, ws, strict=True):
            h = h0 + rc.sigma_nv_hz * xn * Nz + rc.sigma_mol_hz * xm * Fz
            s12: Any = _S()
            u = gaussian_pulse(s12, h, Nm, f_nv, math.pi / math.sqrt(2.0), t_p, rc.steps)
            u = gaussian_pulse(s12, h, Fp, f_f, math.pi / 2.0, t_p, rc.steps) @ u
            for a in f_in:
                for mn0, pn0 in nv_init.items():
                    v = np.zeros(12, dtype=complex)
                    v[idx(a, mn0)] = 1.0
                    p = np.abs(u @ v) ** 2
                    for b in f_in:
                        pb = sum(p[idx(b, mn)] for mn in (1.0, 0.0, -1.0))
                        out[f"{a:+.1f}"][f"{b:+.1f}"] += wn * wm * pn0 * float(pb)
    t_total = 2 * t_p + 2 * rc.t_nv_init
    return {"transition": out, "t_reset_s": t_total, "j_nf_hz": rc.j,
            "config": rc.__dict__, "dims": dims}


def measurement_reset(eps_assign: float = 0.0049, eps_pi: float = 1e-3
                      ) -> dict[str, dict[str, float]]:
    """Protocol B for a molecular flag: measure (assignment error ``eps_assign`` each way),
    then a pi pulse on F's central transition if 'flagged' was read. Returns P(F class after |
    F class before) for ref / flagged."""
    e, q = eps_assign, eps_pi
    return {
        # read correctly 'ref' (no pulse) or wrongly 'flagged' (pulse flips ref -> flagged)
        "ref": {"ref": (1 - e) + e * q, "flagged": e * (1 - q)},
        # read 'flagged' (pulse returns it, pi error q) or wrongly 'ref' (stays flagged)
        "flagged": {"ref": (1 - e) * (1 - q), "flagged": e + (1 - e) * q},
    }


# ------------------------------------------------------------------- repeated cycles


def repeated_cycles(spec: ChannelSpec, n_cycles: int, p_leak_in: float,
                    reset: str = "nv", eps_init: float = 3e-3, eps_pi: float = 1e-3,
                    mol_reset: dict[str, Any] | None = None, gh: int = 3,
                    every: int = 25) -> dict[str, Any]:
    """Iterate the exact density matrix of target x nitrogen x flag (no spectator) through
    ``n_cycles`` of: leak-in on the target (incoherent +-1/2 -> +-3/2 with probability
    ``p_leak_in``), the repair unitary, and the flag reset channel. The target starts in
    |+> = (|+1/2> + |-1/2>)/sqrt2; its coherence is tracked against the noise-free
    deterministic phase (applied as a virtual Z each cycle). Quasi-static noise is frozen
    across all cycles of one realisation and averaged at the end."""
    cfg = replace(spec.cfg, spectator="none")
    xs, ws = np.polynomial.hermite_e.hermegauss(gh)
    ws = ws / ws.sum()
    u0, sysm, _ = lru_unitary_full(cfg, echo=spec.echo, steps=spec.steps)
    fa, _ = flag_states(cfg)
    d = sysm.dim
    fl = flag_levels(sysm)
    i_up, i_dn = sysm.index(0.5, 0.5, fa, 0.0), sysm.index(-0.5, 0.5, fa, 0.0)
    phase0 = np.angle(u0[i_dn, i_dn]) - np.angle(u0[i_up, i_up])
    # reset as a map on flag levels: list of (from, to, prob)
    if reset == "nv":
        post = nv_reset(eps_init, eps_pi, cfg.nv_reference if cfg.flag == "nv" else -1.0)
        targets = {float(k): v for k, v in post.items() if k != "nv0"}
        reset_map = dict.fromkeys(fl, targets)
    elif reset == "molecule" and mol_reset is not None:
        tr = mol_reset["transition"]
        reset_map = {mf: {float(b): tr[f"{mf:+.1f}"][f"{b:+.1f}"] for b in fl} for mf in fl}
    elif reset == "perfect":
        reset_map = {mf: {fa: 1.0} for mf in fl}
    else:
        raise ValueError(reset)
    # leak-in Kraus on the target: |+1/2> -> |+3/2> and |-1/2> -> |-3/2>, each with probability
    # p, as separate (incoherent) Kraus operators
    k_up = np.zeros((d, d), dtype=complex)
    k_dn = np.zeros((d, d), dtype=complex)
    k_stay = np.eye(d, dtype=complex)
    for mi in (0.5, -0.5):
        for mf in fl:
            for src, dst, k in ((0.5, 1.5, k_up), (-0.5, -1.5, k_dn)):
                i, j = sysm.index(src, mi, mf, 0.0), sysm.index(dst, mi, mf, 0.0)
                k[j, i] = math.sqrt(p_leak_in)
                k_stay[i, i] = math.sqrt(1 - p_leak_in)
    # virtual Z correction for the deterministic qubit phase
    vz = np.eye(d, dtype=complex)
    for mi in (0.5, -0.5):
        for mf in fl:
            vz[sysm.index(-0.5, mi, mf, 0.0), sysm.index(-0.5, mi, mf, 0.0)] = np.exp(-1j * phase0)
    hist: dict[str, list[float]] = {"cycle": [], "leaked": [], "flag_residual": [],
                                    "coherence": []}
    acc: dict[int, list[float]] = {}
    for xf, wf in zip(xs, ws, strict=True):
        for xt, wt in zip(xs, ws, strict=True):
            w = wf * wt
            u, _, _ = lru_unitary_full(cfg, det_f=cfg.sigma_flag_hz * xf,
                                       det_t=cfg.sigma_mol_hz * xt, echo=spec.echo,
                                       steps=spec.steps)
            uc = vz @ u
            psi = np.zeros(d, dtype=complex)
            psi[sysm.index(0.5, 0.5, fa, 0.0)] = 1 / math.sqrt(2)
            psi[sysm.index(-0.5, 0.5, fa, 0.0)] = 1 / math.sqrt(2)
            rho = np.outer(psi, psi.conj())
            for c in range(1, n_cycles + 1):
                rho = (k_stay @ rho @ k_stay.conj().T + k_up @ rho @ k_up.conj().T
                       + k_dn @ rho @ k_dn.conj().T)
                rho = uc @ rho @ uc.conj().T
                rho = _apply_flag_map(rho, sysm, reset_map)
                if c % every == 0 or c == 1 or c == n_cycles:
                    dg = np.real(np.diag(rho))
                    lk = sum(float(dg[sysm.index(mt, mi, mf, 0.0)])
                             for mt in LEAK for mi in (0.5, -0.5) for mf in fl)
                    fr = sum(float(dg[sysm.index(mt, mi, mf, 0.0)]) for mt in T_LEVELS
                             for mi in (0.5, -0.5) for mf in fl if mf != fa)
                    # <X> of the target qubit in the corrected frame
                    coh = sum(2.0 * float(np.real(rho[sysm.index(0.5, mi, mf, 0.0),
                                                      sysm.index(-0.5, mi, mf, 0.0)]))
                              for mi in (0.5, -0.5) for mf in fl)
                    acc.setdefault(c, [0.0, 0.0, 0.0])
                    acc[c][0] += w * lk
                    acc[c][1] += w * fr
                    acc[c][2] += w * coh
    for c in sorted(acc):
        hist["cycle"].append(c)
        hist["leaked"].append(acc[c][0])
        hist["flag_residual"].append(acc[c][1])
        hist["coherence"].append(acc[c][2])
    return {"history": hist, "reset": reset, "p_leak_in": p_leak_in, "echo": spec.echo,
            "deterministic_phase_rad": float(phase0)}


def _apply_flag_map(rho: ComplexArray, sysm: System,
                    reset_map: dict[float, dict[float, float]]) -> ComplexArray:
    """Incoherent reset of the flag: every flag level mf is replaced by the distribution
    reset_map[mf]; flag coherences are destroyed; target x nitrogen coherences within a flag
    block are kept."""
    fl = flag_levels(sysm)
    d = sysm.dim
    out = np.zeros_like(rho)
    tn = [(mt, mi) for mt in T_LEVELS for mi in (0.5, -0.5)]
    for mf_from in fl:
        idx_from = [sysm.index(mt, mi, mf_from, 0.0) for mt, mi in tn]
        block = rho[np.ix_(idx_from, idx_from)]
        for mf_to, p in reset_map[mf_from].items():
            if p <= 0:
                continue
            idx_to = [sysm.index(mt, mi, mf_to, 0.0) for mt, mi in tn]
            out[np.ix_(idx_to, idx_to)] += p * block
    assert out.shape == (d, d)
    return out
