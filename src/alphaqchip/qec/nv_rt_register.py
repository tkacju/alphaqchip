"""Room-temperature NV register, architecture A: small codes with the calculated, correlated noise
of every step of their operation cycle.

**Register.** One NV⁻ electron is the syndrome ancilla. A nuclear spin is the readout ancilla
(¹⁴N, or a strongly coupled ¹³C). The data are weakly coupled ¹³C with couplings
(A_par_k, A_perp_k).

**One stabilizer measurement:**
1. Optical reset of the electron, which leaves populations p0, p-1 and p+1.
2. Electron X/2.
3. One DD conditional rotation (CROT) per data qubit in the support
   (:mod:`alphaqchip.spin.nv_dd_gates`).
4. Electron X/2.
5. Echoed mapping onto the readout nucleus: two mapping pulses with electron pi pulses between
   them, so that both syndrome branches give the data the same deterministic phase.
6. Repetitive QND readout of the readout nucleus: N repetitions of a nuclear-state-selective
   electron pi and a laser reset. It is symmetrised: half the repetitions are conditioned on
   each nuclear state, for the same reason.

The readout nucleus is never reset. Each record is the running parity of the syndromes, so a
readout error corrupts two consecutive syndromes, as it does in the device.

**Error mechanisms, sampled per shot (never assumed independent):**
- **Electron in mS = +1 during the dark part (steps 2-5)**, either from initialisation (p+1) or
  from a T1 jump. Jumps run at rate (Omega + gamma)/2 into +1 and Omega + gamma out, with
  Omega = 1/(3 T1) and gamma/Omega measured. The pulses act on 0 <-> -1 only, so a time s spent
  in +1 rotates every data nucleus k by phi_k = 3 pi A_par_k s, relative to its toggling
  average. Twirled, nucleus k gets Z with probability sin^2(phi_k/2). The nuclei are correlated
  through s, and the syndrome bit is random.
- **0 <-> -1 jumps** (rate Omega). During the gates they randomise the syndrome; during the
  mapping they flip it.
- **Initialisation in mS = -1.** Flips the syndrome.
- **Electron dephasing under DD** (T2_DD). Flips the syndrome.
- **Readout back-action.** The random time the electron spends in mS = -1 during the N
  repetitions is a common Gaussian variable X, whose variance comes from the exact optical-cycle
  model (:mod:`alphaqchip.spin.nv_photophysics`). Nucleus k gets Z with probability
  sin^2(pi A_par_k X), correlated through X.
- **Gate errors** from the register design. The target's conditional-angle error is
  Z_e X_target; spectator crosstalk is Z_e X_spectator.
- **The measured QND readout error**, a classical flip of the record.

**Decoding.** A maximum-likelihood lookup decoder learned from independent training shots over
the raw measurement record. Encoding is noisy: data start in a product eigenstate of the logical
observable and the first noisy round projects them, as in the device.

**Limits.** Nuclear basis changes for Z-type terms are free (optimistic). The data's own nuclear
dephasing is not included (optimistic; the evidence has no room-temperature value for a ¹³C
inside a register). The electron is secular; DD pulses are instantaneous and ideal.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np

from alphaqchip.spin.nv_photophysics import OpticalCycle, readout_coherence

#: computed: the shortest CROT at the first DD resonance, T A_perp = pi/4 (weak-coupling limit).
#: Exact propagators (alphaqchip.spin.nv_dd_gates.design_crot) give T A_perp = 0.78-0.80 at
#: 0.05-0.16 T and 0.82-1.28 at 0.62 T depending on (A_par, A_perp): the bound uses the minimum.
CROT_TIME_A_PERP = math.pi / 4.0


@dataclass(frozen=True)
class Code:
    name: str
    stabilizers: tuple[str, ...]
    logicals: dict[str, str]  # basis label -> logical Pauli string measured at the end
    arbitrary: bool  # corrects an arbitrary single-qubit error
    distance: int

    @property
    def n(self) -> int:
        return len(self.stabilizers[0])


FIVE_QUBIT = Code(
    "five_qubit",
    ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"),
    {"x": "XXXXX", "z": "ZZZZZ"},
    True,
    3,
)
#: phase-flip repetition code (diagnostic only: protects the 'z' basis against Z errors only)
PHASE_FLIP = Code("phase_flip_3", ("XXI", "IXX"), {"z": "XII", "x": "ZZZ"}, False, 1)


def rotated_surface_code(d: int) -> Code:
    """Rotated surface code [[d^2, 1, d]]: X- and Z-type plaquettes as Pauli strings."""
    n = d * d

    def q(r: int, c: int) -> int:
        return r * d + c

    stabs: list[str] = []
    for r in range(-1, d):
        for c in range(-1, d):
            cells = [(r + a, c + b) for a in (0, 1) for b in (0, 1)]
            inside = [(i, j) for i, j in cells if 0 <= i < d and 0 <= j < d]
            kind = "X" if (r + c) % 2 == 0 else "Z"
            if len(inside) == 4:
                pass
            elif len(inside) == 2:
                # weight-2 boundary checks: X on top/bottom boundaries, Z on left/right
                on_top_bottom = r in (-1, d - 1)
                if (kind == "X") != on_top_bottom:
                    continue
            else:
                continue
            s = ["I"] * n
            for i, j in inside:
                s[q(i, j)] = kind
            stabs.append("".join(s))

    def commutes(a: str, b: str) -> bool:
        return sum(1 for x, y in zip(a, b, strict=True) if "I" not in (x, y) and x != y) % 2 == 0

    logical: dict[str, str] = {}
    for kind in ("X", "Z"):
        for line in ("row", "col"):
            cand = ["I"] * n
            for i in range(d):
                cand[q(0, i) if line == "row" else q(i, 0)] = kind
            string = "".join(cand)
            if all(commutes(string, st) for st in stabs):
                logical[kind.lower()] = string
                break
    if set(logical) != {"x", "z"}:
        raise RuntimeError("no boundary logical found")
    return Code(f"surface_d{d}", tuple(stabs), logical, True, d)


@dataclass(frozen=True)
class Register:
    """Data couplings and the CROT gate table (target error, spectator crosstalk, duration)."""

    label: str
    a_par: tuple[float, ...]
    a_perp: tuple[float, ...]
    gate_time: tuple[float, ...]
    gate_target_error: tuple[float, ...]
    gate_spectator_error: tuple[
        tuple[float, ...], ...
    ]  # [target][k], k over all nuclei (0 at k=target)
    provenance: str

    @property
    def n(self) -> int:
        return len(self.a_par)


def subregister(reg: Register, n: int) -> Register:
    """The first ``n`` nuclei of a register, with their gate table."""
    if n > reg.n:
        raise ValueError(f"register {reg.label} has {reg.n} nuclei, {n} requested")
    return Register(
        label=f"{reg.label}[:{n}]",
        a_par=reg.a_par[:n],
        a_perp=reg.a_perp[:n],
        gate_time=reg.gate_time[:n],
        gate_target_error=reg.gate_target_error[:n],
        gate_spectator_error=tuple(row[:n] for row in reg.gate_spectator_error[:n]),
        provenance=reg.provenance,
    )


def ideal_register(n: int, a_hz: float, signs: Sequence[int] | None = None) -> Register:
    """Optimistic bound: |A_par| = |A_perp| = a for every data nucleus, perfectly selective CROTs at
    the first resonance (T = (pi/4) / A_perp), no crosstalk, no conditional-angle error."""
    signs = list(signs) if signs is not None else [1] * n
    t = CROT_TIME_A_PERP / a_hz
    return Register(
        label=f"ideal_{a_hz / 1e3:g}kHz",
        a_par=tuple(s * a_hz for s in signs),
        a_perp=(a_hz,) * n,
        gate_time=(t,) * n,
        gate_target_error=(0.0,) * n,
        gate_spectator_error=tuple((0.0,) * n for _ in range(n)),
        provenance="bound: ideal selective first-resonance CROTs (design)",
    )


@dataclass(frozen=True)
class Readout:
    label: str
    error: float  # classical flip probability of one QND readout
    repetitions: int
    repetition_time: float  # s
    reset: float = 1.0e-6  # laser reset inside one repetition (photophysics)
    provenance: str = ""

    @property
    def duration(self) -> float:
        return self.repetitions * self.repetition_time


#: Dréau et al. 2013 (full text): F = 0.96 with ~20,000 repetitions in 120 ms (6 us each).
READOUT_DREAU = Readout(
    "dreau_2013", 0.04, 20000, 6e-6, 1e-6, "measured (both fidelity and duration)"
)


@dataclass(frozen=True)
class NVRTParams:
    register: Register
    readout: Readout
    t1: float = 6.0e-3  # measured (Jarmola 2012): T1 = 1/(3 Omega)
    gamma_over_omega: float = 2.0  # measured (Cambria 2023)
    p_plus: float = 0.162  # computed: optical-pumping rate model at 50/us (see init_populations)
    p_minus: float = 0.162
    t2_dd: float = 12.0e-3  # bound: 2 T1
    t_map: float = 50e-6  # one mapping RF pi on the readout nucleus (Rong 2015 14N, measured)
    excitation: float = 50e6
    #: readout back-action from the NV optical cycle; False for platforms whose photophysics
    #: is unknown (the bound then sets it to zero rather than borrowing the NV's)
    readout_backaction: bool = True
    #: what-if scale of the readout dwell-time variance (1 = the rate model; the model reproduces
    #: at most half of the decoherence Unden et al. 2016 measured, see scripts/rt_validation.py)
    backaction_scale: float = 1.0
    #: what-if: False removes the data dephasing of mS = +1 sojourns (a spin-1 decoupling that
    #: refocuses all three levels; not demonstrated)
    plus_one_dephasing: bool = True
    label: str = ""
    notes: dict[str, str] = field(default_factory=dict)

    @property
    def omega(self) -> float:
        return 1.0 / (3.0 * self.t1)

    @property
    def gamma(self) -> float:
        return self.gamma_over_omega * self.omega


def init_populations(excitation: float = 50e6, dark: float = 3e-6) -> tuple[float, float, float]:
    """(p0, p-1, p+1) after optical pumping to steady state and a dark wait, from the rate model
    (Robledo 2011 rates). The model lumps +-1; the singlet feeds them equally, so they are split
    evenly. Provenance: computed."""
    from scipy.linalg import expm, null_space

    cyc = OpticalCycle(excitation=excitation)
    q = cyc.rate_matrix()
    g = q - np.diag(q.sum(axis=1))
    ss = null_space(g.T)[:, 0]
    ss = ss / ss.sum()
    q[0, 2] = q[1, 3] = 0.0
    g_off = q - np.diag(q.sum(axis=1))
    final = ss @ expm(g_off * dark)
    p0 = float(final[0])
    return p0, (1.0 - p0) / 2.0, (1.0 - p0) / 2.0


def readout_phase_sd(readout: Readout, excitation: float) -> float:
    """Standard deviation (s) of the common random mS = -1 dwell time X over one symmetrised
    readout, from the exact characteristic function at a small coupling (the phase is Gaussian
    to 1e-5 at the couplings used; checked in the tests)."""
    cyc = OpticalCycle(excitation=excitation)
    a = 50.0
    var = 0.0
    for flips in (True, False):
        c = abs(readout_coherence(cyc, a, readout.repetitions, readout.reset, flips))
        var += 0.5 * (-2.0 * math.log(c) / (2 * math.pi * a) ** 2)
    return math.sqrt(var)


class NoiseSampler:
    """Per-shot sampling of the physical events of one stabilizer measurement."""

    def __init__(self, prm: NVRTParams, rng: np.random.Generator):
        self.prm = prm
        self.rng = rng
        self.a_par = np.asarray(prm.register.a_par, dtype=float)
        self.sd_x = (
            math.sqrt(prm.backaction_scale) * readout_phase_sd(prm.readout, prm.excitation)
            if prm.readout_backaction
            else 0.0
        )

    def dark(self, support: Sequence[int], nb: int) -> tuple[np.ndarray, np.ndarray]:
        """(syndrome flip [nb], data Z mask [nb, n]) for one stabilizer's dark period."""
        prm, rng = self.prm, self.rng
        t_gates = float(sum(prm.register.gate_time[q] for q in support))
        t_map = 2.0 * prm.t_map
        t_dark = t_gates + t_map
        r_in = 0.5 * (prm.omega + prm.gamma)
        r_out = prm.omega + prm.gamma
        u = rng.random(nb)
        start_plus = u < prm.p_plus
        start_minus = (u >= prm.p_plus) & (u < prm.p_plus + prm.p_minus)
        in_plus = start_plus.copy()
        t = np.zeros(nb)
        s_plus = np.zeros(nb)
        t_tog = np.zeros(nb)  # time in the 0/-1 subspace
        t_tog_gates = np.zeros(nb)
        active = np.ones(nb, dtype=bool)
        for _ in range(8):
            if not active.any():
                break
            rate = np.where(in_plus, r_out, r_in)
            dwell = rng.exponential(1.0 / rate)
            step = np.minimum(dwell, t_dark - t)
            step = np.where(active, step, 0.0)
            s_plus += np.where(in_plus, step, 0.0)
            seg_start = t
            t = t + step
            tog = ~in_plus
            t_tog += np.where(tog, step, 0.0)
            t_tog_gates += np.where(
                tog, np.clip(np.minimum(t, t_gates) - seg_start, 0.0, None), 0.0
            )
            ended = t >= t_dark - 1e-15
            in_plus = np.where(active & ~ended, ~in_plus, in_plus)
            active &= ~ended
        # 0 <-> -1 jumps in the toggling subspace
        n_gate = rng.poisson(prm.omega * t_tog_gates)
        n_map = rng.poisson(prm.omega * np.clip(t_tog - t_tog_gates, 0.0, None))
        p_deph = 0.5 * (1.0 - math.exp(-t_gates / prm.t2_dd))
        flip = start_minus.copy()
        flip ^= n_map % 2 == 1
        flip ^= rng.random(nb) < p_deph
        rnd = (n_gate > 0) | (s_plus > 0)
        flip = np.where(rnd, rng.random(nb) < 0.5, flip)
        phi = 3.0 * math.pi * np.outer(s_plus, np.abs(self.a_par))
        pz = np.sin(phi / 2.0) ** 2 if prm.plus_one_dephasing else np.zeros_like(phi)
        zmask = rng.random(pz.shape) < pz
        return flip, zmask

    def readout(self, nb: int) -> np.ndarray:
        """Data Z mask [nb, n] from one readout's optical cycling."""
        x = self.rng.normal(0.0, self.sd_x, nb)
        pz = np.sin(math.pi * np.outer(x, self.a_par)) ** 2
        return self.rng.random(pz.shape) < pz

    def marginals(self, support: Sequence[int], nb: int = 200_000) -> dict[str, float]:
        """Per-data-qubit Z probability (mean over nuclei) and syndrome-flip probability."""
        flip, z_dark = self.dark(support, nb)
        z_ro = self.readout(nb)
        return {
            "syndrome_flip": float(np.mean(flip)),
            "data_z_dark": float(np.mean(z_dark)),
            "data_z_readout": float(np.mean(z_ro)),
            "burst_any_two": float(np.mean(np.sum(z_dark | z_ro, axis=1) >= 2)),
        }


def _controlled(circ: Any, anc: int, pauli: str, reg: Register | None, stim: Any) -> None:
    for q, op in enumerate(pauli):
        if op == "I":
            continue
        circ.append({"X": "CX", "Z": "CZ", "Y": "CY"}[op], [anc, q])
        if reg is None:
            continue
        pt = reg.gate_target_error[q]
        if pt > 0:
            circ.append("CORRELATED_ERROR", [stim.target_z(anc), stim.target_x(q)], pt)
        for k, ps in enumerate(reg.gate_spectator_error[q]):
            if k != q and ps > 0:
                circ.append("CORRELATED_ERROR", [stim.target_z(anc), stim.target_x(k)], ps)


@dataclass
class _Piece:
    kind: str  # "circuit" | "dark" | "readout"
    circuit: Any = None
    support: tuple[int, ...] = ()


def build_pieces(code: Code, prm: NVRTParams, rounds: int, basis: str) -> tuple[list[_Piece], int]:
    """The memory experiment as circuit chunks and noise-injection points.

    Qubits: data 0..n-1, electron n, readout nucleus n+1, a noiseless final-check ancilla n+2.
    Returns (pieces, number of noisy stabilizer measurements)."""
    import stim

    n = code.n
    if prm.register.n != n:
        raise ValueError(f"register has {prm.register.n} nuclei, code {code.name} needs {n}")
    e, r, f = n, n + 1, n + 2
    obs = code.logicals[basis]
    pieces: list[_Piece] = []
    c = stim.Circuit()
    # product eigenstate of the logical observable (noisy encoding by the first round)
    for q, op in enumerate(obs):
        c.append("RX" if op == "X" else ("RY" if op == "Y" else "R"), [q])
    c.append("R", [r])
    m_count = 0
    for _ in range(rounds):
        for s in code.stabilizers:
            c.append("R", [e])
            c.append("H", [e])
            _controlled(c, e, s, prm.register, stim)
            c.append("H", [e])
            pieces.append(_Piece("circuit", c))
            pieces.append(_Piece("dark", support=tuple(i for i, op in enumerate(s) if op != "I")))
            c = stim.Circuit()
            c.append("CX", [e, r])
            c.append("M", [r], prm.readout.error)
            m_count += 1
            pieces.append(_Piece("circuit", c))
            pieces.append(_Piece("readout"))
            c = stim.Circuit()
    # final noiseless stabilizer checks and the logical observable
    for s in code.stabilizers:
        c.append("R", [f])
        c.append("H", [f])
        _controlled(c, f, s, None, stim)
        c.append("H", [f])
        c.append("M", [f])
    c.append("MPP", _mpp_targets(obs, stim))
    pieces.append(_Piece("circuit", c))
    return pieces, m_count


def _mpp_targets(pauli: str, stim: Any) -> list[Any]:
    out: list[Any] = []
    for q, op in enumerate(pauli):
        if op == "I":
            continue
        if out:
            out.append(stim.target_combiner())
        out.append({"X": stim.target_x, "Y": stim.target_y, "Z": stim.target_z}[op](q))
    return out


def sample_records(
    code: Code,
    prm: NVRTParams,
    rounds: int,
    basis: str,
    shots: int,
    seed: int,
    batch: int = 50_000,
) -> np.ndarray:
    """Measurement records [shots, n_meas] (the last column is the ideal logical value)."""
    import stim

    pieces, _ = build_pieces(code, prm, rounds, basis)
    full = stim.Circuit()
    for p in pieces:
        if p.kind == "circuit":
            full += p.circuit
    ref = full.reference_sample()
    n_q = full.num_qubits
    n = code.n
    rng = np.random.default_rng(seed)
    sampler = NoiseSampler(prm, rng)
    out = []
    done = 0
    while done < shots:
        nb = min(batch, shots - done)
        sim = stim.FlipSimulator(batch_size=nb, num_qubits=n_q, seed=int(rng.integers(2**31)))
        for p in pieces:
            if p.kind == "circuit":
                sim.do(p.circuit)
                continue
            xm = np.zeros((n_q, nb), dtype=bool)
            zm = np.zeros((n_q, nb), dtype=bool)
            if p.kind == "dark":
                flip, zmask = sampler.dark(p.support, nb)
                xm[n, :] = flip
                zm[:n, :] = zmask.T
            else:
                zm[:n, :] = sampler.readout(nb).T
            if xm.any():
                sim.broadcast_pauli_errors(pauli="X", mask=xm)
            if zm.any():
                sim.broadcast_pauli_errors(pauli="Z", mask=zm)
        flips = sim.get_measurement_flips().T  # (nb, n_meas)
        out.append(flips ^ ref[None, :])
        done += nb
    return np.concatenate(out, axis=0)


def lookup_decode(train: np.ndarray, test: np.ndarray) -> dict[str, Any]:
    """ML lookup over the raw records (all columns but the last); the label is the last column
    (the logical value, +1 eigenvalue = 0). Unseen test patterns predict 0."""

    def keys(a: np.ndarray) -> list[bytes]:
        return [bytes(k) for k in np.packbits(a[:, :-1], axis=1)]

    counts: dict[bytes, list[int]] = {}
    for k, y in zip(keys(train), train[:, -1], strict=True):
        cnt = counts.setdefault(k, [0, 0])
        cnt[int(y)] += 1
    table = {k: int(c[1] > c[0]) for k, c in counts.items()}
    pred = np.array([table.get(k, 0) for k in keys(test)])
    errs = int(np.sum(pred != test[:, -1]))
    unseen = sum(1 for k in keys(test) if k not in table)
    return {
        "errors": errs,
        "shots": len(test),
        "unseen_fraction": unseen / len(test),
        "patterns": len(table),
    }


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return 0.0, 1.0
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, centre - half), min(1.0, centre + half)


def round_time(code: Code, prm: NVRTParams) -> float:
    """Elapsed time of one round: per stabilizer, gates + echoed mapping + readout."""
    t = 0.0
    for s in code.stabilizers:
        t += sum(prm.register.gate_time[q] for q, op in enumerate(s) if op != "I")
        t += 2.0 * prm.t_map + prm.readout.duration
    return t


def fit_rounds(
    eps: Sequence[float], rounds: Sequence[int], ceiling: float = 0.45
) -> tuple[float, float, bool]:
    """Fit 1 - 2 eps(R) = (1 - 2 eps0)(1 - 2 eps_r)^R; returns (eps0, eps_r, saturated).

    Points with eps >= ``ceiling`` carry no slope information and are dropped. With fewer than
    two usable points the memory is *saturated*: eps_r is reported as 0.5 (no information
    survives the rounds measured) and eps0 as the first point."""
    pts = [(r, e) for r, e in zip(rounds, eps, strict=True) if e < ceiling]
    if len(pts) < 2:
        return (float(eps[0]) if len(eps) else 0.5), 0.5, True
    x = np.array([p[0] for p in pts], dtype=float)
    y = np.log(1.0 - 2.0 * np.array([p[1] for p in pts]))
    slope, icpt = np.polyfit(x, y, 1)
    eps0 = 0.5 * (1.0 - math.exp(min(0.0, icpt)))
    eps_r = 0.5 * (1.0 - math.exp(min(0.0, slope)))
    return eps0, eps_r, False


def evaluate(
    code: Code,
    prm: NVRTParams,
    rounds: Sequence[int] = (1, 2, 3),
    train_shots: int = 400_000,
    test_shots: int = 200_000,
    seed: int = 20261011,
) -> dict[str, Any]:
    """Logical error vs rounds for both bases, fitted preparation error and error per round,
    elapsed time per round and the unencoded baselines over that time."""
    res: dict[str, Any] = {
        "code": code.name,
        "arbitrary_error_code": code.arbitrary,
        "params": {k: v for k, v in asdict(prm).items() if k != "register"},
        "register": asdict(prm.register),
        "seed": seed,
        "round_time_s": round_time(code, prm),
    }
    for basis in code.logicals:
        pts: list[dict[str, Any]] = []
        for i, R in enumerate(rounds):
            tr = sample_records(code, prm, R, basis, train_shots, seed + 1000 * i + 1)
            te = sample_records(code, prm, R, basis, test_shots, seed + 1000 * i + 2)
            dec = lookup_decode(tr, te)
            lo, hi = wilson(dec["errors"], dec["shots"])
            pts.append({"rounds": R, **dec, "p": dec["errors"] / dec["shots"], "ci95": (lo, hi)})
        e0, er, sat = fit_rounds([p["p"] for p in pts], [p["rounds"] for p in pts])
        _, er_hi, _ = fit_rounds([p["ci95"][1] for p in pts], [p["rounds"] for p in pts])
        res[basis] = {
            "points": pts,
            "eps_prep": e0,
            "eps_round": er,
            "eps_round_upper": max(er_hi, er),
            "saturated": sat,
        }
    bases = list(code.logicals)
    res["eps_prep"] = max(res[b]["eps_prep"] for b in bases)
    res["eps_round"] = max(res[b]["eps_round"] for b in bases)
    res["eps_round_upper"] = max(res[b]["eps_round_upper"] for b in bases)
    res["saturated"] = any(res[b]["saturated"] for b in bases)
    sampler = NoiseSampler(prm, np.random.default_rng(seed))
    res["marginals_per_stabilizer"] = [
        sampler.marginals([i for i, op in enumerate(s) if op != "I"]) for s in code.stabilizers
    ]
    return res


# ------------------------------------------------------------------ physical baselines
#: measured (Maurer 2012): T2* of a 13C (A_par > 1/T1e) with the electron in the dark
B1_T2_DARK = 8.2e-3


def baseline_dark(t: float) -> float:
    """B1: worst-basis error of a 13C stored with the electron in the dark (measured T2*)."""
    return 0.5 * (1.0 - math.exp(-t / B1_T2_DARK))


def baseline_illuminated(t: float, fidelity_1s: float = 0.87) -> float:
    """B2: the best demonstrated room-temperature memory (Maurer 2012: average fidelity 0.87 +-
    0.05 after 1 s with green light and RF decoupling), as a pure-dephasing memory with the
    same 1 s fidelity: p(1 s) = 1.5 (1 - F), p(t) = (1 - exp(-t/T)) / 2."""
    p1 = 1.5 * (1.0 - fidelity_1s)
    t_eff = -1.0 / math.log(1.0 - 2.0 * p1)
    return 0.5 * (1.0 - math.exp(-t / t_eff))


# ------------------------------------------------- CSS codes: detectors + matching
def _per_qubit_marginals(
    sampler: NoiseSampler, support: Sequence[int], nb: int = 100_000
) -> tuple[float, np.ndarray, np.ndarray]:
    flip, z_dark = sampler.dark(support, nb)
    z_ro = sampler.readout(nb)
    return float(np.mean(flip)), np.mean(z_dark, axis=0), np.mean(z_ro, axis=0)


def build_css(
    code: Code, prm: NVRTParams, rounds: int, basis: str, sampler: NoiseSampler
) -> tuple[list[_Piece], Any]:
    """CSS memory on the star register with detectors, for matching.

    Data start in |0> (basis 'z') or |+> ('x'); the stabilizers of the memory's type are
    deterministic from the first round. Each syndrome is the parity of two consecutive
    readout-nucleus records. The final ideal data measurement closes the detectors. Returns the
    pieces (for correlated FlipSimulator injection) and the independent-marginal circuit (for
    the decoder's error model)."""
    import stim

    n = code.n
    e, r = n, n + 1
    kind = basis.upper()
    pieces: list[_Piece] = []
    indep = stim.Circuit()
    c = stim.Circuit()
    c.append("RX" if basis == "x" else "R", list(range(n)))
    c.append("R", [r])
    order: list[int] = []  # stabilizer index of each record
    for _ in range(rounds):
        for k, s in enumerate(code.stabilizers):
            c.append("R", [e])
            c.append("H", [e])
            _controlled(c, e, s, prm.register, stim)
            c.append("H", [e])
            pieces.append(_Piece("circuit", c))
            indep += c
            support = tuple(i for i, op in enumerate(s) if op != "I")
            pieces.append(_Piece("dark", support=support))
            pf, pzd, pzr = _per_qubit_marginals(sampler, support)
            indep.append("X_ERROR", [e], pf)
            for q in range(n):
                if pzd[q] > 0:
                    indep.append("Z_ERROR", [q], float(pzd[q]))
            c = stim.Circuit()
            c.append("CX", [e, r])
            c.append("M", [r], prm.readout.error)
            order.append(k)
            pieces.append(_Piece("circuit", c))
            indep += c
            pieces.append(_Piece("readout"))
            for q in range(n):
                if pzr[q] > 0:
                    indep.append("Z_ERROR", [q], float(pzr[q]))
            c = stim.Circuit()
    c.append("MX" if basis == "x" else "M", list(range(n)))
    m_stab = len(order)
    total = m_stab + n

    def rec(i: int) -> Any:
        return stim.target_rec(i - total)

    last: dict[int, int] = {}
    for j, k in enumerate(order):
        s = code.stabilizers[k]
        if set(s) - {"I"} != {kind}:
            continue
        targets = [rec(j)] + ([rec(j - 1)] if j > 0 else [])
        if k in last:
            jp = last[k]
            targets += [rec(jp)] + ([rec(jp - 1)] if jp > 0 else [])
        c.append("DETECTOR", targets)
        last[k] = j
    for k, s in enumerate(code.stabilizers):
        if set(s) - {"I"} != {kind}:
            continue
        targets = [rec(m_stab + q) for q, op in enumerate(s) if op != "I"]
        jp = last[k]
        targets += [rec(jp)] + ([rec(jp - 1)] if jp > 0 else [])
        c.append("DETECTOR", targets)
    logical = code.logicals[basis]
    c.append(
        "OBSERVABLE_INCLUDE", [rec(m_stab + q) for q, op in enumerate(logical) if op != "I"], 0
    )
    pieces.append(_Piece("circuit", c))
    indep += c
    return pieces, indep


def run_css(
    code: Code, prm: NVRTParams, rounds: int, basis: str, shots: int, seed: int, batch: int = 20_000
) -> dict[str, Any]:
    """Logical error of a CSS memory with correlated per-shot noise, decoded by matching on
    the independent-marginal error model (as a decoder calibrated on marginals would)."""
    import stim

    from alphaqchip.qec.dem_matching import matching_from_dem

    rng = np.random.default_rng(seed)
    sampler = NoiseSampler(prm, rng)
    pieces, indep = build_css(code, prm, rounds, basis, sampler)
    dem = indep.detector_error_model(decompose_errors=True, ignore_decomposition_failures=True)
    matching = matching_from_dem(dem)
    n_q = indep.num_qubits
    n = code.n
    errors = done = 0
    while done < shots:
        nb = min(batch, shots - done)
        sim = stim.FlipSimulator(batch_size=nb, num_qubits=n_q, seed=int(rng.integers(2**31)))
        for p in pieces:
            if p.kind == "circuit":
                sim.do(p.circuit)
                continue
            xm = np.zeros((n_q, nb), dtype=bool)
            zm = np.zeros((n_q, nb), dtype=bool)
            if p.kind == "dark":
                flip, zmask = sampler.dark(p.support, nb)
                xm[n, :] = flip
                zm[:n, :] = zmask.T
            else:
                zm[:n, :] = sampler.readout(nb).T
            if basis == "x":  # only Z errors matter for an X memory; X errors are carried too
                pass
            if xm.any():
                sim.broadcast_pauli_errors(pauli="X", mask=xm)
            if zm.any():
                sim.broadcast_pauli_errors(pauli="Z", mask=zm)
        det = sim.get_detector_flips().T
        obs = sim.get_observable_flips().T
        errors += int(np.sum(np.any(matching.decode_batch(det) != obs, axis=1)))
        done += nb
    lo, hi = wilson(errors, shots)
    return {
        "code": code.name,
        "rounds": rounds,
        "basis": basis,
        "shots": shots,
        "errors": errors,
        "p": errors / shots,
        "ci95": (lo, hi),
        "seed": seed,
    }
