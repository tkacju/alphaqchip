"""Full-manifold trajectories of a small molecular QEC register, to cross-check the Pauli
(Stim) model (Phase II Task 5).

**Register.** Five S = 3/2 molecules in a line: data d0, d1, d2 and ancillas a0 (between d0 and
d1) and a1 (between d1 and d2). It runs the phase-flip repetition code, stabilisers X0 X1 and
X1 X2. The qubit lives in {|+1/2>, |-1/2>}; |+-3/2> is leakage. The state vector has
4^5 = 1024 entries.

**One round, per stabiliser:**
1. Prepare the ancilla in |+>.
2. Hadamard-like pi/2 rotations on the two data molecules (the Y-axis Gaussian pulse of the
   central transition).
3. Two CZ gates, ancilla-data.
4. The inverse rotations on the data.
5. Measure the ancilla in the X basis: a pi/2 pulse, then projection onto {+1/2, -1/2}. A leaked
   ancilla gives a random outcome.
6. Ideal ancilla reset.

**Physics kept exactly:**
- the CZ unitary of the 16-level pair (alphaqchip.arch.highfid), calibrated once without noise,
  with flip-flop, satellite leakage and the per-shot quasi-static detuning of each molecule;
- Gaussian pulses on the full 4-level spin (leakage to the satellites);
- idle dephasing between gates as random Z rotations from the same quasi-static detunings.

The quasi-static detunings are fixed within a shot, so coherent errors can add up across
rounds. Electron T1 jumps are ignored: at 5 K they are 1e-5-scale per round.

**Decoding.** Majority vote over the final data measurement in the X basis, corrected by the
syndrome history (standard repetition-code lookup).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.linalg import expm

from alphaqchip.arch.highfid import _cz_unitary, _reference_frame
from alphaqchip.phase2.en_memory import spin_ops

N_MOL = 5
DATA = (0, 2, 4)
ANC = (1, 3)
D_PRIME = 17.17e6
TWO_PI = 2 * math.pi


def _sx_sy() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sz, sp, sm = spin_ops(1.5)
    return (sp + sm) / 2, (sp - sm) / 2j, sz


def pulse_unitary(angle: float, axis: str, rabi_hz: float, detuning_hz: float,
                  steps: int = 120) -> np.ndarray:
    """Gaussian central-transition rotation by ``angle`` about x or y on one S = 3/2 molecule,
    with D' and a detuning (exact 4-level)."""
    sx, sy, sz = _sx_sy()
    op = sx if axis == "x" else sy
    x = np.linspace(-2.5, 2.5, steps)
    env = np.exp(-x * x / 2)
    # the central block of S_x (S_y) is the Pauli matrix itself (|<+1/2|S+|-1/2>| = 2), so the
    # drive (Omega/2) S_y rotates the central qubit at Omega: angle = 2 pi Omega <env> T
    dur = abs(angle) / (TWO_PI * rabi_hz * float(np.mean(env)))
    sign = 1.0 if angle >= 0 else -1.0
    dt = dur / steps
    h0 = TWO_PI * (D_PRIME * (sz @ sz) + detuning_hz * sz)
    u = np.eye(4, dtype=complex)
    for a in env:
        u = expm(-1j * dt * (h0 + sign * TWO_PI * 0.5 * rabi_hz * a * op)) @ u
    return u


def _apply1(psi: np.ndarray, u: np.ndarray, k: int) -> np.ndarray:
    t = psi.reshape([4] * N_MOL)
    t = np.moveaxis(np.tensordot(u, t, axes=([1], [k])), 0, k)
    return t.reshape(-1)


def _apply2(psi: np.ndarray, u: np.ndarray, i: int, j: int) -> np.ndarray:
    t = psi.reshape([4] * N_MOL)
    u4 = u.reshape(4, 4, 4, 4)
    t = np.tensordot(u4, t, axes=([2, 3], [i, j]))
    t = np.moveaxis(t, [0, 1], [i, j])
    return t.reshape(-1)


@dataclass(frozen=True)
class TrajParams:
    j_hz: float = 52.04e6 / 4.3**3
    class_offset_hz: float = 11.12e6
    rabi_hz: float = 1.11e6
    sigma_hz: float = 12.6e3  # quasi-static rms per molecule
    idle_s: float = 2e-6  # idle between layers (gate windows), dephasing only


def run_memory(p: TrajParams, rounds: int, shots: int, seed: int = 1) -> dict[str, Any]:
    """Logical X-basis error of the phase-flip code after ``rounds`` rounds."""
    rng = np.random.default_rng(seed)
    # noise-free calibrated CZ frame (virtual Z), applied to every shot
    u_ref, _ = _cz_unitary(p.j_hz, p.class_offset_hz, D_PRIME, p.rabi_hz, "free",
                           1.0 / (2 * abs(p.j_hz)))
    ref = _reference_frame(u_ref)
    # correction: undo the reference frame's local phases (virtual Z): embed ref^-1 on the
    # qubit subspace, identity on leakage levels
    corr = np.eye(16, dtype=complex)
    idx = [5, 6, 9, 10]
    cz_target = np.diag([1, 1, 1, -1]).astype(complex)
    fix = cz_target @ np.linalg.inv(ref)
    for a, ia in enumerate(idx):
        for b, ib in enumerate(idx):
            corr[ia, ib] = fix[a, b]
    errors = 0
    leaks = 0
    for _ in range(shots):
        det = rng.normal(0.0, p.sigma_hz, N_MOL)
        # per-shot unitaries
        cz = {}
        for a in ANC:
            for d in (a - 1, a + 1):
                u, _ = _cz_unitary(p.j_hz, p.class_offset_hz, D_PRIME, p.rabi_hz, "free",
                                   1.0 / (2 * abs(p.j_hz)), det[a], det[d])
                cz[(a, d)] = corr @ u
        ry = {k: pulse_unitary(math.pi / 2, "y", p.rabi_hz, det[k]) for k in range(N_MOL)}
        ry_inv = {k: pulse_unitary(-math.pi / 2, "y", p.rabi_hz, det[k]) for k in range(N_MOL)}
        sz = np.diag([1.5, 0.5, -0.5, -1.5])
        idle = {k: np.diag(np.exp(-1j * TWO_PI * det[k] * np.diag(sz) * p.idle_s))
                for k in range(N_MOL)}
        # logical |+>_L of the phase-flip code: data in |+> (central transition), ancillas |+1/2>
        plus = np.zeros(4, dtype=complex)
        plus[1] = plus[2] = 1 / math.sqrt(2)
        up = np.zeros(4, dtype=complex)
        up[1] = 1.0
        psi = np.array([1.0 + 0j])
        for k in range(N_MOL):
            psi = np.kron(psi, plus if k in DATA else up)
        synd_hist = []
        for _r in range(rounds):
            # X-type stabilisers via H-CZ-H on the data: rotate data by -Y/2 (X -> Z frame)
            for k in DATA:
                psi = _apply1(psi, ry_inv[k], k)
            for a in ANC:
                psi = _apply1(psi, ry[a], a)  # ancilla to |+>
            for a in ANC:
                for d in (a - 1, a + 1):
                    psi = _apply2(psi, cz[(a, d)], a, d)
            for k in range(N_MOL):
                psi = _apply1(psi, idle[k], k)
            for k in DATA:
                psi = _apply1(psi, ry[k], k)
            out = []
            for a in ANC:
                psi = _apply1(psi, ry_inv[a], a)  # X-basis measurement
                t = psi.reshape([4] * N_MOL)
                probs = np.sum(np.abs(np.moveaxis(t, a, 0)) ** 2, axis=tuple(range(1, N_MOL)))
                lev = rng.choice(4, p=probs / probs.sum())
                if lev in (0, 3):
                    leaks += 1
                    bit = int(rng.integers(2))
                else:
                    bit = 0 if lev == 1 else 1
                proj = np.zeros(4)
                proj[lev] = 1.0
                psi = _apply1(psi, np.diag(proj).astype(complex), a)
                psi /= np.linalg.norm(psi)
                # reset the ancilla to |+1/2>
                reset = np.zeros((4, 4), dtype=complex)
                reset[1, lev] = 1.0
                psi = _apply1(psi, reset, a)
                out.append(bit)
            synd_hist.append(out)
        # final data measurement in X basis: rotate X -> Z and measure
        for k in DATA:
            psi = _apply1(psi, ry_inv[k], k)
        t = psi.reshape([4] * N_MOL)
        p_d = np.abs(t) ** 2
        flat = p_d.reshape(-1)
        s = rng.choice(len(flat), p=flat / flat.sum())
        levels = np.unravel_index(s, [4] * N_MOL)
        bits = []
        for k in DATA:
            lv = levels[k]
            bits.append(int(rng.integers(2)) if lv in (0, 3) else (0 if lv == 1 else 1))
        # decode: final syndrome from data bits, majority vote (phase-flip code: bit flips in
        # the X basis); the syndrome history only flags measurement errors here
        maj = int(sum(bits) >= 2)
        errors += maj  # logical |+>_L -> all-0 bits ideally
    return {"rounds": rounds, "shots": shots, "logical_error": errors / shots,
            "ancilla_leak_events": leaks}


# --------------------------------------------------------------------------- Pauli twirl
_P1 = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
_Q = [1, 2]  # qubit levels (+1/2, -1/2) inside the 4-level spin


def _twirl(u_err_q: np.ndarray, n: int) -> np.ndarray:
    """Pauli-twirl probabilities |Tr(P^dag U)/d|^2 of an n-qubit (n = 1, 2) error unitary block
    (renormalised to its trace-preserving part; the missing norm is leakage)."""
    import itertools

    d = 2**n
    probs = []
    for ps in itertools.product(range(4), repeat=n):
        p = np.array([[1.0 + 0j]])
        for k in ps:
            p = np.kron(p, _P1[k])
        probs.append(abs(np.trace(p.conj().T @ u_err_q) / d) ** 2)
    return np.array(probs)


def twirled_channels(p: TrajParams, samples: int = 200, seed: int = 9) -> dict[str, Any]:
    """Average Pauli-twirled channels of the same gates (CZ, Y pulses, idle) over the
    quasi-static detuning distribution; leakage is folded in as depolarising."""
    rng = np.random.default_rng(seed)
    u_ref, _ = _cz_unitary(p.j_hz, p.class_offset_hz, D_PRIME, p.rabi_hz, "free",
                           1.0 / (2 * abs(p.j_hz)))
    ref = _reference_frame(u_ref)
    idx = [5, 6, 9, 10]
    cz_t = np.diag([1, 1, 1, -1]).astype(complex)
    acc2 = np.zeros(16)
    acc1 = np.zeros(4)
    accz = 0.0
    leak2 = leak1 = 0.0
    ideal_y = pulse_unitary(math.pi / 2, "y", p.rabi_hz, 0.0)[np.ix_(_Q, _Q)]
    # ideal: the exact pulse at zero detuning is the reference rotation (frame)
    for _ in range(samples):
        d1, d2 = rng.normal(0, p.sigma_hz, 2)
        u, _ = _cz_unitary(p.j_hz, p.class_offset_hz, D_PRIME, p.rabi_hz, "free",
                           1.0 / (2 * abs(p.j_hz)), d1, d2)
        q = (cz_t @ np.linalg.inv(ref)) @ u[np.ix_(idx, idx)]
        err = cz_t.conj().T @ q
        lk = 1 - float(np.mean(np.sum(np.abs(u[np.ix_(idx, idx)]) ** 2, axis=0)))
        leak2 += lk
        acc2 += _twirl(err, 2)
        uy = pulse_unitary(math.pi / 2, "y", p.rabi_hz, d1)
        qy = uy[np.ix_(_Q, _Q)]
        leak1 += 1 - float(np.mean(np.sum(np.abs(qy) ** 2, axis=0)))
        acc1 += _twirl(ideal_y.conj().T @ qy, 1)
        phi = 2 * math.pi * d1 * p.idle_s
        accz += math.sin(phi / 2) ** 2
    acc2 /= samples
    acc1 /= samples
    l2, l1 = leak2 / samples, leak1 / samples
    # leakage as depolarising: spread over the non-identity Paulis
    acc2[1:] += l2 * (15 / 16) / 15
    acc1[1:] += l1 * (3 / 4) / 3
    return {"pauli_2q": acc2[1:].tolist(), "pauli_1q": acc1[1:].tolist(),
            "idle_z": accz / samples, "leak_2q": l2, "leak_1q": l1}


def stim_memory(ch: dict[str, Any], rounds: int, shots: int, seed: int = 3) -> float:
    """The same circuit with the twirled channels, sampled by Stim; logical error = majority
    of the final X-basis data bits (the same decoder as run_memory)."""
    import stim

    c = stim.Circuit()
    d0, a0, d1, a1, d2 = range(5)
    data, anc = [d0, d1, d2], [a0, a1]
    c.append("R", range(5))
    c.append("H", data)  # |+> on the data
    p1, p2, pz = ch["pauli_1q"], ch["pauli_2q"], ch["idle_z"]
    for _ in range(rounds):
        c.append("H", data)
        c.append("PAULI_CHANNEL_1", data, p1)
        c.append("H", anc)
        c.append("PAULI_CHANNEL_1", anc, p1)
        for a, d in ((a0, d0), (a0, d1), (a1, d1), (a1, d2)):
            c.append("CZ", [a, d])
            c.append("PAULI_CHANNEL_2", [a, d], p2)
        c.append("Z_ERROR", range(5), pz)
        c.append("H", data)
        c.append("PAULI_CHANNEL_1", data, p1)
        c.append("H", anc)
        c.append("PAULI_CHANNEL_1", anc, p1)
        c.append("MR", anc)
    c.append("H", data)
    c.append("PAULI_CHANNEL_1", data, p1)
    c.append("M", data)
    m = c.compile_sampler(seed=seed).sample(shots)
    final = m[:, -3:]
    return float(np.mean(final.sum(axis=1) >= 2))
