"""Per-round statistics of a spin's own relaxation (device-level screens of strict mode).

The strict pipeline counts every spin flip as a spin-1/2 flip at rate 1/(2 T1), with a
field kick |Delta m| = 1 on the spins around it. A spin with S > 1/2 relaxes through several
jumps:
- some change m by 2, which kicks the other spins twice as hard;
- some leave the two levels that hold the qubit (leakage);
- for the same measured T1 (from <Sz>) there are more of them.

This module turns a relaxation model into, per QEC round:
- **jump probabilities** by kick size and kind. A jump between the encoded levels is a bit
  flip; a jump out of them is leakage.
- **the encoded qubit's own channel**, twirled to Pauli errors, with leakage kept apart.
- **the dephasing those jumps cause on other spins.** These are the lattice sums of the
  strict pipeline's echo-refocused telegraph model. A jump at a uniform time u of a round of
  length t, by |Delta m| = k through a coupling J, leaves a Z error with probability
  <sin^2(k pi J t u / 2)>_u.

Models:
- :func:`spin_half`: the strict model.
- :func:`spin_one`: an S = 1 partner, jumps 0 <-> +-1 at W = 1/(3 T1). It is either re-pumped
  to m = 0 or holds an encoded state {0, -1}.
- :func:`multiplet`: the N@C60 electron (S = 3/2), Lindblad model fitted to measured
  coherence ratios (:class:`alphaqchip.spin.device_sim.NC60Relaxation`).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import expm

from alphaqchip.spin.device_sim import (
    Encoding,
    NC60Relaxation,
    level_index,
    liouvillian,
    s1_collapse_operators,
)
from alphaqchip.spin.noise import pauli_twirled_idle

Kind = str  # "flip" (inside the encoding) or "leak" (out of it)


@dataclass(frozen=True)
class FlipStats:
    """Per-round relaxation statistics of one spin holding a two-level encoding."""

    label: str
    #: ordered (|Delta m|, kind, probability per round): one entry per jump category
    categories: tuple[tuple[int, Kind, float], ...]
    own_pauli: tuple[float, float, float]  # twirled channel of the encoded qubit (no leakage)
    leak: float  # probability per round of leaving the encoding
    notes: str = ""
    extra: dict[str, float] = field(default_factory=dict)

    @property
    def kicks(self) -> dict[int, float]:
        out: dict[int, float] = {}
        for k, _, q in self.categories:
            out[k] = out.get(k, 0.0) + q
        return out

    @property
    def events(self) -> float:
        return sum(q for _, _, q in self.categories)

    @property
    def flips(self) -> float:
        return sum(q for _, kind, q in self.categories if kind == "flip")


# ------------------------------------------------------------------ models
def spin_half(t: float, t1: float, t2: float) -> FlipStats:
    """The strict model: flips at 1/(2 T1), kick 1; own channel the Pauli-twirled T1/T2 idle."""
    q = -math.expm1(-t / (2.0 * t1))
    px, py, pz = (float(np.asarray(x)) for x in pauli_twirled_idle(t, t1, t2))
    return FlipStats("spin 1/2 (strict model)", ((1, "flip", q),), (px, py, pz), 0.0)


def encoded_channel(
    c_ops: Sequence[np.ndarray], dim: int, levels: tuple[int, int], t: float
) -> tuple[float, float, float, float]:
    """(p_x, p_y, p_z, leakage) of the encoded qubit (basis indices ``levels``) after a time t
    of the Lindblad dynamics with collapse operators ``c_ops`` (no Hamiltonian): Pauli
    transfer diagonal of the projected map, twirled."""
    lv = liouvillian(np.zeros((dim, dim), dtype=complex), c_ops)
    sup = expm(lv * t)
    v = np.zeros((dim, 2), dtype=complex)
    v[levels[0], 0] = v[levels[1], 1] = 1.0
    paulis = {
        "I": np.eye(2, dtype=complex),
        "X": np.array([[0, 1], [1, 0]], dtype=complex),
        "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
        "Z": np.diag([1.0, -1.0]).astype(complex),
    }
    lam = {}
    for name, p in paulis.items():
        rho = v @ (p / 2.0) @ v.conj().T
        out = (sup @ rho.reshape(-1, order="F")).reshape(dim, dim, order="F")
        lam[name] = float(np.real(np.trace(p @ (v.conj().T @ out @ v))))
    leak = 1.0 - lam["I"]
    px = (lam["I"] + lam["X"] - lam["Y"] - lam["Z"]) / 4.0
    py = (lam["I"] - lam["X"] + lam["Y"] - lam["Z"]) / 4.0
    pz = (lam["I"] - lam["X"] - lam["Y"] + lam["Z"]) / 4.0
    return max(px, 0.0), max(py, 0.0), max(pz, 0.0), max(leak, 0.0)


def _categories(
    rates: np.ndarray, m: Sequence[float], encoded: Sequence[int], t: float, sources: Sequence[int]
) -> tuple[tuple[int, Kind, float], ...]:
    """Jump probabilities per round by (|Delta m|, kind), averaged over the ``sources`` levels
    (the levels the spin sits in); ``rates[i, j]`` is the rate i -> j. All four categories are
    listed (also when empty), kick sizes 1 and 2."""
    out = []
    for k in (1, 2):
        for kind in ("flip", "leak"):
            rate = float(
                np.mean(
                    [
                        sum(
                            rates[i, j]
                            for j in range(len(m))
                            if j != i
                            and abs(abs(m[j] - m[i]) - k) < 1e-9
                            and ((j in encoded) == (kind == "flip"))
                        )
                        for i in sources
                    ]
                )
            )
            out.append((k, kind, -math.expm1(-rate * t)))
    return tuple(out)


def spin_one(t: float, t1: float, t2: float, *, pumped: bool) -> FlipStats:
    """S = 1 with jumps 0 <-> +-1 at W = 1/(3 T1) (the population of m = 0 relaxes at 3W, the
    optically measured T1) and the encoding {0, -1}. ``pumped``: re-initialised to m = 0
    every round (a partner that holds no data), so its jumps start from m = 0; otherwise it
    holds a random encoded state."""
    w = 1.0 / (3.0 * t1)
    rates = np.zeros((3, 3))  # levels m = +1, 0, -1
    for a, b in ((0, 1), (1, 0), (2, 1), (1, 2)):
        rates[a, b] = w
    m = [1.0, 0.0, -1.0]
    encoded = [1, 2]
    sources = [1] if pumped else encoded
    cats = _categories(rates, m, encoded, t, sources)
    px, py, pz, leak = encoded_channel(s1_collapse_operators(t1, t2, 0, [3]), 3, (1, 2), t)
    label = "S = 1, re-pumped to m = 0" if pumped else "S = 1, encoded {0, -1}"
    return FlipStats(label, cats, (px, py, pz), 0.0 if pumped else leak)


def multiplet(t: float, relax: NC60Relaxation, encoding: Encoding) -> FlipStats:
    """S = 3/2 (N@C60) with the Lindblad model ``relax`` and a two-level ``encoding``."""
    m = [1.5, 0.5, -0.5, -1.5]
    idx = [level_index(1.5, x) for x in encoding]
    cats = _categories(relax.jump_rates(), m, idx, t, idx)
    px, py, pz, leak = encoded_channel(relax.operators(), 4, (idx[0], idx[1]), t)
    name = "inner" if tuple(encoding) == (0.5, -0.5) else "outer"
    return FlipStats(
        f"S = 3/2, {name} encoding, f_rank1 = {relax.f_rank1:g}",
        cats,
        (px, py, pz),
        leak,
        extra={"f_rank1": relax.f_rank1},
    )


# ------------------------------------------------------------- dephasing
def kick_error(x: float, k: int) -> float:
    """Z-error probability of one jump with |Delta m| = k at a uniform time of an
    echo-refocused round, through a coupling with x = pi J t: <sin^2(k x u / 2)>_u."""
    y = k * x
    return 0.5 * (1.0 - math.sin(y) / y) if y > 0 else 0.0


def lattice_dephasing(stats: FlipStats, j_nn_hz: float, t: float, shells: int = 6) -> float:
    """Per-round Z error of one spin from the jumps of the identical spins of every other cell
    of a square lattice (J(r) = J_nn / r^3), as the strict pipeline's neighbour flips but with
    the jump statistics ``stats`` (the strict model for :func:`spin_half`)."""
    total = 0.0
    for m in range(-shells, shells + 1):
        for n in range(-shells, shells + 1):
            if m == 0 and n == 0:
                continue
            x = math.pi * abs(j_nn_hz) * t / (m * m + n * n) ** 1.5
            total += sum(q * kick_error(x, k) for k, _, q in stats.categories)
    return min(total, 0.5)


def cross_dephasing(
    stats: FlipStats,
    j_pe_hz: float,
    r_pe_nm: float,
    pitch_nm: float,
    t: float,
    shells: int = 6,
) -> tuple[float, float]:
    """Per-round Z error of a molecule from the jumps of the partner spins: (its own cell's
    partner, every other cell's partner). Each partner sits on the field line below its
    molecule at r; its coupling to the molecule of cell (m, n) is
    J (r^3 / 2) |1 - 3 r^2 / d^2| / d^3 with d^2 = (m^2 + n^2) a^2 + r^2 (as the strict model)."""
    own = sum(q * kick_error(math.pi * abs(j_pe_hz) * t, k) for k, _, q in stats.categories)
    others = 0.0
    for m in range(-shells, shells + 1):
        for n in range(-shells, shells + 1):
            if m == 0 and n == 0:
                continue
            d2 = (m * m + n * n) * pitch_nm**2 + r_pe_nm**2
            j_x = abs(j_pe_hz) * (r_pe_nm**3 / 2.0) * abs(1.0 - 3.0 * r_pe_nm**2 / d2) / d2**1.5
            x = math.pi * j_x * t
            others += sum(q * kick_error(x, k) for k, _, q in stats.categories)
    return min(own, 0.5), min(others, 0.5)


def compose_z(split: Sequence[float], f: float) -> list[float]:
    """Pauli probabilities (x, y, z) after an extra Z error with probability ``f``."""
    px, py, pz = split
    pi = 1.0 - px - py - pz
    return [px * (1 - f) + py * f, py * (1 - f) + px * f, pz * (1 - f) + pi * f]


def idle_channel(own: FlipStats, z_errors: Sequence[float]) -> tuple[float, tuple[float, ...]]:
    """Idle error per round (total, Pauli split) of an encoded spin: its own channel, extra
    independent Z errors (flips of other spins), and its leakage removed by an ideal
    leakage-reduction step each round (a random encoded state: I, X, Y, Z with 1/4 each)."""
    split = list(own.own_pauli)
    for f in z_errors:
        split = compose_z(split, f)
    split = [s + own.leak / 4.0 for s in split]
    total = sum(split)
    if total <= 0:
        return 0.0, (1 / 3, 1 / 3, 1 / 3)
    return total, tuple(s / total for s in split)
