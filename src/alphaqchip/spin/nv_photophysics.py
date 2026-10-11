"""Room-temperature NV⁻ optical cycle and the dephasing it causes on nuclear spins.

**Model.** A seven-level rate model of the optical cycle:
- ground triplet mS = 0 and ±1;
- excited triplet mS = 0 and ±1;
- the singlet manifold, lumped into one metastable level.

**Rates.** From Robledo et al., New J. Phys. 13, 025013 (2011), arXiv:1010.1192, at 300 K:
- excited-state lifetimes 13.7 ns (mS = 0) and 7.3 ns (mS = ±1);
- intersystem-crossing probabilities 0.14 (mS = 0) and 0.55 (mS = ±1);
- singlet lifetime 176 ns, from tau_0 = 371 ns and Delta E = 16.6 meV;
- singlet decay to mS = 0 versus mS = ±1 in the ratio 1.15 : 1.

The optical pumping rate is a free parameter: the excitation rate, set by the laser power.

**Why it matters for QEC.** Room-temperature syndrome readout is repetitive, about 10³ laser
resets per readout. In each reset, the electron leaves mS = -1 at a random time. A nuclear spin
coupled by A_zz picks up a random phase 2 pi A_zz times the mS = -1 dwell time (and A_es times
the excited-state dwell). Its variance per reset gives the nuclear phase-flip probability per
reset, p = (1 - exp(-var/2)) / 2.

The mean phase is deterministic for a known initial electron state and is removed as a frame
update.

**Check.** :func:`unden_check` compares the model with the one measured number available:
Unden et al. (PRL 116, 230502, 2016) observed about 95 % of a 50 kHz ¹³C's coherence after
more than 20 resets at room temperature.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

# Robledo et al. 2011 (300 K): excited lifetimes and ISC probabilities -> rates (1/s)
TAU_ES0, TAU_ES1 = 13.7e-9, 7.3e-9
P_ISC0, P_ISC1 = 0.14, 0.55
TAU_SINGLET_300K = 371e-9 * (1.0 - math.exp(-16.6e-3 / (8.617333e-5 * 300.0)))  # ~176 ns
SINGLET_RATIO = 1.15  # k(singlet -> mS = 0) / k(singlet -> mS = +-1)


@dataclass(frozen=True)
class OpticalCycle:
    """Rates (1/s) of the room-temperature cycle; ``excitation`` is the pumping rate."""

    excitation: float = 50e6  # 1/s per ground spin state (laser-power dependent)
    tau_es0: float = TAU_ES0
    tau_es1: float = TAU_ES1
    p_isc0: float = P_ISC0
    p_isc1: float = P_ISC1
    tau_singlet: float = TAU_SINGLET_300K
    singlet_ratio: float = SINGLET_RATIO

    def rate_matrix(self) -> np.ndarray:
        """Q[i, j]: rate i -> j. Levels: 0 g0, 1 g-1, 2 e0, 3 e-1, 4 singlet (the mS = +1
        branch behaves as mS = -1 and is lumped with it)."""
        q = np.zeros((5, 5))
        q[0, 2] = q[1, 3] = self.excitation
        q[2, 0] = (1 - self.p_isc0) / self.tau_es0
        q[2, 4] = self.p_isc0 / self.tau_es0
        q[3, 1] = (1 - self.p_isc1) / self.tau_es1
        q[3, 4] = self.p_isc1 / self.tau_es1
        f0 = self.singlet_ratio / (1.0 + self.singlet_ratio)
        q[4, 0] = f0 / self.tau_singlet
        q[4, 1] = (1 - f0) / self.tau_singlet
        return q


def dwell_phase_statistics(
    cycle: OpticalCycle,
    a_gs_hz: float,
    a_es_hz: float | None = None,
    duration: float = 1.0e-6,
    start: int = 1,
    trajectories: int = 20000,
    seed: int = 0,
) -> tuple[float, float]:
    """(mean, variance) of the nuclear phase (rad) accumulated during one laser reset of
    ``duration``, starting in ground level ``start`` (1: mS = -1, 0: mS = 0), by a Gillespie
    simulation of the cycle. The phase grows at 2 pi a_gs in g-1, 2 pi a_es in e-1 and 0 in
    mS = 0 and the singlet (spin-zero states, no hyperfine field); phases relative to mS = 0."""
    a_es = a_gs_hz if a_es_hz is None else a_es_hz
    q = cycle.rate_matrix()
    out_rate = q.sum(axis=1)
    weight = np.array([0.0, 2 * math.pi * a_gs_hz, 0.0, 2 * math.pi * a_es, 0.0])
    rng = np.random.default_rng(seed)
    phases = np.empty(trajectories)
    for k in range(trajectories):
        t, level, phi = 0.0, start, 0.0
        while True:
            dwell = rng.exponential(1.0 / out_rate[level])
            step = min(dwell, duration - t)
            phi += weight[level] * step
            t += step
            if t >= duration:
                break
            probs = q[level] / out_rate[level]
            level = int(rng.choice(5, p=probs))
        phases[k] = phi
    return float(np.mean(phases)), float(np.var(phases))


def phase_flip_per_reset(variance: float) -> float:
    """Phase-flip probability of a Gaussian random phase of the given variance."""
    return 0.5 * (1.0 - math.exp(-variance / 2.0))


def unden_check(
    excitation: float = 50e6, duration: float = 1.0e-6, resets: int = 20
) -> dict[str, float]:
    """Coherence of a 50 kHz near-axial ¹³C after ``resets`` laser resets (half started from
    mS = -1, as in the Unden et al. 2016 measurement prepared in |0> or |-1>), to compare with
    the measured ~0.95 after > 20 resets."""
    cyc = OpticalCycle(excitation=excitation)
    _, var1 = dwell_phase_statistics(cyc, 50e3, duration=duration, start=1)
    _, var0 = dwell_phase_statistics(cyc, 50e3, duration=duration, start=0)
    # first reset from the prepared state, later ones from mS = 0 (repolarised)
    var_first = 0.5 * (var0 + var1)
    total = var_first + (resets - 1) * var0
    return {
        "variance_first_reset": var_first,
        "variance_per_later_reset": var0,
        "coherence_after_resets": math.exp(-total / 2.0),
        "measured": 0.95,
    }


# ---------------------------------------------------- exact (analytic) coherence
def _generator(cycle: OpticalCycle) -> np.ndarray:
    q = cycle.rate_matrix()
    return q - np.diag(q.sum(axis=1))


def reset_propagator(
    cycle: OpticalCycle, a_gs_hz: float, a_es_hz: float | None, duration: float
) -> np.ndarray:
    """exp((G + i W) T): its (start, end) element is E[exp(i phase); end level | start] for a
    nuclear spin coupled by a_gs (ground mS = -1) and a_es (excited mS = -1), exact for the
    rate model (characteristic function of the accumulated phase)."""
    from scipy.linalg import expm

    a_es = a_gs_hz if a_es_hz is None else a_es_hz
    w = np.diag([0.0, 2 * math.pi * a_gs_hz, 0.0, 2 * math.pi * a_es, 0.0]).astype(complex)
    return np.asarray(expm((_generator(cycle).astype(complex) + 1j * w) * duration))


#: conditional microwave pi pulse: swaps ground mS = 0 and mS = -1 (levels 0 and 1)
_PI = np.eye(5)
_PI[[0, 1]] = _PI[[1, 0]]


def readout_coherence(
    cycle: OpticalCycle,
    a_gs_hz: float,
    repetitions: int,
    reset: float = 1.0e-6,
    flips: bool = True,
    a_es_hz: float | None = None,
) -> complex:
    """E[exp(i phase)] of a data nucleus over a repetitive readout of ``repetitions`` cycles:
    each cycle a microwave pi pulse (if ``flips``: the readout nucleus is in the state that
    flips the electron) followed by a laser reset of length ``reset``. The electron starts in
    mS = 0. Exact within the rate model; |result| is the remaining coherence, its phase the
    deterministic (correctable) part."""
    one = reset_propagator(cycle, a_gs_hz, a_es_hz, reset)
    step = (_PI if flips else np.eye(5)) @ one
    vec = np.zeros(5, dtype=complex)
    vec[0] = 1.0
    # N cycles: v <- v @ step, by repeated squaring
    mat = np.linalg.matrix_power(step, repetitions)
    return complex(np.sum(vec @ mat))


def readout_phase_flip(
    cycle: OpticalCycle,
    a_gs_hz: float,
    repetitions: int,
    reset: float = 1.0e-6,
    a_es_hz: float | None = None,
) -> float:
    """Phase-flip probability of a data nucleus per repetitive readout, averaged over the two
    readout outcomes (the flipping and the non-flipping branch), after removal of the
    deterministic phase: p = (1 - |E[exp(i phase)]|) / 2."""
    p = 0.0
    for flips in (True, False):
        c = abs(readout_coherence(cycle, a_gs_hz, repetitions, reset, flips, a_es_hz))
        p += 0.5 * (1.0 - c) / 2.0
    return p
