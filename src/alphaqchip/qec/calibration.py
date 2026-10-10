"""Circuit-level calibration of the surface-code law for one design's noise mix.

Running Stim for every Monte Carlo sample is infeasible. Instead, the design's
median circuit noise model (its *mix* of 1q, 2q, measurement, reset and idle
errors) is simulated at several overall strengths ``s`` (every error
probability times ``s``) with Stim sampling + PyMatching decoding:

1. Bracket the threshold: below it the larger distance has the lower logical
   error per round, above it not (a scrambled memory, per-shot error near 0.5,
   counts as above). The crossing is kept as a diagnostic.
2. Simulate points below the crossing and fit p_L = A (p / p_th)^((d+1)/2)
   (:func:`~alphaqchip.qec.logical_qubit.calibrate_toy_model`) with p the
   design's p_eff scaled by ``s``. The result replaces the global toy law for
   this design, so Monte Carlo samples keep their spread through p_eff.
   ``threshold_scale`` = p_th / p_eff: above 1 the design is below threshold by
   that factor; below 1 every error rate must shrink by that factor. (Just
   above threshold the d-curves run almost together until the memory
   scrambles, so the fitted law locates the threshold more robustly than the
   interpolated crossing.)
3. Simulate the design point itself (``s = 1``) at the design distances.

Results are cached by the noise mix (channel rates rounded to three
significant digits), p_eff, the settings and the seed, so repeated designs in
a search are simulated once.
"""

from __future__ import annotations

import math
from collections import OrderedDict
from dataclasses import dataclass, field

import numpy as np

from alphaqchip.qec.interfaces import per_round_from_per_shot, wilson_interval
from alphaqchip.qec.logical_qubit import ToySurfaceCodeModel, calibrate_toy_model
from alphaqchip.qec.noise_model import CircuitNoiseModel
from alphaqchip.qec.pymatching_adapter import sample_logical_errors
from alphaqchip.qec.stim_adapter import build_memory_circuit


@dataclass(frozen=True)
class CalibrationSettings:
    distances: tuple[int, int] = (3, 5)  # pair used to bracket and fit
    design_distances: tuple[int, ...] = (3, 5, 7)
    max_shots: int = 100_000
    target_errors: int = 200
    fit_scales: tuple[float, ...] = (0.25, 0.5)  # multiples of the crossing
    max_bracket_steps: int = 12
    seed: int = 0


#: Per-shot logical error at which a memory counts as scrambled. Near a real
#: threshold the per-shot error is ~0.1-0.3; close to 0.5 the per-round
#: inversion amplifies shot noise, so such points carry no ordering information.
SCRAMBLED_PER_SHOT = 0.4


@dataclass(frozen=True)
class SimulatedPoint:
    scale: float
    distance: int
    errors: int
    shots: int
    per_round: float  # 0.5 when scrambled
    ci_low: float
    ci_high: float
    scrambled: bool = False


@dataclass(frozen=True)
class CircuitCalibration:
    p_eff_reference: float  # p_eff of the design's median noise (scale 1)
    threshold_scale: float | None  # p_th / p_eff (fit), else the crossing; None: not found
    crossing: tuple[float, float, float] | None  # (below, interpolated, above) scales
    model: ToySurfaceCodeModel | None  # in p_eff units; None: fit not possible
    points: tuple[SimulatedPoint, ...]
    design_point: tuple[SimulatedPoint, ...]
    notes: tuple[str, ...] = field(default=())


def simulate(
    noise: CircuitNoiseModel,
    scale: float,
    distance: int,
    settings: CalibrationSettings,
    basis: str = "z",
) -> SimulatedPoint:
    circuit = build_memory_circuit(noise.scaled(scale), distance, basis=basis)  # type: ignore[arg-type]
    errors, shots = sample_logical_errors(
        circuit,
        max_shots=settings.max_shots,
        target_errors=settings.target_errors,
        seed=settings.seed,
    )
    lo, hi = wilson_interval(errors, shots)
    scrambled = errors / shots >= SCRAMBLED_PER_SHOT
    return SimulatedPoint(
        scale=scale,
        distance=distance,
        errors=errors,
        shots=shots,
        per_round=0.5 if scrambled else per_round_from_per_shot(errors / shots, distance),
        ci_low=per_round_from_per_shot(lo, distance),
        ci_high=0.5 if scrambled else per_round_from_per_shot(hi, distance),
        scrambled=scrambled,
    )


def _log_ratio(small: SimulatedPoint, large: SimulatedPoint) -> float | None:
    """log(p_L(large d) / p_L(small d)); +inf if either is scrambled (above threshold);
    None if either saw no logical error."""
    if small.scrambled or large.scrambled:
        return math.inf
    if small.errors == 0 or large.errors == 0:
        return None
    return math.log(large.per_round / small.per_round)


_CACHE: OrderedDict[tuple[object, ...], CircuitCalibration] = OrderedDict()
_CACHE_SIZE = 512


def calibrate(
    noise: CircuitNoiseModel,
    p_eff: float,
    settings: CalibrationSettings | None = None,
    *,
    start_scale: float = 1.0,
    basis: str = "z",
) -> CircuitCalibration:
    """Calibrate the surface-code law for this noise mix (see the module docstring), in a
    Z-basis (default) or X-basis memory."""
    settings = settings or CalibrationSettings()
    key = (*_cache_key(noise, p_eff, settings, start_scale), basis, noise.idle_pauli)
    if key in _CACHE:
        _CACHE.move_to_end(key)
        return _CACHE[key]
    result = _calibrate(noise, p_eff, settings, start_scale, basis)
    _CACHE[key] = result
    if len(_CACHE) > _CACHE_SIZE:
        _CACHE.popitem(last=False)
    return result


def _cache_key(
    noise: CircuitNoiseModel, p_eff: float, settings: CalibrationSettings, start_scale: float
) -> tuple[object, ...]:
    def rounded(x: float) -> float:
        return float(f"{x:.3g}") if x > 0 else 0.0

    rates = tuple(rounded(v) for v in noise.stim_channels().values())
    return (rates, rounded(p_eff), settings, rounded(start_scale))


def _calibrate(
    noise: CircuitNoiseModel,
    p_eff: float,
    settings: CalibrationSettings,
    start_scale: float,
    basis: str = "z",
) -> CircuitCalibration:
    d_small, d_large = settings.distances
    notes: list[str] = []
    points: dict[tuple[float, int], SimulatedPoint] = {}

    def run(scale: float, distance: int) -> SimulatedPoint:
        if (scale, distance) not in points:
            points[(scale, distance)] = simulate(noise, scale, distance, settings, basis)
        return points[(scale, distance)]

    # 1. bracket the crossing of p_L(d_small) and p_L(d_large)
    below: tuple[float, float] | None = None  # (scale, log ratio < 0)
    above: tuple[float, float] | None = None  # (scale, log ratio >= 0)
    scale = start_scale
    for _ in range(settings.max_bracket_steps):
        ratio = _log_ratio(run(scale, d_small), run(scale, d_large))
        if ratio is None:  # too few errors to compare: stronger noise
            scale *= 4.0
            continue
        if ratio < 0:
            below = (scale, ratio) if below is None or scale > below[0] else below
        else:
            above = (scale, ratio) if above is None or scale < above[0] else above
        if below and above:
            width = above[0] / below[0]
            if width <= 1.25 or (width <= 2.0 + 1e-9 and math.isfinite(above[1])):
                break
            scale = math.sqrt(below[0] * above[0])  # bisect geometrically
        elif above is None:
            scale *= 2.0
        else:
            scale /= 2.0
    threshold_scale = None
    crossing = None
    if below and above:
        (s0, r0), (s1, r1) = below, above
        if math.isfinite(r1):  # log ratio crosses zero, interpolated in log scale
            t = -r0 / (r1 - r0)
            threshold_scale = math.exp(math.log(s0) + t * (math.log(s1) - math.log(s0)))
        else:
            threshold_scale = math.sqrt(s0 * s1)
            notes.append(
                f"crossing located within a factor {s1 / s0:.2g} (the next stronger noise "
                "already scrambles the memory)"
            )
        crossing = (below[0], threshold_scale, above[0])
    else:
        notes.append("threshold not bracketed within the scan; toy law kept")

    # 2. fit the law below the crossing
    model = None
    if threshold_scale is not None and p_eff > 0:
        for factor in settings.fit_scales:
            for d in (d_small, d_large):
                run(threshold_scale * factor, d)
        fit_points = [
            (p.scale * p_eff, p.distance, p.per_round)
            for p in points.values()
            if p.scale < threshold_scale and p.errors >= 10 and p.per_round <= 0.2
        ]
        try:
            model = calibrate_toy_model(fit_points)
            threshold_scale = model.threshold / p_eff
        except ValueError:
            notes.append("too few resolved points below threshold for a fit")

    # 3. the design point itself
    design = tuple(run(1.0, d) for d in settings.design_distances)
    return CircuitCalibration(
        p_eff_reference=p_eff,
        threshold_scale=threshold_scale,
        crossing=crossing,
        model=model,
        points=tuple(sorted(points.values(), key=lambda p: (p.scale, p.distance))),
        design_point=design,
        notes=tuple(notes),
    )


def median_noise_model(
    rates: dict[str, np.ndarray],
    t_round_s: float,
    provenance: object = None,
    idle_pauli: tuple[float, float, float] | None = None,
) -> CircuitNoiseModel:
    """Median per-operation error rates (Monte Carlo arrays) as one circuit noise model."""

    def med(name: str) -> float:
        values = np.asarray(rates.get(name, 0.0), dtype=float)
        finite = values[np.isfinite(values)]
        return float(np.clip(np.median(finite), 0.0, 1.0)) if finite.size else 0.0

    return CircuitNoiseModel(
        p_1q=med("p_1q"),
        p_2q=med("p_2q"),
        p_meas=med("p_meas"),
        p_reset=med("p_reset"),
        p_idle=med("p_idle"),
        p_leak=med("p_leak"),
        erasure_fraction_2q=med("erasure_fraction_2q"),
        t_round_s=t_round_s,
        idle_pauli=idle_pauli,
    )
