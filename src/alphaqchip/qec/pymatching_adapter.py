"""Monte Carlo logical-error estimation with Stim sampling + PyMatching decoding.

This is a genuine circuit-level simulation of the *stated* noise model
(fidelity class F5 for the QEC step). Its result is only as meaningful as the
noise model fed in; toy inputs keep the result toy.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from alphaqchip.core.enums import FidelityLevel, QECCodeFamily, SourceType
from alphaqchip.core.provenance import Provenance, package_versions
from alphaqchip.qec.interfaces import LogicalErrorEstimate, per_round_from_per_shot, wilson_interval
from alphaqchip.qec.noise_model import CircuitNoiseModel
from alphaqchip.qec.stim_adapter import build_memory_circuit


def is_available() -> bool:
    try:
        import pymatching  # noqa: F401
        import stim  # noqa: F401
    except ImportError:
        return False
    return True


def count_logical_errors(circuit: Any, shots: int, seed: int | None = None) -> int:
    try:
        import pymatching
    except ImportError as exc:
        raise ImportError('PyMatching is optional: pip install -e ".[qec]"') from exc
    sampler = circuit.compile_detector_sampler(seed=seed)
    detectors, observables = sampler.sample(shots, separate_observables=True)
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True)
    )
    predictions = matching.decode_batch(detectors)
    return int(np.sum(np.any(predictions != observables, axis=1)))


def sample_logical_errors(
    circuit: Any,
    *,
    max_shots: int,
    target_errors: int | None = None,
    batch: int = 1024,
    seed: int | None = None,
) -> tuple[int, int]:
    """(logical errors, shots): decode growing batches until ``target_errors`` errors
    have been seen or ``max_shots`` shots taken (deterministic for a fixed seed)."""
    try:
        import pymatching
    except ImportError as exc:
        raise ImportError('PyMatching is optional: pip install -e ".[qec]"') from exc
    sampler = circuit.compile_detector_sampler(seed=seed)
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True)
    )
    errors = shots = 0
    size = batch
    while shots < max_shots and (target_errors is None or errors < target_errors):
        n = min(size, max_shots - shots)
        detectors, observables = sampler.sample(n, separate_observables=True)
        predictions = matching.decode_batch(detectors)
        errors += int(np.sum(np.any(predictions != observables, axis=1)))
        shots += n
        size = min(2 * size, 65_536)
    return errors, shots


class StimMatchingEstimator:
    name = "stim+pymatching"
    fidelity = FidelityLevel.F5_OPEN_SYSTEM
    is_toy = False

    def __init__(
        self, shots: int = 20_000, seed: int | None = 0, target_errors: int | None = None
    ) -> None:
        """``shots`` is the maximum; with ``target_errors`` sampling stops once that many
        logical errors have been seen (adaptive)."""
        self.shots = shots
        self.seed = seed
        self.target_errors = target_errors

    def estimate(
        self, noise: CircuitNoiseModel, distance: int, rounds: int | None = None
    ) -> LogicalErrorEstimate:
        rounds = rounds or distance
        circuit = build_memory_circuit(noise, distance, rounds)
        k, n = sample_logical_errors(
            circuit, max_shots=self.shots, target_errors=self.target_errors, seed=self.seed
        )
        p_shot = k / n
        lo, hi = wilson_interval(k, n)
        versions = package_versions(["stim", "pymatching"])
        inputs = [noise.provenance] if noise.provenance is not None else []
        provenance = Provenance.derived(
            inputs,
            producer=self.name,
            producer_fidelity=self.fidelity,
            producer_is_toy=False,
            producer_version=", ".join(f"{pkg}={ver}" for pkg, ver in versions.items()),
            notes="Stim rotated_memory_z + PyMatching MWPM; see CircuitNoiseModel.stim_parameters",
        )
        if noise.provenance is None:
            provenance = provenance.model_copy(update={"source_type": SourceType.SIMULATION})
        return LogicalErrorEstimate(
            code=QECCodeFamily.ROTATED_SURFACE,
            distance=distance,
            rounds=rounds,
            logical_error_per_shot=p_shot,
            logical_error_per_round=per_round_from_per_shot(p_shot, rounds),
            ci_low_per_round=per_round_from_per_shot(lo, rounds),
            ci_high_per_round=per_round_from_per_shot(hi, rounds),
            shots=n,
            method=self.name,
            provenance=provenance,
        )
