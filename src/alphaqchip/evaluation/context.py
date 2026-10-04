"""Monte Carlo evaluation context with provenance (toy-taint) propagation.

All inputs of one candidate evaluation are sampled exactly once per key and
shared between stages, so correlations induced by shared inputs (the same T2
entering a gate error and an idle error) are preserved. Every output records
which keys it was derived from; its provenance is computed with
:meth:`Provenance.derived` (toy taint + weakest-link fidelity).

Independence of *different* inputs is assumed (documented limitation).
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import FidelityLevel, SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.models import Candidate
from alphaqchip.core.provenance import Provenance
from alphaqchip.core.uncertainty import ExactUncertainty, UnknownUncertainty

FloatArray = npt.NDArray[np.float64]

DECLARATIONS_KEY = "candidate.declarations"


@dataclass(frozen=True)
class ProducerInfo:
    name: str
    version: str
    fidelity: FidelityLevel
    is_toy: bool


@dataclass
class Quantity:
    samples: FloatArray
    unit: str
    provenance: Provenance


@dataclass
class EvaluationContext:
    candidate: Candidate
    n_samples: int
    rng: np.random.Generator
    unknown_gsd: float | None = None
    inputs: dict[str, Quantity] = field(default_factory=dict)
    outputs: dict[str, Quantity] = field(default_factory=dict)
    flags: list[str] = field(default_factory=list)
    diagnostics: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        # Structural declarations (booleans, enums, sequences) have no Estimate of
        # their own; they inherit the candidate's toy status.
        if self.candidate.contains_toy:
            prov = Provenance.toy("structural declaration in a candidate built from toy data")
        else:
            prov = Provenance(source_type=SourceType.DESIGN_CHOICE, notes="structural declaration")
        self.inputs[DECLARATIONS_KEY] = Quantity(np.ones(self.n_samples), "", prov)

    # ------------------------------------------------------------- inputs
    def sample(self, key: str, estimate: Estimate, unit: str) -> FloatArray:
        """Sample an input estimate once (cached by key) and return it in ``unit``."""
        if key not in self.inputs:
            if isinstance(estimate.uncertainty, UnknownUncertainty):
                if self.unknown_gsd is None:
                    self.flag(
                        f"{key}: uncertainty unknown, treated as exact (no sampling policy set)"
                    )
                    draws = np.full(self.n_samples, estimate.value)
                else:
                    self.flag(
                        f"{key}: uncertainty unknown, sampled as lognormal x/{self.unknown_gsd:g}"
                    )
                    draws = estimate.sample(self.n_samples, self.rng, unknown_gsd=self.unknown_gsd)
            else:
                draws = estimate.sample(self.n_samples, self.rng)
            self.inputs[key] = Quantity(
                np.asarray(draws, dtype=float), estimate.unit, estimate.provenance
            )
        return self._in_unit(self.inputs[key], unit)

    def inject(self, key: str, estimate: Estimate) -> None:
        """Insert an upstream estimate as if it had been produced by an earlier stage."""
        draws = self.sample(f"upstream.{key}", estimate, estimate.unit)
        self.outputs[key] = Quantity(draws, estimate.unit, estimate.provenance)

    # ------------------------------------------------------------ outputs
    def put(
        self,
        key: str,
        samples: FloatArray | float,
        unit: str,
        *,
        sources: Iterable[str],
        producer: ProducerInfo,
        notes: str | None = None,
    ) -> FloatArray:
        arr = np.broadcast_to(np.asarray(samples, dtype=float), (self.n_samples,)).copy()
        source_keys = sorted(set(sources))
        provenance = Provenance.derived(
            [self.provenance(k) for k in source_keys],
            producer=producer.name,
            producer_fidelity=producer.fidelity,
            producer_is_toy=producer.is_toy,
            input_keys=source_keys,
            producer_version=producer.version,
            notes=notes,
        )
        self.outputs[key] = Quantity(arr, unit, provenance)
        return arr

    # ------------------------------------------------------------ access
    def has(self, key: str) -> bool:
        return key in self.outputs or key in self.inputs

    def get(self, key: str, unit: str | None = None) -> FloatArray:
        q = self.outputs.get(key) or self.inputs.get(key)
        if q is None:
            raise KeyError(f"quantity {key!r} not available (missing upstream stage?)")
        return q.samples if unit is None else self._in_unit(q, unit)

    def provenance(self, key: str) -> Provenance:
        q = self.outputs.get(key) or self.inputs.get(key)
        if q is None:
            raise KeyError(key)
        return q.provenance

    def flag(self, message: str) -> None:
        if message not in self.flags:
            self.flags.append(message)

    def estimates(self, keys: Iterable[str] | None = None) -> dict[str, Estimate]:
        selected = self.outputs.keys() if keys is None else keys
        return {k: to_estimate(self.outputs[k]) for k in sorted(selected) if k in self.outputs}

    @staticmethod
    def _in_unit(q: Quantity, unit: str) -> FloatArray:
        if unit == q.unit:
            return q.samples
        from alphaqchip.core.units import convert

        return np.asarray(convert(q.samples, q.unit, unit), dtype=float)


def to_estimate(q: Quantity) -> Estimate:
    finite = q.samples[np.isfinite(q.samples)]
    if finite.size == q.samples.size and finite.size > 0 and np.all(finite == finite[0]):
        return Estimate(
            value=float(finite[0]),
            unit=q.unit,
            uncertainty=ExactUncertainty(source="constant across Monte Carlo samples"),
            provenance=q.provenance,
        )
    return Estimate.from_samples(q.samples, q.unit, q.provenance)


def rng_for(physics_hash: str, seed: int) -> np.random.Generator:
    """Common random numbers: the same physical candidate gets the same draws."""
    return np.random.default_rng(np.random.SeedSequence([seed, int(physics_hash, 16)]))


def expand_operations(candidate: Candidate, names: Sequence[str]) -> list[str]:
    """Operation names including (recursively) their source operations, deduplicated."""
    out: list[str] = []

    def visit(name: str) -> None:
        for src in candidate.operation(name).source_operations:
            visit(src)
        if name not in out:
            out.append(name)

    for name in names:
        visit(name)
    return out
