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
from alphaqchip.core.uncertainty import (
    SUMMARY_QUANTILES,
    EmpiricalUncertainty,
    ExactUncertainty,
    UnknownUncertainty,
)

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
    nominal: bool = False  # every input at its stated value (no sampling of uncertainty)
    inputs: dict[str, Quantity] = field(default_factory=dict)
    outputs: dict[str, Quantity] = field(default_factory=dict)
    flags: list[str] = field(default_factory=list)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    # summary of each output, reused while the output object is unchanged
    _summaries: dict[str, tuple[Quantity, Estimate]] = field(default_factory=dict, repr=False)
    # derived provenances by (input provenance identities, producer, notes): immutable
    _derived: dict[tuple[Any, ...], Provenance] = field(default_factory=dict, repr=False)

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
            if self.nominal:
                draws = np.full(self.n_samples, estimate.value)
            elif isinstance(estimate.uncertainty, UnknownUncertainty):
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
        parents = [self.provenance(k) for k in source_keys]
        memo = (tuple(source_keys), tuple(map(id, parents)), producer, notes)
        provenance = self._derived.get(memo)
        if provenance is None:  # parents stay referenced by outputs, so their ids are unique
            provenance = Provenance.derived(
                parents,
                producer=producer.name,
                producer_fidelity=producer.fidelity,
                producer_is_toy=producer.is_toy,
                input_keys=source_keys,
                producer_version=producer.version,
                notes=notes,
            )
            self._derived[memo] = provenance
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
        selected = sorted(k for k in (self.outputs.keys() if keys is None else keys))
        selected = [k for k in selected if k in self.outputs]
        stale = [  # summarise each output once; a re-put creates a new Quantity object
            k
            for k in selected
            if (cached := self._summaries.get(k)) is None or cached[0] is not self.outputs[k]
        ]
        quantities = [self.outputs[k] for k in stale]
        for key, quantity, estimate in zip(
            stale, quantities, to_estimates(quantities), strict=True
        ):
            self._summaries[key] = (quantity, estimate)
        return {k: self._summaries[k][1] for k in selected}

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


def to_estimates(quantities: Sequence[Quantity]) -> list[Estimate]:
    """:func:`to_estimate` for many outputs: finite, varying samples are summarised in one
    vectorised pass (row-wise numpy reductions give the same values as per-array calls)."""
    out: list[Estimate | None] = [None] * len(quantities)
    batch = []
    for i, q in enumerate(quantities):
        s = q.samples
        if s.size and np.all(np.isfinite(s)) and not np.all(s == s[0]):
            batch.append(i)
        else:  # constant (exact) or with non-finite draws
            out[i] = to_estimate(q)
    if batch:
        matrix = np.stack([quantities[i].samples for i in batch])
        quantiles = np.quantile(matrix, list(SUMMARY_QUANTILES.values()), axis=1)
        means, stds = np.mean(matrix, axis=1), np.std(matrix, axis=1)
        for j, i in enumerate(batch):
            q = quantities[i]
            summary = EmpiricalUncertainty(
                mean=float(means[j]),
                std=float(stds[j]),
                quantiles={
                    k: float(v) for k, v in zip(SUMMARY_QUANTILES, quantiles[:, j], strict=True)
                },
                n_samples=int(q.samples.size),
                fraction_nonfinite=0.0,
                source="Monte Carlo propagation",
            )
            out[i] = Estimate(
                value=float(quantiles[2, j]),
                unit=q.unit,
                uncertainty=summary,
                provenance=q.provenance,
            )
    return [e for e in out if e is not None]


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
