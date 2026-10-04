"""Generic active-learning loop.

    candidate pool -> ensemble predictions -> uncertainty -> acquisition
        -> expensive labeller -> dataset -> retrain surrogate

Labelling backends implement :class:`LabelingBackend`. The toy pipeline is a
synchronous labeller; DFT, NequIP training data generation and experiments are
asynchronous and use :class:`QueueLabeler`, which writes labelling requests to a
queue directory (to be turned into SLURM jobs or lab work orders) and collects
results later. Pending labels never enter the training set.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict

from alphaqchip.core.enums import FidelityLevel, SourceType
from alphaqchip.core.provenance import Provenance
from alphaqchip.optimization.acquisition import AcquisitionName, score, select_top
from alphaqchip.optimization.search_space import Genome, SearchSpace
from alphaqchip.surrogate.ensemble import BootstrapEnsemble, RegressorFactory, default_factory
from alphaqchip.surrogate.uncertainty import calibration_report

FloatArray = npt.NDArray[np.float64]


class Label(BaseModel):
    model_config = ConfigDict(frozen=True)
    genome_key: str
    value: float | None
    status: Literal["done", "pending", "failed"]
    provenance: Provenance
    notes: str | None = None


@runtime_checkable
class LabelingBackend(Protocol):
    name: str
    fidelity: FidelityLevel

    def label(self, genomes: Sequence[Genome]) -> list[Label]: ...


class FunctionLabeler:
    """Synchronous labeller from a function genome -> (value, provenance)."""

    def __init__(
        self,
        name: str,
        fidelity: FidelityLevel,
        function: Callable[[Genome], tuple[float, Provenance]],
    ) -> None:
        self.name = name
        self.fidelity = fidelity
        self._function = function

    def label(self, genomes: Sequence[Genome]) -> list[Label]:
        out = []
        for g in genomes:
            value, prov = self._function(g)
            status: Literal["done", "failed"] = "done" if np.isfinite(value) else "failed"
            out.append(
                Label(
                    genome_key=g.key,
                    value=float(value) if status == "done" else None,
                    status=status,
                    provenance=prov,
                )
            )
        return out


class QueueLabeler:
    """Asynchronous labeller: writes requests, later collects results from ``results.jsonl``.

    Used for DFT, NequIP/MACE dataset generation and experimental measurements.
    Each result line: ``{"genome_key": ..., "value": ..., "provenance": {...}}``.
    """

    def __init__(self, name: str, fidelity: FidelityLevel, queue_dir: str | Path) -> None:
        self.name = name
        self.fidelity = fidelity
        self.queue_dir = Path(queue_dir)
        self.queue_dir.mkdir(parents=True, exist_ok=True)

    def label(self, genomes: Sequence[Genome]) -> list[Label]:
        requests = self.queue_dir / "requests.jsonl"
        with requests.open("a") as fh:
            for g in genomes:
                fh.write(
                    json.dumps(
                        {
                            "genome_key": g.key,
                            "genome": g.model_dump(mode="json"),
                            "backend": self.name,
                        }
                    )
                    + "\n"
                )
        pending = Provenance(
            source_type=SourceType.DERIVED, notes=f"pending label from {self.name}"
        )
        return [
            Label(genome_key=g.key, value=None, status="pending", provenance=pending)
            for g in genomes
        ]

    def collect(self) -> list[Label]:
        results = self.queue_dir / "results.jsonl"
        if not results.exists():
            return []
        labels = []
        for line in results.read_text().splitlines():
            if line.strip():
                data = json.loads(line)
                labels.append(
                    Label(
                        genome_key=data["genome_key"],
                        value=data.get("value"),
                        status="done" if data.get("value") is not None else "failed",
                        provenance=Provenance.model_validate(data["provenance"]),
                    )
                )
        return labels


@dataclass
class IterationRecord:
    iteration: int
    selected: list[str]
    labels: list[float | None]
    calibration: dict[str, float]


@dataclass
class ActiveLearningLoop:
    space: SearchSpace
    labeler: LabelingBackend
    rng: np.random.Generator
    acquisition: AcquisitionName = "uncertainty"
    batch_size: int = 8
    pool_size: int = 256
    n_initial: int = 16
    n_members: int = 8
    factory: RegressorFactory = default_factory
    genomes: dict[str, Genome] = field(default_factory=dict)
    labels: dict[str, float] = field(default_factory=dict)
    history: list[IterationRecord] = field(default_factory=list)

    def _ingest(self, genomes: Sequence[Genome], labels: Sequence[Label]) -> list[float | None]:
        by_key = {g.key: g for g in genomes}
        values: list[float | None] = []
        for lab in labels:
            if lab.status == "done" and lab.value is not None:
                self.genomes[lab.genome_key] = by_key[lab.genome_key]
                self.labels[lab.genome_key] = lab.value
            values.append(lab.value)
        return values

    def fit(self) -> BootstrapEnsemble:
        keys = sorted(self.labels)
        X = np.stack([self.space.encode(self.genomes[k]) for k in keys])
        y = np.array([self.labels[k] for k in keys])
        return BootstrapEnsemble(
            self.factory, self.n_members, seed=int(self.rng.integers(2**31))
        ).fit(X, y)

    def run(self, iterations: int) -> list[IterationRecord]:
        initial = [self.space.sample(self.rng) for _ in range(self.n_initial)]
        self._ingest(initial, self.labeler.label(initial))
        for it in range(1, iterations + 1):
            if len(self.labels) < 2:
                break
            model = self.fit()
            pool = [
                g
                for g in (self.space.sample(self.rng) for _ in range(self.pool_size))
                if g.key not in self.labels
            ]
            if not pool:
                break
            X = np.stack([self.space.encode(g) for g in pool])
            mean, std = model.predict(X)
            best = min(self.labels.values())
            chosen_idx = select_top(
                score(self.acquisition, mean, std, rng=self.rng, best=best),
                self.batch_size,
                self.rng,
            )
            chosen = [pool[i] for i in chosen_idx]
            values = self._ingest(chosen, self.labeler.label(chosen))
            done = [(i, v) for i, v in zip(chosen_idx, values, strict=True) if v is not None]
            calib = (
                calibration_report(
                    np.array([v for _, v in done]),
                    mean[[i for i, _ in done]],
                    std[[i for i, _ in done]],
                )
                if done
                else {}
            )
            self.history.append(IterationRecord(it, [g.key for g in chosen], values, calib))
        return self.history
