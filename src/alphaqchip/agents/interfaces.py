"""Hierarchical design-agent interfaces.

Levels (``DesignLevel``): 1 material/molecule, 2 qubit unit cell, 3 coupling and
readout, 4 graph/topology, 5 placement, 6 controls, 7 QEC, 8 manufacturing and
cost. A policy acts on one level at a time by assigning that level's search
variables; the episode ends with a full candidate evaluated by the pipeline,
and the reward is logical performance under cost, temperature, power and
manufacturability constraints.

This mirrors the decomposition idea of AlphaChip-style placement agents; this
repository is not affiliated with DeepMind or AlphaChip. Level 5 (placement)
has a trained agent of its own, the layout agent (:mod:`alphaqchip.layout`,
PPO on a batched placement environment); for the other levels only these
interfaces and a random baseline policy exist.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any, Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import DesignLevel
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.optimization.objectives import Objective

FloatArray = npt.NDArray[np.float64]


@dataclass(frozen=True)
class DesignState:
    family: int
    level: DesignLevel
    assignments: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class DesignAction:
    level: DesignLevel
    assignments: dict[str, Any]


@runtime_checkable
class LevelPolicy(Protocol):
    def act(
        self, state: DesignState, options: dict[str, Any], rng: np.random.Generator
    ) -> DesignAction: ...


@runtime_checkable
class RewardFunction(Protocol):
    def __call__(self, evaluation: CandidateEvaluation) -> float: ...


class ConstrainedScalarReward:
    """reward = -sum_i w_i * objective_i (minimisation space) - penalty * hard violation.

    Objectives are mapped to minimisation space by :meth:`Objective.transform`;
    non-finite values give the worst reward. Weights are a modelling choice that
    must be reported with any result.
    """

    def __init__(
        self, objectives: Sequence[Objective], weights: Sequence[float], penalty: float = 10.0
    ) -> None:
        if len(objectives) != len(weights):
            raise ValueError("one weight per objective")
        self.objectives = list(objectives)
        self.weights = np.asarray(weights, dtype=float)
        self.penalty = penalty

    def __call__(self, evaluation: CandidateEvaluation) -> float:
        values = np.array([float(o.transform(o.value(evaluation))) for o in self.objectives])
        if not np.all(np.isfinite(values)):
            return -1e6
        return float(-(self.weights @ values) - self.penalty * evaluation.total_violation)
