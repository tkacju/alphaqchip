"""Episode environment for hierarchical design over a :class:`SearchSpace`.

An episode fixes a family, then visits design levels in order. At each level
the policy assigns the variables tagged with that level (untagged variables
are assigned at the QEC level if they address ``qec.*``, else at the level of
the unit cell). After the last level the genome is evaluated and the reward is
returned. This is the hook a future RL / tree-search agent plugs into.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np

from alphaqchip.agents.interfaces import DesignAction, DesignState, LevelPolicy, RewardFunction
from alphaqchip.core.enums import DesignLevel
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.optimization.search_space import (
    CategoricalVariable,
    FloatVariable,
    Genome,
    IntVariable,
    SearchSpace,
    Variable,
)


def variable_level(var: Variable) -> DesignLevel:
    if var.level is not None:
        return var.level
    return DesignLevel.QEC if var.path.startswith("qec.") else DesignLevel.QUBIT_UNIT_CELL


def options_of(var: Variable) -> Any:
    if isinstance(var, FloatVariable):
        return ("float", var.low, var.high, var.log)
    if isinstance(var, IntVariable):
        return ("choice", var.values)
    assert isinstance(var, CategoricalVariable)
    return ("choice", var.choices)


class RandomLevelPolicy:
    """Baseline policy: uniform random assignment within each option set."""

    def act(
        self, state: DesignState, options: dict[str, Any], rng: np.random.Generator
    ) -> DesignAction:
        assignments: dict[str, Any] = {}
        for path, opt in options.items():
            if opt[0] == "float":
                _, low, high, log = opt
                u = rng.uniform()
                assignments[path] = float(
                    np.exp(np.log(low) + u * (np.log(high) - np.log(low)))
                    if log
                    else low + u * (high - low)
                )
            else:
                choices = opt[1]
                assignments[path] = choices[int(rng.integers(len(choices)))]
        return DesignAction(level=state.level, assignments=assignments)


class HierarchicalDesignEnvironment:
    def __init__(
        self,
        space: SearchSpace,
        evaluate: Callable[[Genome], CandidateEvaluation],
        reward: RewardFunction,
    ) -> None:
        self.space = space
        self._evaluate = evaluate
        self.reward = reward

    def levels(self, family: int) -> list[DesignLevel]:
        present = {variable_level(v) for v in self.space.families[family].variables}
        return [lvl for lvl in DesignLevel if lvl in present]

    def episode(
        self, policy: LevelPolicy, rng: np.random.Generator, family: int | None = None
    ) -> tuple[Genome, CandidateEvaluation, float, list[DesignAction]]:
        fam = int(rng.integers(len(self.space.families))) if family is None else family
        variables = self.space.families[fam].variables
        assignments: dict[str, Any] = {}
        actions = []
        for level in self.levels(fam):
            options = {v.path: options_of(v) for v in variables if variable_level(v) == level}
            action = policy.act(DesignState(fam, level, dict(assignments)), options, rng)
            unknown = set(action.assignments) - set(options)
            if unknown:
                raise ValueError(
                    f"policy assigned variables outside level {level.name}: {sorted(unknown)}"
                )
            assignments.update(action.assignments)
            actions.append(action)
        genome = Genome(family=fam, values=assignments)
        evaluation = self._evaluate(genome)
        return genome, evaluation, self.reward(evaluation), actions
