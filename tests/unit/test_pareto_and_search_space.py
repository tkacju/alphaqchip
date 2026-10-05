import numpy as np
import pytest

from alphaqchip.core.enums import ObjectiveDirection
from alphaqchip.optimization.acquisition import expected_improvement, select_top
from alphaqchip.optimization.objectives import Objective
from alphaqchip.optimization.pareto import (
    constrained_ranks,
    crowding_distance,
    dominates,
    hypervolume_2d,
    hypervolume_mc,
    non_dominated_sort,
    pareto_mask,
    pareto_membership_probability,
)
from alphaqchip.optimization.search_space import (
    CategoricalVariable,
    FamilySpace,
    FloatVariable,
    IntVariable,
    SearchSpace,
)

F = np.array([[1.0, 4.0], [2.0, 2.0], [4.0, 1.0], [3.0, 3.0], [5.0, 5.0]])


def test_dominance_and_fronts() -> None:
    assert dominates(np.array([1.0, 1.0]), np.array([1.0, 2.0]))
    assert not dominates(np.array([1.0, 1.0]), np.array([1.0, 1.0]))
    fronts = non_dominated_sort(F)
    assert fronts[0] == [0, 1, 2]
    assert fronts[1] == [3]
    assert fronts[2] == [4]
    assert pareto_mask(F).tolist() == [True, True, True, False, False]


def test_crowding_extremes_infinite() -> None:
    d = crowding_distance(F[:3])
    assert np.isinf(d[0]) and np.isinf(d[2]) and np.isfinite(d[1])


def test_constrained_ranks_put_feasible_first() -> None:
    violation = np.array([0.0, 0.0, 1.0, 0.0, 0.5])
    ranks = constrained_ranks(F, violation)
    assert ranks[0] == ranks[1] == 0
    assert ranks[3] == 1
    assert ranks[4] < ranks[2]  # smaller violation ranks better


def test_hypervolume() -> None:
    ref = np.array([6.0, 6.0])
    exact = hypervolume_2d(F, ref)
    assert exact == pytest.approx(5 * 2 + 4 * 2 + 2 * 1)
    assert hypervolume_mc(F, ref, n=200_000) == pytest.approx(exact, rel=0.02)


def test_probabilistic_pareto_membership() -> None:
    rng = np.random.default_rng(0)
    samples = np.stack(
        [
            np.column_stack([rng.normal(1, 0.01, 500), rng.normal(1, 0.01, 500)]),  # clearly best
            np.column_stack(
                [rng.normal(3, 0.01, 500), rng.normal(3, 0.01, 500)]
            ),  # clearly dominated
            np.column_stack([rng.normal(1, 0.5, 500), rng.normal(1, 0.5, 500)]),  # uncertain
        ]
    )
    p = pareto_membership_probability(samples)
    assert p[0] > 0.3 and p[1] == 0.0 and 0.0 < p[2] < 1.0
    assert pareto_membership_probability(samples, np.array([False, True, False]))[1] == 1.0


def test_objective_transform() -> None:
    o = Objective(name="c", quantity="x", scale="log10")
    np.testing.assert_allclose(o.transform(np.array([10.0, 1000.0])), [1.0, 3.0])
    assert np.isinf(o.transform(np.array([np.nan]))[0])
    m = Objective(name="m", quantity="x", direction=ObjectiveDirection.MAXIMIZE)
    assert m.transform(2.0) == pytest.approx(-2.0)


def test_expected_improvement() -> None:
    ei = expected_improvement(np.array([0.0, 1.0, 2.0]), np.array([1.0, 1.0, 0.0]), best=1.0)
    assert ei[0] > ei[1] > 0 and ei[2] == 0.0
    assert select_top(np.array([0.1, 0.9, 0.5]), 2, np.random.default_rng(0)) == [1, 2]


def _space() -> SearchSpace:
    return SearchSpace(
        families=[
            FamilySpace(
                architecture="a",
                variables=[
                    FloatVariable(path="x", low=1e-4, high=1e-1, log=True),
                    IntVariable(path="qec.distance", low=3, high=11, step=2),
                    CategoricalVariable(path="mode", choices=["p", "q"]),
                ],
            ),
            FamilySpace(architecture="b", variables=[FloatVariable(path="y", low=0.0, high=1.0)]),
        ]
    )


def test_search_space_sampling_mutation_encoding() -> None:
    space, rng = _space(), np.random.default_rng(3)
    for _ in range(50):
        g = space.sample(rng)
        if g.family == 0:
            assert 1e-4 <= g.values["x"] <= 1e-1
            assert g.values["qec.distance"] in (3, 5, 7, 9, 11)
        child = space.mutate(g, rng, rate=1.0)
        assert child.parents == (g.key,)
        vec = space.encode(child)
        assert vec.shape == (len(space.feature_names()),)
        assert np.all((vec >= 0) & (vec <= 1))
    a, b = space.sample_family(0, rng), space.sample_family(0, rng)
    c, d = space.crossover(a, b, rng)
    for k in a.values:
        assert {c.values[k], d.values[k]} == {a.values[k], b.values[k]}
    assert space.overrides(a)["x"].mode == "design_choice"


def _nsga2_with(is_valid: object, tries: int) -> tuple[object, list[object]]:
    from alphaqchip.optimization.evolutionary import NSGA2, EvaluatedPoint

    space = SearchSpace(
        families=[
            FamilySpace(architecture="a", variables=[FloatVariable(path="x", low=0.0, high=1.0)])
        ]
    )

    def evaluate(genomes: list, generation: int) -> list:
        return [
            EvaluatedPoint(
                g, g.key, np.array([g.values["x"], 1 - g.values["x"]]), 0.0, True, generation
            )
            for g in genomes
        ]

    engine = NSGA2(space, evaluate, population_size=8, rng=np.random.default_rng(5),
                   is_valid=is_valid, proposal_tries=tries)  # fmt: skip
    population = engine.initialize()
    return engine, population + [engine.evaluate(engine.make_offspring(population), 1)][0]


def test_nsga2_redraws_proposals_that_cannot_be_built() -> None:
    calls: list[float] = []

    def is_valid(genome: object) -> bool:
        calls.append(genome.values["x"])  # type: ignore[attr-defined]
        return genome.values["x"] < 0.3  # type: ignore[attr-defined]

    _, points = _nsga2_with(is_valid, tries=50)
    assert all(p.genome.values["x"] < 0.3 for p in points)  # type: ignore[attr-defined]
    assert any(x >= 0.3 for x in calls)  # some proposals were rejected and redrawn


def test_nsga2_without_validation_draws_as_before() -> None:
    _, a = _nsga2_with(None, tries=50)
    _, b = _nsga2_with(None, tries=1)
    _, c = _nsga2_with(lambda g: True, tries=50)  # every proposal valid: same draws
    keys = [[p.genome.key for p in pts] for pts in (a, b, c)]  # type: ignore[attr-defined]
    assert keys[0] == keys[1] == keys[2]
