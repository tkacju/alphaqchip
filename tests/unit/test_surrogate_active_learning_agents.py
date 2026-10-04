import numpy as np
import pytest

from alphaqchip.agents.environment import (
    HierarchicalDesignEnvironment,
    RandomLevelPolicy,
    variable_level,
)
from alphaqchip.agents.interfaces import ConstrainedScalarReward
from alphaqchip.core.enums import DesignLevel, FidelityLevel
from alphaqchip.core.provenance import Provenance
from alphaqchip.optimization.search_space import (
    FamilySpace,
    FloatVariable,
    IntVariable,
    SearchSpace,
)
from alphaqchip.surrogate.base import LinearRidge, RandomFourierRidge
from alphaqchip.surrogate.ensemble import BootstrapEnsemble
from alphaqchip.surrogate.uncertainty import calibration_report
from alphaqchip.workflows.active_learning import ActiveLearningLoop, FunctionLabeler, QueueLabeler


def test_regressors_fit_simple_functions() -> None:
    rng = np.random.default_rng(0)
    X = rng.uniform(-1, 1, size=(200, 2))
    y = 3 * X[:, 0] - 2 * X[:, 1] + 1
    lin = LinearRidge().fit(X, y)
    assert np.abs(lin.predict(X) - y).max() < 1e-2
    yn = np.sin(3 * X[:, 0]) + X[:, 1] ** 2
    rff = RandomFourierRidge(n_features=300, alpha=1e-4).fit(X, yn)
    assert np.sqrt(np.mean((rff.predict(X) - yn) ** 2)) < 0.05


def test_ensemble_uncertainty_grows_away_from_data() -> None:
    rng = np.random.default_rng(1)
    X = rng.uniform(0, 1, size=(80, 1))
    y = np.sin(6 * X[:, 0])
    ens = BootstrapEnsemble(n_members=10, seed=2).fit(X, y)
    _, std_in = ens.predict(np.array([[0.5]]))
    _, std_out = ens.predict(np.array([[3.0]]))
    assert std_out[0] > std_in[0]
    report = calibration_report(y, *ens.predict(X))
    assert set(report) >= {"rmse", "nll", "coverage_1sigma"}


def _toy_space() -> SearchSpace:
    return SearchSpace(
        families=[
            FamilySpace(
                architecture="f",
                variables=[
                    FloatVariable(path="x", low=0.0, high=1.0, level=DesignLevel.MATERIAL),
                    IntVariable(path="qec.distance", low=3, high=9, step=2),
                ],
            )
        ]
    )


def test_active_learning_loop_labels_and_calibrates() -> None:
    space = _toy_space()
    labeler = FunctionLabeler(
        "quadratic",
        FidelityLevel.F0_EMPIRICAL,
        lambda g: (
            (g.values["x"] - 0.3) ** 2 + 0.01 * g.values["qec.distance"],
            Provenance.toy("analytic test function"),
        ),
    )
    loop = ActiveLearningLoop(
        space,
        labeler,
        np.random.default_rng(0),
        acquisition="ei",
        batch_size=4,
        pool_size=64,
        n_initial=8,
    )
    history = loop.run(3)
    assert len(history) == 3
    assert len(loop.labels) == 8 + 3 * 4
    assert "rmse" in history[-1].calibration


def test_queue_labeler_round_trip(tmp_path) -> None:
    space = _toy_space()
    labeler = QueueLabeler("dft", FidelityLevel.F3_DFT, tmp_path)
    genomes = [space.sample(np.random.default_rng(i)) for i in range(2)]
    pending = labeler.label(genomes)
    assert all(lab.status == "pending" for lab in pending)
    (tmp_path / "results.jsonl").write_text(
        f'{{"genome_key": "{genomes[0].key}", "value": 1.5, '
        '"provenance": {"source_type": "simulation", "fidelity": 3}}\n'
    )
    done = labeler.collect()
    assert (
        done[0].value == pytest.approx(1.5) and done[0].provenance.fidelity is FidelityLevel.F3_DFT
    )


def test_hierarchical_environment_episode(pipeline, app_config) -> None:
    from alphaqchip.architectures import build_candidate
    from tests.conftest import _architecture

    space = SearchSpace(
        families=[
            FamilySpace(
                architecture="sic/sic_vsi",
                variables=[
                    FloatVariable(
                        path="link.distance",
                        low=3.0,
                        high=30.0,
                        unit="nm",
                        log=True,
                        level=DesignLevel.PLACEMENT,
                    ),
                    IntVariable(path="qec.distance", low=3, high=9, step=2),
                ],
            )
        ]
    )

    def evaluate(genome):
        cand = build_candidate(_architecture("sic/sic_vsi"), overrides=space.overrides(genome))
        return pipeline.evaluate(
            cand, n_samples=16, seed=0, constraints=app_config.search.constraints
        )

    objectives = [o for o in app_config.search.objectives if o.role == "primary"]
    env = HierarchicalDesignEnvironment(
        space, evaluate, ConstrainedScalarReward(objectives, [1.0] * len(objectives))
    )
    assert env.levels(0) == [DesignLevel.PLACEMENT, DesignLevel.QEC]
    _genome, evaluation, reward, actions = env.episode(
        RandomLevelPolicy(), np.random.default_rng(0)
    )
    assert [a.level for a in actions] == [DesignLevel.PLACEMENT, DesignLevel.QEC]
    assert np.isfinite(reward)
    assert variable_level(space.families[0].variables[1]) is DesignLevel.QEC
    assert evaluation.candidate_name
