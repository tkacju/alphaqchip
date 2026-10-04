"""Toy evaluator behaviour: physics hooks, taint propagation, determinism, DAG ordering."""

import numpy as np
import pytest

from alphaqchip.core.enums import FidelityLevel, OptimizationTarget
from alphaqchip.evaluation.pipeline import Pipeline, PipelineError, topological_order
from alphaqchip.evaluation.toy_stages import ToyPrefilterStage
from tests.conftest import candidate_for


def test_all_outputs_are_toy_tainted(pipeline: Pipeline) -> None:
    ev = pipeline.evaluate(candidate_for("fullerene/full_15n_c60"), n_samples=64, seed=1)
    assert ev.contains_toy
    assert all(est.contains_toy for est in ev.outputs.values())
    assert ev.min_fidelity is FidelityLevel.F0_EMPIRICAL
    for key in ("noise.p_eff", "qec.logical_error_per_round", "cost.total_per_logical_qubit"):
        assert key in ev.outputs


def test_thermal_initialisation_is_physics_limited(pipeline: Pipeline, app_config) -> None:
    ev = pipeline.evaluate(
        candidate_for("fullerene/full_15n_c60"),
        n_samples=64,
        seed=1,
        constraints=app_config.search.constraints,
    )
    assert ev.outputs["comp.e.thermal_polarization"].value < 2e-3
    assert ev.outputs["noise.p_reset"].value > 0.49
    assert not ev.feasible


def test_cryogenic_reference_is_below_threshold_but_violates_temperature(
    pipeline: Pipeline, app_config
) -> None:
    ev = pipeline.evaluate(
        candidate_for("reference/superconducting_transmon", **{"qec.distance": 15}),
        n_samples=128,
        seed=1,
        constraints=app_config.search.constraints,
    )
    assert ev.outputs["qec.below_threshold_probability"].value > 0.9
    failed = {c.name for c in ev.constraints if not c.satisfied}
    assert "no_cryogenics" in failed
    assert ev.outputs["thermal.coldest_stage_temperature"].value == pytest.approx(0.015)


def test_logical_error_decreases_with_distance_below_threshold(pipeline: Pipeline) -> None:
    rates = [
        pipeline.evaluate(
            candidate_for("reference/superconducting_transmon", **{"qec.distance": d}),
            n_samples=64,
            seed=3,
        )
        .outputs["qec.logical_error_per_round"]
        .value
        for d in (3, 7, 11)
    ]
    assert rates[0] > rates[1] > rates[2]


def test_common_random_numbers_across_qec_variants(pipeline: Pipeline) -> None:
    a = pipeline.evaluate(candidate_for("sic/sic_vsi", **{"qec.distance": 3}), n_samples=64, seed=5)
    b = pipeline.evaluate(candidate_for("sic/sic_vsi", **{"qec.distance": 9}), n_samples=64, seed=5)
    assert a.outputs["noise.p_eff"] == b.outputs["noise.p_eff"]
    assert a.physics_hash == b.physics_hash


def test_evaluation_is_deterministic(pipeline: Pipeline) -> None:
    cand = candidate_for("diamond/nv_like")
    first = pipeline.evaluate(cand, n_samples=64, seed=11)
    second = pipeline.evaluate(cand, n_samples=64, seed=11)
    assert first.outputs == second.outputs


def test_isotope_enrichment_improves_coherence(pipeline: Pipeline) -> None:
    natural = pipeline.evaluate(candidate_for("fullerene/full_15n_c60"), n_samples=256, seed=2)
    enriched = pipeline.evaluate(candidate_for("fullerene/full_15n_12c60"), n_samples=256, seed=2)
    assert enriched.outputs["comp.e.T2_hahn"].value > natural.outputs["comp.e.T2_hahn"].value


def test_temperature_extrapolation_is_flagged(pipeline: Pipeline) -> None:
    from alphaqchip.architectures import build_candidate
    from alphaqchip.config import parse_temperature
    from tests.conftest import _architecture

    cold = build_candidate(_architecture("sic/sic_vsi"), temperature=parse_temperature(77))
    ev = pipeline.evaluate(cold, n_samples=64, seed=1)
    assert any("another temperature" in f for f in ev.flags)


def test_photonic_mapping_mismatch_is_flagged(pipeline: Pipeline) -> None:
    ev = pipeline.evaluate(candidate_for("photonic/generic_spad"), n_samples=64, seed=1)
    assert any("QEC model mismatch" in f for f in ev.flags)
    snspd = pipeline.evaluate(candidate_for("photonic/generic_snspd"), n_samples=64, seed=1)
    assert snspd.outputs["thermal.coldest_stage_temperature"].value == pytest.approx(2.5)


def test_standalone_stage_evaluate() -> None:
    result = ToyPrefilterStage().evaluate(candidate_for("hybrid/spin_photonic_sic"), n_samples=16)
    assert result.outputs["thermal.coldest_stage_temperature"].value == pytest.approx(250.0)
    assert result.evaluator == "toy.prefilter"


def test_dag_ordering_and_missing_capability(pipeline: Pipeline) -> None:
    stages = list(reversed(pipeline.stages))
    ordered = topological_order(stages)
    assert ordered[0].name == "toy.prefilter"
    assert ordered[-1].name in {"toy.scaling"}
    with pytest.raises(PipelineError):
        Pipeline([pipeline.stages[-1]])


def test_objective_samples_kept(pipeline: Pipeline, app_config) -> None:
    ev = pipeline.evaluate(
        candidate_for("diamond/nv_like"),
        n_samples=32,
        seed=1,
        objectives=app_config.search.target_objectives(OptimizationTarget.LOGICAL_QUBIT),
        keep_samples=True,
    )
    samples = ev.objective_samples["cost.total_per_logical_qubit"]
    assert samples.shape == (32,)
    assert np.isfinite(samples).all()


def test_joint_chance_constraint_in_pipeline(pipeline: Pipeline, app_config) -> None:
    constraints = app_config.search.constraints
    sc = pipeline.evaluate(
        candidate_for("reference/superconducting_transmon", **{"qec.distance": 25}),
        n_samples=128,
        seed=1,
        constraints=constraints,
        feasibility_probability=0.84,
    )
    assert sc.feasibility_probability == 0.0  # 15 mK stage fails no_cryogenics in every draw
    chance = [c for c in sc.constraints if c.name == "joint_chance_constraint"]
    assert len(chance) == 1 and not chance[0].satisfied
    assert sc.outputs["feasibility.probability"].contains_toy
    # without the policy the probability is still reported but does not decide feasibility
    plain = pipeline.evaluate(
        candidate_for("sic/sic_vsi"), n_samples=64, seed=1, constraints=constraints
    )
    assert plain.feasibility_probability is not None
    assert all(c.name != "joint_chance_constraint" for c in plain.constraints)
