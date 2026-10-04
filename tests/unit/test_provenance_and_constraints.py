import pytest
from pydantic import ValidationError

from alphaqchip.core.constraints import (
    MISSING_VIOLATION,
    Constraint,
    evaluate_constraint,
    is_feasible,
    total_violation,
)
from alphaqchip.core.enums import ConstraintSeverity, FidelityLevel, MeasurementBasis, SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.provenance import Provenance, capture_environment, config_hash, stable_hash


def test_toy_flag_cannot_be_removed() -> None:
    prov = Provenance(source_type=SourceType.TOY, contains_toy=False)
    assert prov.contains_toy


def test_literature_and_experiment_need_reference() -> None:
    with pytest.raises(ValidationError):
        Provenance(source_type=SourceType.LITERATURE)
    exp = Provenance(
        source_type=SourceType.EXPERIMENT,
        reference="lab notebook 12",
        fidelity=FidelityLevel.F0_EMPIRICAL,
    )
    assert exp.fidelity is FidelityLevel.F6_EXPERIMENT


def test_derived_propagates_taint_and_weakest_fidelity() -> None:
    dft = Provenance(source_type=SourceType.SIMULATION, fidelity=FidelityLevel.F3_DFT)
    toy = Provenance.toy()
    const = Provenance.constant("CODATA")
    out = Provenance.derived(
        [dft, const],
        producer="x",
        producer_fidelity=FidelityLevel.F5_OPEN_SYSTEM,
        producer_is_toy=False,
    )
    assert out.fidelity is FidelityLevel.F3_DFT  # constants are neutral
    assert not out.contains_toy
    tainted = Provenance.derived(
        [dft, toy],
        producer="x",
        producer_fidelity=FidelityLevel.F5_OPEN_SYSTEM,
        producer_is_toy=False,
    )
    assert tainted.contains_toy and tainted.fidelity is FidelityLevel.F0_EMPIRICAL
    ensemble = Provenance(
        source_type=SourceType.EXPERIMENT,
        reference="r",
        measurement_basis=MeasurementBasis.ENSEMBLE,
    )
    assert (
        Provenance.derived(
            [ensemble],
            producer="x",
            producer_fidelity=FidelityLevel.F6_EXPERIMENT,
            producer_is_toy=False,
        ).measurement_basis
        is MeasurementBasis.ENSEMBLE
    )


def test_hashes_are_deterministic() -> None:
    assert config_hash({"a": 1, "b": [1, 2]}) == config_hash({"b": [1, 2], "a": 1})
    assert stable_hash({"a": 1}) != stable_hash({"a": 2})


def test_environment_capture() -> None:
    env = capture_environment()
    assert env.code_fingerprint
    assert "numpy" in env.packages
    assert env.hardware.cpu_count is None or env.hardware.cpu_count > 0


def _outputs(**values: float) -> dict[str, Estimate]:
    return {k: Estimate.exact(v, "K" if k.startswith("T") else "") for k, v in values.items()}


def test_constraint_evaluation_and_violation() -> None:
    c = Constraint(name="cold", quantity="T", operator=">=", threshold=250.0, unit="K")
    ok = evaluate_constraint(c, _outputs(T=300.0))
    bad = evaluate_constraint(c, _outputs(T=0.015))
    assert ok.satisfied and ok.violation == 0
    assert not bad.satisfied and bad.violation == pytest.approx((250 - 0.015) / 250)
    log_c = Constraint(name="pl", quantity="p", operator="<=", threshold=1e-6, scale="log10")
    assert evaluate_constraint(log_c, _outputs(p=1e-3)).violation == pytest.approx(3.0)


def test_missing_quantity_counts_as_violation() -> None:
    c = Constraint(name="x", quantity="missing", operator="<=", threshold=1.0)
    out = evaluate_constraint(c, {})
    assert not out.satisfied and out.violation == MISSING_VIOLATION


def test_soft_constraints_do_not_decide_feasibility() -> None:
    hard = Constraint(name="h", quantity="a", operator="<=", threshold=1.0)
    soft = Constraint(
        name="s", quantity="a", operator="<=", threshold=0.1, severity=ConstraintSeverity.SOFT
    )
    outcomes = [evaluate_constraint(c, _outputs(a=0.5)) for c in (hard, soft)]
    assert is_feasible(outcomes)
    assert total_violation(outcomes) == 0.0


def test_satisfied_mask_and_joint_chance_constraint() -> None:
    import numpy as np

    from alphaqchip.core.constraints import chance_outcome, joint_satisfaction, satisfied_mask

    c_low = Constraint(name="a", quantity="x", operator="<=", threshold=0.0)
    c_high = Constraint(name="b", quantity="y", operator=">=", threshold=0.0)
    assert satisfied_mask(c_low, np.array([-1.0, 1.0, np.nan])).tolist() == [True, False, False]
    # anti-correlated draws: each constraint holds in 60 % of draws (medians pass), jointly in 20 %
    x = np.array([-1.0, -1.0, -1.0, 1.0, 1.0] * 20)
    y = np.array([-1.0, -1.0, 1.0, 1.0, 1.0] * 20)
    joint = joint_satisfaction([c_low, c_high], {"x": x, "y": y}, 100)
    assert satisfied_mask(c_low, x).mean() == 0.6 and satisfied_mask(c_high, y).mean() == 0.6
    assert joint.mean() == 0.2
    out = chance_outcome(float(joint.mean()), 0.84)
    assert not out.satisfied and out.violation == pytest.approx(0.64)
    soft = Constraint(
        name="s", quantity="z", operator="<=", threshold=0.0, severity=ConstraintSeverity.SOFT
    )
    assert joint_satisfaction([soft], {}, 10).all()  # soft constraints never enter
    assert not joint_satisfaction([c_low], {}, 10).any()  # missing quantity fails every draw
