"""Strict (placeholder-free) evaluation: no TOY or heuristic value reaches a reported number."""

from __future__ import annotations

import math

import pytest

from alphaqchip.architectures import build_candidate
from alphaqchip.config import load_architecture
from alphaqchip.core.enums import SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.provenance import Provenance
from alphaqchip.dossier import Status, _classify
from alphaqchip.strict.evaluate import Point, StrictSettings, solve_requirement
from alphaqchip.strict.inputs import (
    TRANSFERRED_FROM,
    InputStatus,
    SlotKind,
    input_status,
    prepare,
    substitute,
)

ALLOWED_LEAVES = {"measured", "transferred", "computed", "design", "stand_in"}


@pytest.fixture(scope="module")
def nc60():
    return build_candidate(load_architecture("fullerene/n15_c60_literature"))


def test_status_of_every_source_type():
    lit = Provenance(source_type=SourceType.LITERATURE, reference="ref")
    moved = Provenance(
        source_type=SourceType.EXPERIMENT, reference="ref", conditions={TRANSFERRED_FROM: "10 K"}
    )
    assert input_status(Provenance.toy()) is InputStatus.UNKNOWN
    assert input_status(Provenance(source_type=SourceType.HEURISTIC)) is InputStatus.UNKNOWN
    assert input_status(Provenance(source_type=SourceType.EXPERT_ESTIMATE)) is InputStatus.UNKNOWN
    assert input_status(Provenance(source_type=SourceType.SURROGATE)) is InputStatus.UNKNOWN
    assert input_status(lit) is InputStatus.MEASURED
    assert input_status(moved) is InputStatus.TRANSFERRED
    assert input_status(Provenance(source_type=SourceType.DERIVED)) is InputStatus.COMPUTED
    assert input_status(Provenance.design()) is InputStatus.DESIGN
    assert input_status(Provenance(source_type=SourceType.BOUND)) is InputStatus.STAND_IN
    # a derived value built on toy data stays unknown
    tainted = Provenance(source_type=SourceType.DERIVED, contains_toy=True)
    assert input_status(tainted) is InputStatus.UNKNOWN


def test_prepare_lists_every_unknown_the_cell_needs(nc60):
    prepared = prepare(nc60)
    assert not prepared.refusals
    paths = {s.path: s for s in prepared.slots}
    # never-demonstrated readout, toy gate controls, the TOY selective-pulse factor, the
    # nuclear coherence measured at another temperature, uncharacterised crosstalk
    assert paths["operations[readout_e].error"].kind is SlotKind.ERROR
    assert paths["operations[cz_ee].control_error"].kind is SlotKind.ERROR
    assert paths["operations[cnot_en].duration"].kind is SlotKind.DURATION
    assert paths["components[n].coherence"].fields == ("all",)
    assert "error_budget.crosstalk" in paths
    # fabrication, cost and scale-out are outside the strict evaluation
    assert {"cost_inputs", "manufacturing", "scaling"} <= set(prepared.removed)
    # the measured electron-nuclear transfer error is data, not a slot ...
    assert "operations[cnot_en].control_error" not in paths
    # ... unless control errors are asked as requirements
    intrinsic = {s.path for s in prepare(nc60, control="requirement").slots}
    assert "operations[cnot_en].control_error" in intrinsic


@pytest.mark.parametrize("scenario", ["bound", "requirement"])
def test_stand_ins_leave_no_unknown_value(nc60, scenario):
    prepared = prepare(nc60)
    cand = substitute(prepared, scenario, 0.004)
    statuses = {p: input_status(e.provenance) for p, e in cand.iter_estimates()}
    assert InputStatus.UNKNOWN not in statuses.values()
    assert not cand.contains_toy
    readout = cand.operation("readout_e").error
    assert readout is not None
    if scenario == "bound":
        assert readout.value == 0.0 and readout.provenance.source_type is SourceType.BOUND
    else:
        assert readout.value == pytest.approx(0.004)
        assert readout.provenance.source_type is SourceType.REQUIREMENT
    duration = cand.operation("init_e").duration
    assert duration is not None and duration.value == 0.0
    assert duration.provenance.source_type is SourceType.BOUND


def test_requirement_of_selected_slots_only(nc60):
    prepared = prepare(nc60)
    cand = substitute(prepared, "requirement", 0.01, only=frozenset({"error_budget.crosstalk"}))
    assert cand.error_budget.crosstalk is not None and cand.error_budget.crosstalk.value == 0.01
    other = cand.operation("readout_e").error
    assert other is not None and other.value == 0.0


def test_requirement_solver_finds_the_threshold_crossing():
    # 1/scale = 0.2 + 30 eps (linear): threshold at eps = 0.8/30
    def run(scenario, eps):
        scale = 1.0 / (0.2 + 30.0 * eps)
        return Point(scenario, eps, scale, {}, None, {}), None, None

    eps, scale, points = solve_requirement(run, 5.0, StrictSettings())
    assert eps == pytest.approx(0.8 / 30.0, rel=0.06)
    assert scale == pytest.approx(1.0, rel=0.06)
    assert len(points) <= 6


def test_requirement_is_infinite_when_unknowns_do_not_limit():
    def run(scenario, eps):
        return Point(scenario, eps, 4.0, {}, None, {}), None, None

    eps, _, _ = solve_requirement(run, 4.0, StrictSettings())
    assert eps is not None and math.isinf(eps)


def test_dossier_counts_stand_ins_as_missing():
    est = Estimate.exact(0.0, "", Provenance(source_type=SourceType.BOUND))
    assert _classify(est, False) is Status.MISSING


# ------------------------------------------------------- circuit level (Stim)
def test_reported_threshold_scale_rests_on_known_data_only(nc60):
    pytest.importorskip("stim")
    pytest.importorskip("pymatching")
    from alphaqchip.evaluation.settings import CircuitQECSettings
    from alphaqchip.strict.evaluate import evaluate_strict, strict_physics

    fast = StrictSettings(
        physics=strict_physics(circuit=CircuitQECSettings(max_shots=20_000, target_errors=80))
    )
    result = evaluate_strict(nc60, fast)
    assert not result.refusals and not result.violations
    assert result.bound is not None and result.bound < 1.0  # thermal reset at 300 K
    assert result.requirement is None
    assert set(result.leaves.values()) <= ALLOWED_LEAVES
    assert "stand_in" in set(result.leaves.values())  # the unknowns are bounded, not guessed
    assert result.verdict.startswith("ruled out by known data")


def test_audit_refuses_toy_values(nc60):
    pytest.importorskip("stim")
    pytest.importorskip("pymatching")
    from alphaqchip.evaluation.settings import CircuitQECSettings
    from alphaqchip.strict.evaluate import audit, build_strict_pipeline, strict_physics

    physics = strict_physics(circuit=CircuitQECSettings(max_shots=20_000, target_errors=80))
    raw = build_strict_pipeline(physics).evaluate(nc60, n_samples=1, nominal=True)
    _, violations = audit(raw, nc60)
    assert any("toy" in v.lower() or "unknown" in v for v in violations)


def test_duration_requirements_only_touch_the_named_slot(nc60):
    prepared = prepare(nc60)
    cand = substitute(
        prepared,
        "requirement",
        0.0,
        only=frozenset(),
        durations={"operations[readout_e].duration": 2e-6},
    )
    readout = cand.operation("readout_e").duration
    init = cand.operation("init_e").duration
    assert readout is not None and readout.value == pytest.approx(2e-6)
    assert readout.provenance.source_type is SourceType.REQUIREMENT
    assert init is not None and init.value == 0.0
    assert init.provenance.source_type is SourceType.BOUND
    error = cand.operation("readout_e").error
    assert error is not None and error.value == 0.0  # errors stay at their bound
