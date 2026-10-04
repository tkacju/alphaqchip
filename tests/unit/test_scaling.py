"""Scalability layer: structural relations, roll-up, credible path, laws, stage, reports."""

import math

import numpy as np
import pytest
from scipy.special import zeta

from alphaqchip.core.enums import (
    ControlScheme,
    CrosstalkRange,
    InterconnectKind,
    OptimizationTarget,
    ReadoutScheme,
)
from alphaqchip.core.models import CalibrationSpec
from alphaqchip.qec.logical_qubit import ToySurfaceCodeModel
from alphaqchip.qec.noise_model import ToyNoiseWeights
from alphaqchip.reporting import scaling_report
from alphaqchip.scaling import structure as st
from alphaqchip.scaling.laws import classify, log_grid
from alphaqchip.scaling.rollup import (
    ArchitectureScaling,
    CellState,
    Rates,
    ScaleRules,
    array_state,
    credible_path,
    logical_state,
)

N_SAMPLES = 64


# ------------------------------------------------------------------ structure
def test_line_counts_per_addressing_scheme() -> None:
    assert st.control_lines(ControlScheme.INDIVIDUAL, 256, 2.0, 1) == 512
    assert st.control_lines(ControlScheme.CROSSBAR, 256, 1.0, 1) == 32  # 16 rows + 16 columns
    assert st.control_lines(ControlScheme.FREQUENCY_MULTIPLEXED, 256, 1.0, 10) == 26
    assert st.control_lines(ControlScheme.GLOBAL, 256, 2.0, 1) == 2
    assert st.readout_channels(ReadoutScheme.IMAGING, 1024, 1) == 1
    assert st.readout_channels(ReadoutScheme.FREQUENCY_MULTIPLEXED, 64, 8) == 8
    assert st.readout_time_factor(ReadoutScheme.TIME_MULTIPLEXED, 8) == 8
    assert st.shared_line_fanout(ControlScheme.CROSSBAR, 256, 1) == 16


def test_spatial_crowding() -> None:
    pitch = np.array([1.5e-9, 300e-9, 1e-6])
    spot = st.spot_crowding(pitch, np.full(3, 20e-9))
    assert spot.tolist() == [178.0, 1.0, 1.0]  # ceil((20/1.5)^2) = 178


def test_dipolar_crosstalk_factor_matches_exact_lattice_sum() -> None:
    """sum' (x^2 + y^2)^-3 over the square lattice = 4 zeta(3) beta(3), beta(3) = pi^3 / 32."""
    exact = 4.0 * zeta(3) * math.pi**3 / 32.0 / 4.0
    assert exact == pytest.approx(1.1647, abs=1e-4)
    assert st.crosstalk_factor(1e8, CrosstalkRange.POWER_LAW, 3.0) == pytest.approx(exact, rel=1e-3)
    assert st.crosstalk_factor(100, CrosstalkRange.NEAREST_NEIGHBOUR, 3.0) == 1.0
    assert st.crosstalk_factor(101, CrosstalkRange.ALL_TO_ALL, 3.0) == pytest.approx(25.0)
    # a 2 x 2 array: two nearest neighbours and one diagonal (1/8) for the corner site
    assert st.crosstalk_factor(4, CrosstalkRange.POWER_LAW, 3.0) == pytest.approx(2.125 / 4)


def test_escape_routing_and_links() -> None:
    pitch = st.escape_pitch(256, 256, np.array([100e-9]), 2)
    assert pitch[0] == pytest.approx(200e-9)  # 256 tracks over 4 x 16 cells x 2 layers
    assert st.routing_patches(100, "litinski_intermediate") == 204  # Litinski (2019): 2L + 4
    assert st.routing_patches(100, "litinski_compact") == 153  # 1.5L + 3
    assert st.surface_code_cells(5) == 49
    links = st.module_grid_links(np.array([1.0, 4.0]), np.array([100.0, 100.0]), 1.0)
    assert links.tolist() == [0.0, 40.0]  # 2x2 modules: 4 shared edges of 10 cells


# ----------------------------------------------------------------- laws
def test_classifier_recovers_known_laws() -> None:
    n = np.array(log_grid(10, 1_000_000, 17), dtype=float)
    expected = {
        "O(1)": 5.0 + 0.0 * n,
        "O(log N)": np.log(n),
        "O(N)": 3.0 * n,
        "O(N log N)": n * np.log(n),
        "O(N^2)": n**2,
        "exp(-N)": 0.9999**n,
    }
    for label, values in expected.items():
        assert classify(n, values).label == label
    stepwise = classify(n, np.ceil(n / 4096))
    assert stepwise.label == "O(N)" and stepwise.tail_exponent == pytest.approx(1.0, abs=0.05)
    assert classify(n, np.minimum(n, 9750.0)).label == "O(1)"  # saturates


# ----------------------------------------------------------------- roll-up
def _cell(p: float = 1e-3, **changes: object) -> CellState:
    one = np.ones(N_SAMPLES)
    values: dict[str, object] = {
        "p_1q": 0.1 * p * one,
        "p_2q": p * one,
        "p_meas": p * one,
        "p_reset": p * one,
        "p_idle": 0.1 * p * one,
        "p_leak": 0 * one,
        "p_correlated": 0 * one,
        "erasure_2q": 0 * one,
        "p_crosstalk_nn": 0 * one,
        "p_crosstalk_gate": 0 * one,
        "t_round": 1e-6 * one,
        "t_meas": 1e-7 * one,
        "cell_yield": 0.9 * one,
        "placement_yield": None,
        "hardware_cost_per_cell": 1.0 * one,
        "fixed_cost": 1e5 * one,
        "fixed_power": 1e3 * one,
        "heat_load_per_cell": 0 * one,
        "cooling_power_per_cell": 0 * one,
        "cell_area": (100e-9) ** 2 * one,
        "pitch": 100e-9 * one,
        "qubits_per_cell": 1,
        "connectivity": 4,
    }
    values.update(changes)
    return CellState(**values)  # type: ignore[arg-type]


def _arch(**changes: object) -> ArchitectureScaling:
    one = np.ones(N_SAMPLES)
    values: dict[str, object] = {
        "control": ControlScheme.INDIVIDUAL,
        "lines_per_cell": 1.0,
        "control_mux": 1,
        "readout": ReadoutScheme.FREQUENCY_MULTIPLEXED,
        "readout_mux": 8,
        "io_demux": 1,
        "cells_per_tile": 64,
        "spot": one.copy(),
        "spectral_slots": np.full(N_SAMPLES, np.inf),
        "crosstalk_range": CrosstalkRange.NEAREST_NEIGHBOUR,
        "crosstalk_exponent": 3.0,
        "significance": 0.01,
        "max_cells_per_module": math.inf,
        "module_area": np.full(N_SAMPLES, np.inf),
        "io_per_module": math.inf,
        "interconnect": InterconnectKind.PHOTONIC,
        "link_error": None,
        "links_per_boundary_cell": 1.0,
        "line_pitch": None,
        "wiring_layers": 2,
        "reconfigurable": True,
        "calibration": CalibrationSpec(),
        "near_field_links": True,
    }
    values.update(changes)
    return ArchitectureScaling(**values)  # type: ignore[arg-type]


def _rates() -> Rates:
    one = np.ones(N_SAMPLES)
    return Rates(*(one for _ in range(8)), shared_line_fault=1e-12 * one)


def _rules(**changes: object) -> ScaleRules:
    values: dict[str, object] = {
        "model": ToySurfaceCodeModel(),
        "weights": ToyNoiseWeights(),
        "target_single": 1e-6,
        "percentile": 84.0,
        "d_max": 51,
        "policy": "processor_budget",
        "routing": "litinski_intermediate",
        "iterations": 4,
        "power_density_limit_w_per_m2": 1e5,
        "min_module_yield": 0.5,
    }
    values.update(changes)
    return ScaleRules(**values)  # type: ignore[arg-type]


def test_array_state_counts_resources() -> None:
    state = array_state(1000, _cell(), _arch(), _rates(), _rules())
    assert np.median(state["control_channels"]) == 1000 + 24  # 16 tiles x 64 lines, last tile 40
    assert np.median(state["readout_channels"]) == 16 * 8
    assert np.median(state["fabricated_cells"]) == pytest.approx(1000 / 0.9)
    assert np.median(state["modules"]) == 1 and np.median(state["interconnect_links"]) == 0
    # per cell: 6 own + 2 couplings x 3 + 2 crosstalk pairs + 3.5 pairs among the 8
    # resonators sharing a multiplexed readout line (frequency separation)
    assert np.median(state["calibration_parameters"]) == pytest.approx(1000 * (6 + 6 + 2 + 3.5))


def test_logical_distance_grows_with_processor_size() -> None:
    cell, arch, rates, rules = _cell(), _arch(), _rates(), _rules()
    p_eff = array_state(1, cell, arch, rates, rules)["p_eff"]
    distances, overhead = [], []
    for n_logical in (1, 10, 1000):
        state, reason = logical_state(n_logical, p_eff, cell, arch, rates, rules)
        assert reason is None
        distances.append(float(np.median(state["code_distance"])))
        overhead.append(float(np.median(state["physical_qubits_per_logical"])))
    assert distances == sorted(distances) and distances[-1] > distances[0]
    # per logical qubit: fixed routing patches dominate at L = 1 (6 patches), then the
    # growing distance does (both L = 10 and 1000 have ~2 patches per logical qubit)
    assert overhead[2] > overhead[1]
    per_qubit, _ = logical_state(1000, p_eff, cell, arch, rates, _rules(policy="per_qubit"))
    assert np.median(per_qubit["code_distance"]) == distances[0]  # fixed target: no growth


def test_credible_path_checks_name_the_bottleneck() -> None:
    cell, rates, rules = _cell(), _rates(), _rules()
    p_eff = array_state(1, cell, _arch(), rates, rules)["p_eff"]
    good, _ = logical_state(1000, p_eff, cell, _arch(), rates, rules)
    passed, checks = credible_path(good)
    assert passed.mean() == 1.0 and all(c.mean() == 1.0 for c in checks.values())

    crowded = _arch(spot=np.full(N_SAMPLES, 900.0), spectral_slots=np.full(N_SAMPLES, 50.0))
    state, _ = logical_state(1000, p_eff, cell, crowded, rates, rules)
    assert credible_path(state)[1]["addressing"].mean() == 0.0

    starved = _arch(io_per_module=10.0)  # one tile needs 64 + 8 lines
    state, _ = logical_state(1000, p_eff, cell, starved, rates, rules)
    assert credible_path(state)[1]["module_io"].mean() == 0.0

    isolated = _arch(max_cells_per_module=1000.0, interconnect=InterconnectKind.NONE)
    state, _ = logical_state(1000, p_eff, cell, isolated, rates, rules)
    assert credible_path(state)[1]["interconnect"].mean() == 0.0

    fixed = _arch(reconfigurable=False, max_cells_per_module=10_000.0)
    state, _ = logical_state(1000, p_eff, cell, fixed, rates, rules)
    assert np.median(state["array_yield"]) == pytest.approx(0.9**10_000)
    assert credible_path(state)[1]["module_yield"].mean() == 0.0


def test_size_dependent_errors_raise_effective_error() -> None:
    cell = _cell(p_crosstalk_nn=np.full(N_SAMPLES, 1e-4))
    rates, rules = _rates(), _rules()
    local = array_state(10_000, cell, _arch(), rates, rules)["p_eff"]
    bus = array_state(10_000, cell, _arch(crosstalk_range=CrosstalkRange.ALL_TO_ALL), rates, rules)
    assert np.median(bus["p_eff"]) > 10 * np.median(local)  # all-to-all crosstalk grows ~ N
    slow = array_state(
        1000, _cell(), _arch(readout=ReadoutScheme.TIME_MULTIPLEXED, readout_mux=64), rates, rules
    )
    assert np.median(slow["round_time"]) == pytest.approx(1e-6 + 63 * 1e-7)


# ----------------------------------------------------------------- stage
def test_scaling_stage_on_seed(pipeline, app_config, architecture) -> None:  # type: ignore[no-untyped-def]
    from alphaqchip.architectures.base import build_candidate

    candidate = build_candidate(architecture("fullerene/full_15n_c60"))
    ev = pipeline.evaluate(
        candidate,
        n_samples=32,
        seed=0,
        constraints=app_config.search.constraints,
        feasibility_probability=app_config.search.feasibility_probability,
        constraint_sets=app_config.search.constraint_sets(),
    )
    for key in (
        "scale.physical.1000.control_channels",
        "scale.logical.1000.code_distance",
        "scale.ref.selectivity_margin",
        "scale.credible_path",
        "scaling.physical.control_channels.exponent",
    ):
        assert key in ev.outputs, key
    assert ev.outputs["scale.physical.1000.area"].unit == "mm**2"
    assert ev.outputs["scale.credible_path"].statistic("mean") == 0.0
    assert "addressing" in " ".join(ev.flags)  # 1.5 nm pitch vs 20 nm electrodes
    assert ev.outputs["scale.credible_path"].contains_toy
    assert set(ev.target_feasibility) == {t.value for t in OptimizationTarget}
    report = scaling_report(ev)
    assert "Physical sweep" in report and "no credible path" in report and "O(N)" in report
