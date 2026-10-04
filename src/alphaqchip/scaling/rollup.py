"""Hierarchy roll-up: cells -> tiles -> modules -> logical qubits -> processor.

:func:`array_state` describes an array of ``N`` working cells (physical
sweep); :func:`logical_state` describes a processor of ``L`` logical qubits
(rotated surface code + lattice-surgery routing patches), choosing the code
distance self-consistently because the effective physical error itself
depends on the array size (crosstalk range, module links, multiplexed readout
time). Everything is vectorised over Monte Carlo samples; integer layout
choices (tiles, modules, code distance) follow the sample statistic used by
the surface-code stage, so the layout is deterministic and the spread lives
in rates, yields and errors.

Toy rules (documented in docs/scalability.md): per-cell idle error scales
linearly with the round time; crosstalk adds in quadrature; the share of
two-qubit gates crossing module boundaries uses the boundary-link count; a
shared-line fault contributes to the logical error only if its fan-out
reaches (d + 1) / 2 cells.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import (
    ControlScheme,
    CrosstalkRange,
    InterconnectKind,
    ReadoutScheme,
)
from alphaqchip.core.models import CalibrationSpec
from alphaqchip.device.initialization import compose_errors
from alphaqchip.qec.logical_qubit import ToySurfaceCodeModel
from alphaqchip.qec.noise_model import ToyNoiseWeights, effective_error_rate
from alphaqchip.scaling import structure as st

FloatArray = npt.NDArray[np.float64]

_LINE_BASED_CONTROL = {
    ControlScheme.INDIVIDUAL,
    ControlScheme.CROSSBAR,
    ControlScheme.FREQUENCY_MULTIPLEXED,
}
_LINE_BASED_READOUT = {
    ReadoutScheme.INDIVIDUAL,
    ReadoutScheme.FREQUENCY_MULTIPLEXED,
    ReadoutScheme.TIME_MULTIPLEXED,
}


@dataclass(frozen=True)
class ArchitectureScaling:
    """Resolved scale-out descriptors of one candidate (arrays: one value per sample)."""

    control: ControlScheme
    lines_per_cell: float
    control_mux: int
    readout: ReadoutScheme
    readout_mux: int
    io_demux: int
    cells_per_tile: int | None
    spot: FloatArray
    spectral_slots: FloatArray
    crosstalk_range: CrosstalkRange
    crosstalk_exponent: float
    significance: float
    max_cells_per_module: float
    module_area: FloatArray
    io_per_module: float
    interconnect: InterconnectKind
    link_error: FloatArray | None
    links_per_boundary_cell: float
    line_pitch: FloatArray | None
    wiring_layers: int
    reconfigurable: bool
    calibration: CalibrationSpec
    near_field_links: bool


@dataclass(frozen=True)
class CellState:
    """Per-sample cell-level results of the upstream stages (SI units)."""

    p_1q: FloatArray
    p_2q: FloatArray
    p_meas: FloatArray
    p_reset: FloatArray
    p_idle: FloatArray
    p_leak: FloatArray
    p_correlated: FloatArray
    erasure_2q: FloatArray
    p_crosstalk_nn: FloatArray
    p_crosstalk_gate: FloatArray
    t_round: FloatArray
    t_meas: FloatArray
    cell_yield: FloatArray
    placement_yield: FloatArray | None
    hardware_cost_per_cell: FloatArray
    fixed_cost: FloatArray
    fixed_power: FloatArray
    heat_load_per_cell: FloatArray
    cooling_power_per_cell: FloatArray
    cell_area: FloatArray
    pitch: FloatArray
    qubits_per_cell: int
    connectivity: int


@dataclass(frozen=True)
class Rates:
    control_line_cost: FloatArray
    control_line_power: FloatArray
    readout_channel_cost: FloatArray
    readout_channel_power: FloatArray
    module_cost: FloatArray
    link_cost: FloatArray
    link_power: FloatArray
    calibration_time_per_parameter: FloatArray
    shared_line_fault: FloatArray


@dataclass(frozen=True)
class ScaleRules:
    model: ToySurfaceCodeModel
    weights: ToyNoiseWeights
    target_single: float
    percentile: float
    d_max: int
    policy: str
    routing: str
    iterations: int
    power_density_limit_w_per_m2: float
    min_module_yield: float


def _cap(margin: FloatArray) -> FloatArray:
    return np.minimum(np.where(np.isnan(margin), np.nan, margin), st.MARGIN_CAP)


def array_state(
    n_cells: float, cell: CellState, arch: ArchitectureScaling, rates: Rates, rules: ScaleRules
) -> dict[str, FloatArray]:
    """Resources, errors and margins of an array of ``n_cells`` working cells."""
    n = float(n_cells)
    ones = np.ones_like(cell.p_1q)
    n_tile = float(min(arch.cells_per_tile or n, n))
    tiles = math.ceil(n / n_tile)

    spatial = np.ceil(n_tile / arch.spot)  # spatial channels per tile
    if arch.control is ControlScheme.INDIVIDUAL:
        c_tile = arch.lines_per_cell * spatial
    elif arch.control is ControlScheme.CROSSBAR:
        c_tile = arch.lines_per_cell * 2.0 * np.ceil(np.sqrt(spatial))
    else:
        c_tile = (
            st.control_lines(arch.control, n_tile, arch.lines_per_cell, arch.control_mux) * ones
        )
    if arch.readout is ReadoutScheme.INDIVIDUAL:
        r_tile = spatial
    else:
        r_tile = st.readout_channels(arch.readout, n_tile, arch.readout_mux) * ones
    lines, readouts = tiles * c_tile, tiles * r_tile

    crowd_ctrl = np.maximum(arch.spot, st.spectral_fanout(arch.control, n_tile, arch.control_mux))
    crowd_ro = np.maximum(arch.spot, st.readout_spectral_fanout(arch.readout, arch.readout_mux))
    crowding = np.minimum(np.maximum(crowd_ctrl, crowd_ro), n)  # cannot exceed the array
    selectivity = _cap(np.where(crowding > 1.0, arch.spectral_slots / crowding, st.MARGIN_CAP))

    io_tile = (c_tile + r_tile) / arch.io_demux
    io_margin = _cap(arch.io_per_module / io_tile)

    wired = np.zeros_like(ones)
    if arch.control in _LINE_BASED_CONTROL:
        wired = wired + c_tile
    if arch.readout in _LINE_BASED_READOUT:
        wired = wired + r_tile
    if arch.line_pitch is not None and np.any(wired > 0):
        needed = st.escape_pitch(1.0, n_tile, arch.line_pitch, arch.wiring_layers) * wired
        dilution = np.maximum(1.0, needed / cell.pitch)
    else:
        dilution = ones.copy()
    wiring_margin = _cap(1.0 / dilution) if arch.near_field_links else st.MARGIN_CAP * ones
    area_cell = cell.cell_area * dilution**2

    y = np.clip(cell.cell_yield, 1e-12, 1.0)
    fabricated = n / y if arch.reconfigurable else n * ones
    cap_area = arch.module_area / area_cell
    cap_io = np.floor(io_margin) * n_tile if math.isfinite(arch.io_per_module) else np.inf * ones
    per_module = np.minimum(np.minimum(cap_area, cap_io), arch.max_cells_per_module)
    per_module = np.where(per_module >= 1.0, per_module, np.nan)
    modules = np.maximum(1.0, np.ceil(fabricated / per_module))  # NaN stays NaN
    in_module = np.minimum(per_module, fabricated)
    interconnect_ok = np.where(
        (modules <= 1.0) | (arch.interconnect is not InterconnectKind.NONE), 1.0, 0.0
    )
    interconnect_ok = np.where(np.isnan(modules), np.nan, interconnect_ok)
    # the working cells of a module form the lattice that meets the module boundary
    working_per_module = in_module * y if arch.reconfigurable else in_module
    links = st.module_grid_links(modules, working_per_module, arch.links_per_boundary_cell)
    link_fraction = np.clip(links / max(cell.connectivity / 2.0 * n, 1.0), 0.0, 1.0)

    if arch.reconfigurable:
        module_yield = ones.copy()
        placement_array = ones.copy()
    else:
        module_yield = y**in_module
        placement = cell.placement_yield if cell.placement_yield is not None else ones
        placement_array = np.clip(placement, 1e-12, 1.0) ** in_module
    module_yield_margin = _cap(module_yield / rules.min_module_yield)

    xt_factor = st.crosstalk_factor(
        n, arch.crosstalk_range, arch.crosstalk_exponent, cell.connectivity
    )
    # Crosstalk per cell at this size. The cell-level gate errors already contain the
    # gate-declared crosstalk at nearest-neighbour strength (factor 1): only the excess
    # is added for those; error-budget crosstalk is applied here in full.
    p_xt = (cell.p_crosstalk_nn + cell.p_crosstalk_gate) * xt_factor
    xt_added = cell.p_crosstalk_nn * xt_factor + cell.p_crosstalk_gate * max(xt_factor - 1.0, 0.0)
    fanout = st.shared_line_fanout(arch.control, n_tile, arch.control_mux)
    correlated_rate = n * cell.p_correlated + lines * rates.shared_line_fault

    partners = st.significant_partners(
        n, arch.crosstalk_range, arch.crosstalk_exponent, arch.significance, cell.connectivity
    )
    cal = arch.calibration
    parameters = (
        n * cal.parameters_per_cell
        + n * cell.connectivity / 2.0 * cal.parameters_per_coupling
        + (n * partners / 2.0 + n * (crowding - 1.0) / 2.0) * cal.parameters_per_crosstalk_pair
    )

    power_marginal = (
        n * cell.cooling_power_per_cell
        + fabricated * cell.heat_load_per_cell
        + lines * rates.control_line_power
        + readouts * rates.readout_channel_power
        + links * rates.link_power
    )
    density = cell.heat_load_per_cell / area_cell  # W/m^2 dissipated on the chip
    density_margin = _cap(
        np.where(
            density > 0,
            rules.power_density_limit_w_per_m2 / np.maximum(density, 1e-300),
            st.MARGIN_CAP,
        )
    )
    cost_marginal = (
        fabricated * cell.hardware_cost_per_cell
        + lines * rates.control_line_cost
        + readouts * rates.readout_channel_cost
        + modules * rates.module_cost
        + links * rates.link_cost
    )

    p2 = compose_errors([cell.p_2q, xt_added])
    if arch.link_error is not None:
        p2 = (1.0 - link_fraction) * p2 + link_fraction * compose_errors([p2, arch.link_error])
    time_factor = st.readout_time_factor(arch.readout, arch.readout_mux)
    t_round = cell.t_round + (time_factor - 1.0) * cell.t_meas
    p_idle = cell.p_idle * t_round / cell.t_round
    p_eff = effective_error_rate(
        p_1q=cell.p_1q,
        p_2q=p2,
        p_meas=cell.p_meas,
        p_reset=cell.p_reset,
        p_idle=p_idle,
        p_leak=cell.p_leak,
        p_correlated=cell.p_correlated,
        erasure_fraction_2q=cell.erasure_2q,
        weights=rules.weights,
    )
    degree = (
        (n - 1.0)
        if arch.crosstalk_range is CrosstalkRange.ALL_TO_ALL
        else min(float(cell.connectivity), n - 1.0)
    )
    return {
        "cells": n * ones,
        "physical_qubits": n * cell.qubits_per_cell * ones,
        "fabricated_cells": fabricated,
        "tiles": tiles * ones,
        "control_channels": lines,
        "readout_channels": readouts,
        "external_io": (lines + readouts) / arch.io_demux,
        "modules": modules,
        "interconnect_links": links,
        "link_fraction": link_fraction,
        "connectivity": degree * ones,
        "spectral_crowding": crowding,
        "selectivity_margin": selectivity,
        "crosstalk_error": p_xt,
        "correlated_cluster": fanout * ones,
        "correlated_error_rate": correlated_rate,
        "calibration_parameters": parameters,
        "calibration_time": parameters * rates.calibration_time_per_parameter,
        "power": cell.fixed_power + power_marginal,
        "power_marginal": power_marginal,
        "power_density": density,
        "area": fabricated * area_cell,
        "array_yield": module_yield,
        "placement_array_yield": placement_array,
        "wiring_dilution": dilution,
        "total_cost": cell.fixed_cost + cost_marginal,
        "cost_marginal": cost_marginal,
        "round_time": t_round,
        "p_eff": p_eff,
        "io_margin": io_margin,
        "wiring_margin": wiring_margin,
        "module_yield_margin": module_yield_margin,
        "power_density_margin": density_margin,
        "interconnect_ok": interconnect_ok,
    }


def _shared_line_error(state: dict[str, FloatArray], d: float, rates: Rates) -> FloatArray:
    """Logical error per round from shared-line faults whose fan-out reaches (d + 1) / 2."""
    if float(np.median(state["correlated_cluster"])) < (d + 1.0) / 2.0:
        return np.zeros_like(state["cells"])
    lines_per_patch = state["control_channels"] / state["cells"] * st.surface_code_cells(d)
    return lines_per_patch * rates.shared_line_fault


def _correlated_margin(
    state: dict[str, FloatArray], d: float, target: float, rates: Rates
) -> FloatArray:
    p_corr = _shared_line_error(state, d, rates)
    return _cap(np.where(p_corr > 0, target / np.maximum(p_corr, 1e-300), st.MARGIN_CAP))


_PER_LOGICAL = {
    "physical_qubits_per_logical": "physical_qubits",
    "cost_per_logical_qubit": "total_cost",
    "power_per_logical_qubit": "power",
    "area_per_logical_qubit": "area",
    "calibration_parameters_per_logical_qubit": "calibration_parameters",
}


def _distance(p_eff: FloatArray, target: float, rules: ScaleRules) -> int | None:
    finite = p_eff[np.isfinite(p_eff)]
    if finite.size == 0:
        return None
    return rules.model.required_distance(
        float(np.percentile(finite, rules.percentile)), target, rules.d_max
    )


def logical_state(
    n_logical: int,
    p_eff_cell: FloatArray,
    cell: CellState,
    arch: ArchitectureScaling,
    rates: Rates,
    rules: ScaleRules,
) -> tuple[dict[str, FloatArray], str | None]:
    """State of an ``n_logical``-qubit processor and the reason if no distance works."""
    target = (
        rules.target_single / n_logical
        if rules.policy == "processor_budget"
        else (rules.target_single)
    )
    patches = math.ceil(st.routing_patches(n_logical, rules.routing))
    distance = _distance(p_eff_cell, target, rules)
    reason: str | None = None
    state: dict[str, FloatArray] | None = None
    if distance is None:
        reason = "no code distance reaches the target at the cell-level error rate"
    else:
        for _ in range(rules.iterations):
            state = array_state(patches * st.surface_code_cells(distance), cell, arch, rates, rules)
            new = _distance(state["p_eff"], target, rules)
            if new is None:
                reason = "size-dependent errors (crosstalk, links, readout time) prevent the target"
                break
            if new == distance:
                break
            distance = new
        else:  # not converged within the iterations: evaluate the last distance
            state = array_state(patches * st.surface_code_cells(distance), cell, arch, rates, rules)
    if reason is not None or state is None or distance is None:
        structural = array_state(
            patches * st.surface_code_cells(rules.d_max), cell, arch, rates, rules
        )
        nan = np.full_like(cell.p_1q, np.nan)
        out = dict.fromkeys(structural, nan)
        for key in (
            "io_margin",
            "wiring_margin",
            "module_yield_margin",
            "power_density_margin",
            "interconnect_ok",
            "selectivity_margin",
            "spectral_crowding",
            "p_eff",
        ):
            out[key] = structural[key]
        out.update(dict.fromkeys(_PER_LOGICAL, nan))
        out.update(
            {
                "code_distance": nan,
                "qec_overhead": nan,
                "routing_overhead": np.full_like(nan, patches / n_logical - 1.0),
                "logical_error_per_round": nan,
                "logical_target": np.full_like(nan, target),
                "threshold_margin": _cap(rules.model.threshold / structural["p_eff"]),
                "distance_reachable": np.zeros_like(nan),
                "correlated_margin": _correlated_margin(
                    structural, float(rules.d_max), target, rates
                ),
            }
        )
        return out, reason or "no state"
    d = float(distance)
    cells_per_patch = st.surface_code_cells(d)
    p_l = rules.model.logical_error_per_round(state["p_eff"], int(distance))
    p_corr = _shared_line_error(state, d, rates)
    n_cells = state["cells"]
    state.update({name: state[total] / n_logical for name, total in _PER_LOGICAL.items()})
    state.update(
        {
            "code_distance": np.full_like(p_l, d),
            "qec_overhead": np.full_like(p_l, cells_per_patch),
            "routing_overhead": np.full_like(p_l, patches / n_logical - 1.0),
            "logical_error_per_round": p_l + p_corr,
            "logical_target": np.full_like(p_l, target),
            "threshold_margin": _cap(rules.model.threshold / state["p_eff"]),
            "distance_reachable": np.ones_like(p_l),
            "correlated_margin": _correlated_margin(state, d, target, rates),
            "cells": n_cells,
        }
    )
    return state, None


#: Checks that make up "a credible path to scale" (all margins must reach 1).
CREDIBLE_PATH_CHECKS: dict[str, str] = {
    "threshold": "threshold_margin",
    "distance": "distance_reachable",
    "addressing": "selectivity_margin",
    "module_io": "io_margin",
    "interconnect": "interconnect_ok",
    "module_yield": "module_yield_margin",
    "power_density": "power_density_margin",
    "wiring": "wiring_margin",
    "correlated_errors": "correlated_margin",
}


def credible_path(state: dict[str, FloatArray]) -> tuple[FloatArray, dict[str, FloatArray]]:
    """Per-sample indicator that every scaling check passes, and each check separately."""
    checks = {
        name: np.where(np.nan_to_num(state[key], nan=0.0) >= 1.0, 1.0, 0.0)
        for name, key in CREDIBLE_PATH_CHECKS.items()
    }
    combined = np.ones_like(next(iter(checks.values())))
    for passed in checks.values():
        combined = combined * passed
    return combined, checks
