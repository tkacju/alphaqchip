"""``toy.scaling``: how a candidate behaves from 10 cells to 1,000 logical qubits (TOY).

Builds the cell-level state from the upstream stages, resolves the
candidate's :class:`~alphaqchip.core.models.ScalingSpec`, then writes

* physical sweep (``settings.physical_sizes`` cells): ``scale.physical.<N>.<q>``
* logical sweep (``settings.logical_sizes`` logical qubits):
  ``scale.logical.<L>.<q>``; the largest L is the reference scale, aliased as
  ``scale.ref.<q>`` for objectives and constraints
* scaling laws on dense log grids: ``scaling.<sweep>.<q>.exponent`` (tail
  exponent) and the classified law in ``diagnostics["scaling"]``
* ``scale.credible_path`` (per sample: every check passes at the reference
  scale), ``scale.check.<name>``, ``scale.max_resource_exponent``

The structural relations are documented in :mod:`alphaqchip.scaling`; the
hardware descriptors and rates of the seeds are TOY, and the stage is toy.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import replace
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import CouplingMechanism, DegreeOfFreedom
from alphaqchip.core.models import ScalingSpec
from alphaqchip.evaluation.context import DECLARATIONS_KEY, EvaluationContext
from alphaqchip.evaluation.interfaces import MonteCarloEvaluator
from alphaqchip.evaluation.settings import ToyPhysicsSettings, ToyScalingSettings
from alphaqchip.qec.logical_qubit import ToySurfaceCodeModel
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

FloatArray = npt.NDArray[np.float64]

NEAR_FIELD = frozenset(
    {CouplingMechanism.MAGNETIC_DIPOLAR, CouplingMechanism.EXCHANGE, CouplingMechanism.ELECTRICAL}
)
#: Reported quantities and their output units (roll-up values are SI).
PHYSICAL_QUANTITIES: dict[str, str] = {
    "physical_qubits": "",
    "fabricated_cells": "",
    "control_channels": "",
    "readout_channels": "",
    "external_io": "",
    "connectivity": "",
    "spectral_crowding": "",
    "selectivity_margin": "",
    "crosstalk_error": "",
    "correlated_cluster": "",
    "correlated_error_rate": "",
    "calibration_parameters": "",
    "calibration_time": "s",
    "power": "W",
    "power_density": "W/cm**2",
    "area": "mm**2",
    "array_yield": "",
    "placement_array_yield": "",
    "modules": "",
    "interconnect_links": "",
    "wiring_dilution": "",
    "total_cost": "USD",
    "round_time": "us",
    "p_eff": "",
}
LOGICAL_QUANTITIES: dict[str, str] = {
    **PHYSICAL_QUANTITIES,
    "code_distance": "",
    "cells": "",
    "physical_qubits_per_logical": "",
    "qec_overhead": "",
    "routing_overhead": "",
    "logical_error_per_round": "",
    "logical_target": "",
    "cost_per_logical_qubit": "USD",
    "power_per_logical_qubit": "W",
    "area_per_logical_qubit": "mm**2",
    "calibration_parameters_per_logical_qubit": "",
    "threshold_margin": "",
    "io_margin": "",
    "module_yield_margin": "",
    "power_density_margin": "",
    "wiring_margin": "",
    "correlated_margin": "",
    "interconnect_ok": "",
}
_SI_FACTOR = {"mm**2": 1e6, "W/cm**2": 1e-4, "us": 1e6}
#: Quantities classified per sweep; cost and power use their size-dependent part.
LAW_QUANTITIES: dict[str, tuple[str, ...]] = {
    "physical": (
        "physical_qubits",
        "control_channels",
        "readout_channels",
        "external_io",
        "connectivity",
        "spectral_crowding",
        "selectivity_margin",
        "crosstalk_error",
        "correlated_error_rate",
        "calibration_parameters",
        "power_marginal",
        "area",
        "array_yield",
        "placement_array_yield",
        "modules",
        "interconnect_links",
        "cost_marginal",
        "p_eff",
    ),
    "logical": (
        "physical_qubits",
        "physical_qubits_per_logical",
        "code_distance",
        "control_channels",
        "readout_channels",
        "calibration_parameters",
        "power_marginal",
        "area",
        "modules",
        "interconnect_links",
        "cost_marginal",
        "crosstalk_error",
        "correlated_error_rate",
        "array_yield",
        "p_eff",
    ),
}
RESOURCE_QUANTITIES = (
    "physical_qubits",
    "control_channels",
    "readout_channels",
    "calibration_parameters",
    "power_marginal",
    "area",
    "cost_marginal",
    "interconnect_links",
    "modules",
)
_LAW_NAMES = {"power_marginal": "power", "cost_marginal": "total_cost"}


class ToyScalingStage(MonteCarloEvaluator):
    name = "toy.scaling"
    requires = frozenset({"qec", "cost", "circuit_noise"})
    provides = frozenset({"scaling"})

    def __init__(self, physics: ToyPhysicsSettings, settings: ToyScalingSettings) -> None:
        self.physics = physics
        self.settings = settings
        q = physics.qec
        self.rules = ScaleRules(
            model=ToySurfaceCodeModel(
                threshold=q.threshold, prefactor=q.prefactor, max_logical_error=q.max_logical_error
            ),
            weights=q.weights,
            target_single=q.target_logical_error_per_round,
            percentile={"median": 50.0, "p84": 84.0, "p97.5": 97.5}[q.target_statistic],
            d_max=q.d_max,
            policy=settings.logical_target_policy,
            routing=settings.routing,
            iterations=settings.distance_iterations,
            power_density_limit_w_per_m2=settings.power_density_limit_W_per_cm2 * 1e4,
            min_module_yield=settings.min_module_yield,
        )

    # ------------------------------------------------------------ inputs
    def _cell(self, ctx: EvaluationContext, sources: list[str]) -> CellState:
        cand = ctx.candidate
        integ = cand.integration

        def out(key: str, unit: str | None = None) -> FloatArray:
            sources.append(key)
            return ctx.get(key, unit)

        if integ.cell_pitch is not None:
            pitch = ctx.sample("integration.cell_pitch", integ.cell_pitch, "m")
            sources.append("integration.cell_pitch")
        elif integ.footprint_per_cell is not None:
            area = ctx.sample("integration.footprint_per_cell", integ.footprint_per_cell, "m**2")
            pitch = np.sqrt(area)
            sources.append("integration.footprint_per_cell")
        else:
            ctx.flag("scaling: no cell pitch or footprint; area and addressing crowding undefined")
            pitch = np.full(ctx.n_samples, np.nan)
        if integ.footprint_per_cell is not None:
            cell_area = ctx.sample(
                "integration.footprint_per_cell", integ.footprint_per_cell, "m**2"
            )
        else:
            cell_area = pitch**2
        quantum = [c for c in cand.active_components() if c.dof is not DegreeOfFreedom.CLASSICAL]
        return CellState(
            p_1q=out("noise.p_1q"),
            p_2q=out("noise.p_2q"),
            p_meas=out("noise.p_meas"),
            p_reset=out("noise.p_reset"),
            p_idle=out("noise.p_idle"),
            p_leak=out("noise.p_leak"),
            p_correlated=out("noise.p_correlated"),
            erasure_2q=out("noise.erasure_fraction_2q"),
            p_crosstalk_nn=out("noise.p_crosstalk"),
            p_crosstalk_gate=self._gate_crosstalk(ctx, sources),
            t_round=out("noise.t_round", "s"),
            t_meas=out("noise.t_meas", "s"),
            cell_yield=out("cost.cell_yield"),
            placement_yield=out("cost.placement_yield")
            if ctx.has("cost.placement_yield")
            else None,
            hardware_cost_per_cell=out("cost.hardware_per_cell", "USD"),
            fixed_cost=out("cost.fixed", "USD"),
            fixed_power=out("cost.fixed_power", "W"),
            heat_load_per_cell=out("cost.heat_load_per_cell", "W"),
            cooling_power_per_cell=out("cost.cooling_power_per_cell", "W"),
            cell_area=cell_area,
            pitch=pitch,
            qubits_per_cell=max(len(quantum), 1),
            connectivity=integ.connectivity or 4,
        )

    @staticmethod
    def _gate_crosstalk(ctx: EvaluationContext, sources: list[str]) -> FloatArray:
        """Crosstalk declared on the cell's two-qubit gates (already in their error at NN level)."""
        total = np.zeros(ctx.n_samples)
        for name in ctx.candidate.cell.two_qubit_gate:
            op = ctx.candidate.operation(name)
            if op.crosstalk is not None:
                key = f"operations[{name}].crosstalk"
                total = total + ctx.sample(key, op.crosstalk, "")
                sources.append(key)
        return total

    def _architecture(
        self, ctx: EvaluationContext, cell: CellState, sources: list[str]
    ) -> ArchitectureScaling:
        spec = ctx.candidate.scaling
        if ctx.candidate.cost_inputs.heat_load_per_cell is None:
            ctx.flag("scaling: on-chip dissipation per cell not given; power-density check passes")
        if spec == ScalingSpec():
            ctx.flag(
                "scaling descriptors not declared; generic defaults used (individual lines, "
                "64-cell tiles, no module limits)"
            )
        a, m = spec.addressing, spec.module

        def opt(key: str, est: Any, unit: str) -> FloatArray | None:
            if est is None:
                return None
            sources.append(key)
            return ctx.sample(key, est, unit)

        resolution = opt("scaling.addressing.min_spatial_pitch", a.min_spatial_pitch, "m")
        if resolution is not None and np.all(np.isnan(cell.pitch)):
            ctx.flag("scaling: addressing resolution given but cell pitch unknown")
        spot = (
            np.ones(ctx.n_samples)
            if resolution is None
            else np.where(
                np.isnan(cell.pitch),
                1.0,
                np.maximum(1.0, np.ceil((resolution / cell.pitch) ** 2 - 1e-9)),
            )
        )
        slots = opt("scaling.addressing.spectral_slots", a.spectral_slots, "")
        area = opt("scaling.module.module_area", m.module_area, "m**2")
        near_field = any(
            c.intercell and c.used_for_gates and c.mechanism in NEAR_FIELD
            for c in ctx.candidate.couplings
        )
        return ArchitectureScaling(
            control=a.control,
            lines_per_cell=a.control_lines_per_cell,
            control_mux=a.control_multiplexing,
            readout=a.readout,
            readout_mux=a.readout_multiplexing,
            io_demux=a.io_demultiplexing,
            cells_per_tile=m.cells_per_tile,
            spot=spot,
            spectral_slots=np.full(ctx.n_samples, np.inf) if slots is None else slots,
            crosstalk_range=spec.crosstalk.range,
            crosstalk_exponent=spec.crosstalk.exponent,
            significance=spec.crosstalk.significance,
            max_cells_per_module=float(m.max_cells_per_module or math.inf),
            module_area=np.full(ctx.n_samples, np.inf) if area is None else area,
            io_per_module=float(m.io_per_module or math.inf),
            interconnect=m.interconnect,
            link_error=opt("scaling.module.link_error", m.link_error, ""),
            links_per_boundary_cell=m.links_per_boundary_cell,
            line_pitch=opt("scaling.module.line_pitch", m.line_pitch, "m"),
            wiring_layers=m.wiring_layers,
            reconfigurable=m.reconfigurable,
            calibration=spec.calibration,
            near_field_links=near_field,
        )

    def _rates(self, ctx: EvaluationContext, sources: list[str]) -> Rates:
        r = self.settings.rates

        def get(name: str, unit: str) -> FloatArray:
            key = f"scaling_settings.rates.{name}"
            sources.append(key)
            return ctx.sample(key, getattr(r, name), unit)

        return Rates(
            control_line_cost=get("control_line_cost", "USD"),
            control_line_power=get("control_line_power", "W"),
            readout_channel_cost=get("readout_channel_cost", "USD"),
            readout_channel_power=get("readout_channel_power", "W"),
            module_cost=get("module_cost", "USD"),
            link_cost=get("link_cost", "USD"),
            link_power=get("link_power", "W"),
            calibration_time_per_parameter=get("calibration_time_per_parameter", "s"),
            shared_line_fault=get("shared_line_fault_per_round", ""),
        )

    # ------------------------------------------------------------ run
    def run(self, ctx: EvaluationContext) -> None:
        prod, s = self.producer(), self.settings
        sources: list[str] = [DECLARATIONS_KEY]
        rules = self._rules(ctx, sources)
        cell = self._cell(ctx, sources)
        arch = self._architecture(ctx, cell, sources)
        rates = self._rates(ctx, sources)
        p_eff_cell = ctx.get("noise.p_eff")
        sources.append("noise.p_eff")

        def put(key: str, values: FloatArray, unit: str, notes: str | None = None) -> None:
            factor = _SI_FACTOR.get(unit, 1.0)
            ctx.put(key, values * factor, unit, sources=sources, producer=prod, notes=notes)

        for n in s.physical_sizes:
            state = array_state(n, cell, arch, rates, rules)
            for q, unit in PHYSICAL_QUANTITIES.items():
                put(f"scale.physical.{n}.{q}", state[q], unit)

        reasons: dict[int, str] = {}
        reference: dict[str, FloatArray] = {}
        for n_logical in s.logical_sizes:
            state, reason = logical_state(n_logical, p_eff_cell, cell, arch, rates, rules)
            if reason:
                reasons[n_logical] = reason
            for q, unit in LOGICAL_QUANTITIES.items():
                put(f"scale.logical.{n_logical}.{q}", state[q], unit)
            if n_logical == s.reference_logical_size:
                reference = state
        ref_size = s.reference_logical_size
        for q, unit in LOGICAL_QUANTITIES.items():
            put(
                f"scale.ref.{q}",
                reference[q],
                unit,
                notes=f"reference scale: {ref_size} logical qubits",
            )

        passed, checks = credible_path(reference)
        put(
            "scale.credible_path",
            passed,
            "",
            notes=f"1 if every scaling check passes at {ref_size} logical qubits",
        )
        for name, values in checks.items():
            put(f"scale.check.{name}", values, "")
        failing = [name for name, values in checks.items() if float(np.mean(values)) < 0.5]
        if failing:
            ctx.flag(f"no credible path to {ref_size} logical qubits: fails {', '.join(failing)}")
        for n_logical, reason in reasons.items():
            ctx.flag(f"scaling: {n_logical} logical qubits: {reason}")
        if _median(reference["wiring_dilution"]) > 1.0:
            ctx.flag(
                "scaling: wiring escape forces a larger cell pitch than the coupling allows"
                if arch.near_field_links
                else "scaling: wiring escape enlarges the cell pitch (area overhead)"
            )
        if arch.link_error is None and _median(reference["modules"]) > 1:
            ctx.flag("scaling: inter-module link error not given; links treated as ideal")

        laws = self._laws(cell, arch, rates, p_eff_cell, rules)
        exponents = []
        for sweep, quantities in laws.items():
            for q, law in quantities.items():
                put(
                    f"scaling.{sweep}.{q}.exponent",
                    np.full(ctx.n_samples, law["tail_exponent"]),
                    "",
                )
                if sweep == "logical" and q in {_LAW_NAMES.get(r, r) for r in RESOURCE_QUANTITIES}:
                    exponents.append(float(law["tail_exponent"]))
        finite = [e for e in exponents if math.isfinite(e)]
        put(
            "scale.max_resource_exponent",
            np.full(ctx.n_samples, max(finite) if finite else np.nan),
            "",
            notes="largest tail exponent of total resources versus logical qubits (1 = linear)",
        )
        ctx.diagnostics["scaling"] = {
            "reference_logical_qubits": ref_size,
            "laws": laws,
            "failing_checks": failing,
            "unreachable": reasons,
        }

    def _rules(self, ctx: EvaluationContext, sources: list[str]) -> ScaleRules:
        """Scale rules with the circuit-level surface-code law if this design has one."""
        if not (ctx.has("qec.circuit.threshold") and ctx.has("qec.circuit.prefactor")):
            return self.rules
        sources += ["qec.circuit.threshold", "qec.circuit.prefactor"]
        model = ToySurfaceCodeModel(
            threshold=min(float(np.median(ctx.get("qec.circuit.threshold"))), 0.999),
            prefactor=float(np.median(ctx.get("qec.circuit.prefactor"))),
            max_logical_error=self.rules.model.max_logical_error,
        )
        return replace(self.rules, model=model)

    def _laws(
        self,
        cell: CellState,
        arch: ArchitectureScaling,
        rates: Rates,
        p_eff_cell: FloatArray,
        rules: ScaleRules,
    ) -> dict[str, dict[str, dict[str, Any]]]:
        s = self.settings
        grids = {
            "physical": log_grid(*s.physical_fit_range, s.fit_points),
            "logical": log_grid(*s.logical_fit_range, s.fit_points),
        }
        series: dict[str, dict[str, list[float]]] = {"physical": {}, "logical": {}}

        def record(sweep: str, state: dict[str, Any]) -> None:
            names = LAW_QUANTITIES[sweep]
            medians = _row_medians([state[q] for q in names], len(p_eff_cell))
            for q, value in zip(names, medians, strict=True):
                series[sweep].setdefault(q, []).append(float(value))

        for n in grids["physical"]:
            record("physical", array_state(n, cell, arch, rates, rules))
        for n_logical in grids["logical"]:
            record("logical", logical_state(n_logical, p_eff_cell, cell, arch, rates, rules)[0])
        return {
            sweep: {
                _LAW_NAMES.get(q, q): classify(grids[sweep], values).as_dict()
                for q, values in quantities.items()
            }
            for sweep, quantities in series.items()
        }


def _median(values: FloatArray) -> float:
    finite = values[np.isfinite(values)]
    return float(np.median(finite)) if finite.size else float("nan")


def _row_medians(rows: Sequence[Any], n_samples: int) -> FloatArray:
    """``_median`` of many sample arrays in one pass (identical values: the middle element,
    or the mean (a + b) / 2 of the two middle elements, of each row's finite values)."""
    matrix = np.stack([np.broadcast_to(np.asarray(r, dtype=float), (n_samples,)) for r in rows])
    finite = np.isfinite(matrix)
    counts = finite.sum(axis=1)
    ordered = np.sort(np.where(finite, matrix, np.inf), axis=1)  # non-finite values last
    upper = np.minimum(counts // 2, n_samples - 1)
    lower = np.where(counts % 2 == 1, upper, np.maximum(upper - 1, 0))
    hi = np.take_along_axis(ordered, upper[:, None], axis=1)[:, 0]
    lo = np.take_along_axis(ordered, lower[:, None], axis=1)[:, 0]
    with np.errstate(invalid="ignore"):
        medians = np.where(counts % 2 == 1, hi, (lo + hi) / 2.0)
    return np.where(counts == 0, np.nan, medians)
