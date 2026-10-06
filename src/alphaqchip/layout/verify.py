"""Feed a layout back into the full AlphaQChip pipeline (the paper's final evaluation).

The pipeline's cell model has one inter-cell coupling and a declared crosstalk.
A layout changes three inputs of the candidate:

* the link coupling: scaled to the *slowest* intended coupling of the layout
  (layers are synchronous, so the slowest gate sets the round time; the pipeline
  then charges every link gate that duration, which is conservative for the
  gate error). A declared strength is scaled; a dipolar link given by its
  distance gets the effective distance r (J_ref / J)^(1/3). The relative
  uncertainty is kept;
* ``error_budget.crosstalk``: the layout's always-on crosstalk per cell and round
  (TOY decoupling residual);
* ``integration.cell_pitch``: scaled with the square root of the layout's area
  relative to the regular layout.

The modified candidate and the original are evaluated by the same pipeline
(toy or circuit-level) on common random numbers (the original's Monte Carlo
stream), so the difference is the layout's effect, not sampling noise.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

from alphaqchip.core.enums import CouplingMechanism, FidelityLevel
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.models import Candidate
from alphaqchip.core.provenance import Provenance
from alphaqchip.core.uncertainty import rescale
from alphaqchip.layout.netlist import LayoutNetlist, link_coupling

PRODUCER = "alphaqchip.layout"


@dataclass(frozen=True)
class LayoutEffect:
    """What a layout changes in the cell model (from the proxy)."""

    coupling_slowest_hz: float
    coupling_median_hz: float
    reference_coupling_hz: float
    p_crosstalk: float
    area_ratio: float
    min_distance_m: float
    edge_distance_median_m: float

    @property
    def coupling_factor(self) -> float:
        return self.coupling_slowest_hz / self.reference_coupling_hz

    def to_dict(self) -> dict[str, float]:
        return {**asdict(self), "coupling_factor": self.coupling_factor}


def layout_effect(netlist: LayoutNetlist, positions_m: np.ndarray) -> LayoutEffect:
    from alphaqchip.layout.proxy import LayoutProxy

    out = LayoutProxy(netlist, "cpu").evaluate_np(np.asarray(positions_m, dtype=float), True)
    reference = netlist.physics.reference_coupling_hz
    if not math.isfinite(reference) or reference <= 0:
        raise ValueError(
            "netlist has no reference coupling (build it with netlist_from_evaluation)"
        )
    return LayoutEffect(
        coupling_slowest_hz=float(out["J_edge_min"][0]),
        coupling_median_hz=float(out["J_edge_median"][0]),
        reference_coupling_hz=float(reference),
        p_crosstalk=float(out["p_crosstalk"][0]),
        area_ratio=float(out["area"][0]),
        min_distance_m=float(out["min_distance_m"][0]),
        edge_distance_median_m=float(np.median(out["edge_distance_m"][0])),
    )


def _scaled(est: Estimate, factor: float, note: str) -> Estimate:
    provenance = Provenance.derived(
        [est.provenance],
        producer=PRODUCER,
        producer_fidelity=FidelityLevel.F0_EMPIRICAL,
        producer_is_toy=True,
        notes=note,
    )
    return Estimate(
        value=est.value * factor,
        unit=est.unit,
        uncertainty=rescale(est.uncertainty, factor),
        provenance=provenance,
    )


def apply_layout(candidate: Candidate, effect: LayoutEffect, label: str) -> Candidate:
    """Candidate whose coupling, crosstalk and cell pitch follow the layout."""
    _, coupling = link_coupling(candidate)
    note = f"layout '{label}' (slowest intended coupling; TOY layout proxy)"
    factor = effect.coupling_factor
    if coupling.strength is not None:
        new_coupling = coupling.model_copy(
            update={"strength": _scaled(coupling.strength, factor, note)}
        )
    elif coupling.mechanism is CouplingMechanism.MAGNETIC_DIPOLAR and coupling.distance is not None:
        new_coupling = coupling.model_copy(
            update={"distance": _scaled(coupling.distance, factor ** (-1.0 / 3.0), note)}
        )
    else:
        new_coupling = coupling.model_copy(
            update={
                "strength": Estimate.toy(effect.coupling_slowest_hz, "Hz", notes=note),
                "tensor": None,
            }
        )
    couplings = tuple(new_coupling if c.id == coupling.id else c for c in candidate.couplings)
    crosstalk = Estimate.toy(
        effect.p_crosstalk,
        notes=f"layout '{label}': always-on crosstalk per cell and round (TOY decoupling residual)",
    )
    budget = candidate.error_budget.model_copy(update={"crosstalk": crosstalk})
    pitch = candidate.integration.cell_pitch or coupling.distance
    integration = candidate.integration
    if pitch is not None:
        integration = integration.model_copy(
            update={"cell_pitch": _scaled(pitch, math.sqrt(effect.area_ratio), note)}
        )
    return candidate.model_copy(
        update={
            "id": f"{candidate.id}+layout-{label}",
            "name": f"{candidate.name} [layout: {label}]",
            "couplings": couplings,
            "error_budget": budget,
            "integration": integration,
            "tags": (*candidate.tags, "layout"),
            "parent_candidates": (*candidate.parent_candidates, candidate.id),
        }
    )


COMPARED = (
    ("coupling strength (Hz)", "coupling.{link}.strength", "median"),
    ("two-qubit step time (s)", "noise.t_2q", "median"),
    ("round time (s)", "noise.t_round", "median"),
    ("p_2q", "noise.p_2q", "median"),
    ("p_crosstalk", "noise.p_crosstalk", "median"),
    ("p_idle", "noise.p_idle", "median"),
    ("p_eff", "noise.p_eff", "median"),
    ("p_eff / threshold", "qec.p_eff_over_threshold", "median"),
    ("circuit-level threshold scale", "qec.circuit.threshold_scale", "median"),
    ("logical error / round", "qec.logical_error_per_round", "median"),
    ("required distance", "qec.required_distance", "median"),
    ("area / logical qubit (m^2)", "cost.area_per_logical_qubit", "median"),
    ("cost / logical qubit (USD)", "cost.total_per_logical_qubit", "median"),
    # scale-level checks the layout can break: spectral addressing of the cells within
    # one resolvable spot, and wiring escape (>= 1 passes)
    ("addressing margin (scale)", "scale.ref.selectivity_margin", "median"),
    ("wiring margin (scale)", "scale.ref.wiring_margin", "median"),
    ("P(credible path to scale)", "scale.credible_path", "mean"),
)


def compare(before: Any, after: Any, link: str) -> list[dict[str, Any]]:
    """Median outputs of the original and the laid-out candidate."""
    rows = []
    for label, template, statistic in COMPARED:
        key = template.format(link=link)
        a, b = before.outputs.get(key), after.outputs.get(key)
        if a is None or b is None:
            continue
        rows.append(
            {
                "quantity": label,
                "key": key,
                "design": float(a.statistic(statistic)),
                "layout": float(b.statistic(statistic)),
            }
        )
    return rows
