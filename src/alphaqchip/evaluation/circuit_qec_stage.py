"""Circuit-level surface-code stage: Stim sampling + PyMatching decoding (QEC step F5).

Builds the design's median circuit noise model from the cell-noise outputs,
calibrates the surface-code law for that noise mix
(:mod:`alphaqchip.qec.calibration`) and publishes:

* ``qec.circuit.threshold_scale``: factor by which every error rate may grow (> 1)
  or must shrink (< 1) to sit at the threshold of the rotated surface code;
* ``qec.circuit.threshold`` / ``qec.circuit.prefactor``: the fitted law
  p_L = A (p_eff / p_th)^((d+1)/2) in this design's p_eff units, which the
  surface-code and scaling stages then use instead of the global toy law;
* ``qec.circuit.logical_error_d<d>``: simulated logical error per round of the
  design itself at the configured distances.

The simulation is genuine for the stated noise model; the noise model is as
toy as its inputs, and the toy taint propagates through provenance.
"""

from __future__ import annotations

import numpy as np

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.evaluation.context import EvaluationContext
from alphaqchip.evaluation.interfaces import MonteCarloEvaluator
from alphaqchip.evaluation.settings import ToyPhysicsSettings

_RATES = ("p_1q", "p_2q", "p_meas", "p_reset", "p_idle", "p_leak", "erasure_fraction_2q")


class CircuitSurfaceCodeStage(MonteCarloEvaluator):
    name = "circuit.surface_code"
    fidelity = FidelityLevel.F5_OPEN_SYSTEM
    is_toy = False
    requires = frozenset({"circuit_noise"})
    provides = frozenset({"circuit_qec"})

    def __init__(self, settings: ToyPhysicsSettings) -> None:
        self.settings = settings

    def run(self, ctx: EvaluationContext) -> None:
        from alphaqchip.qec.calibration import calibrate, median_noise_model
        from alphaqchip.qec.pymatching_adapter import is_available

        if not is_available():
            ctx.flag(
                "circuit-level QEC skipped: Stim/PyMatching not installed "
                '(pip install -e ".[qec]"); toy surface-code law used'
            )
            return
        prod = self.producer()
        rates = {name: ctx.get(f"noise.{name}") for name in _RATES if ctx.has(f"noise.{name}")}
        sources = [f"noise.{name}" for name in rates]
        split = None  # Pauli split of the idle error (x, y, z), when the cell noise gives one
        if all(ctx.has(f"noise.p_idle_{a}") for a in "xyz"):
            split = np.array([float(np.median(ctx.get(f"noise.p_idle_{a}"))) for a in "xyz"])
            sources += [f"noise.p_idle_{a}" for a in "xyz"]
        if ctx.has("noise.p_crosstalk"):  # per-round crosstalk acts on the data like idling
            crosstalk = ctx.get("noise.p_crosstalk")
            rates["p_idle"] = 1.0 - (1.0 - rates["p_idle"]) * (1.0 - crosstalk)
            sources.append("noise.p_crosstalk")
            if split is not None:  # unknown crosstalk: depolarising
                split = split + float(np.median(crosstalk)) / 3.0
        idle_pauli = None
        if split is not None and split.sum() > 0:
            fx, fy, fz = (float(x) for x in split / split.sum())
            idle_pauli = (fx, fy, fz)
        if ctx.has("noise.p_correlated") and float(np.median(ctx.get("noise.p_correlated"))) > 0:
            ctx.flag(
                "circuit-level QEC: correlated multi-qubit errors are not in the circuit model"
            )
        noise = median_noise_model(
            rates, float(np.median(ctx.get("noise.t_round", "s"))), idle_pauli=idle_pauli
        )
        channels = noise.stim_channels()
        saturated = [
            name
            for name, value, limit in (
                ("idle", channels["idle"], 0.7),
                ("measure", channels["measure"], 0.45),
                ("reset", channels["reset"], 0.45),
            )
            if value >= limit
        ]
        if saturated:
            ctx.flag(
                f"circuit-level QEC: {', '.join(saturated)} error saturated; the required "
                "improvement is larger than the threshold scale shows"
            )
        p_eff = float(np.median(ctx.get("noise.p_eff")))
        q = self.settings.qec
        per_basis = {
            basis: calibrate(
                noise,
                p_eff,
                self.settings.circuit_qec.calibration(),
                start_scale=q.threshold / p_eff if p_eff > 0 else 1.0,
                basis=basis,
            )
            for basis in self.settings.circuit_qec.bases
        }
        found = {b: c for b, c in per_basis.items() if c.threshold_scale is not None}
        basis, cal = (
            min(found.items(), key=lambda kv: kv[1].threshold_scale or 0.0)
            if found
            else next(iter(per_basis.items()))
        )
        for note in cal.notes:
            ctx.flag(f"circuit-level QEC: {note}")
        bases_txt = "/".join(per_basis)
        method = (
            f"rotated surface code memory ({bases_txt} basis; the {basis} basis limits), "
            "Stim + PyMatching (MWPM)"
            + ("" if idle_pauli is None else ", idle noise with its Pauli split")
        )
        if cal.threshold_scale is not None:
            ctx.put(
                "qec.circuit.threshold_scale",
                cal.threshold_scale,
                "",
                sources=sources,
                producer=prod,
                notes=(
                    "p_th / p_eff of the fitted law: factor by which every error rate may grow "
                    f"(> 1) or must shrink (< 1) to reach threshold; {method}"
                ),
            )
        if cal.model is not None:
            fit = f"fit p_L = A (p_eff/p_th)^((d+1)/2) below threshold; {method}"
            ctx.put(
                "qec.circuit.threshold",
                cal.model.threshold,
                "",
                sources=[*sources, "noise.p_eff"],
                producer=prod,
                notes=fit,
            )
            ctx.put(
                "qec.circuit.prefactor",
                cal.model.prefactor,
                "",
                sources=[*sources, "noise.p_eff"],
                producer=prod,
                notes=fit,
            )
        for point in cal.design_point:
            ctx.put(
                f"qec.circuit.logical_error_d{point.distance}",
                point.per_round,
                "",
                sources=sources,
                producer=prod,
                notes=(
                    f"simulated at the design's median noise: {point.errors} logical errors in "
                    f"{point.shots} shots of {point.distance} rounds, 95 % interval "
                    f"[{point.ci_low:.3g}, {point.ci_high:.3g}] per round"
                ),
            )
        ctx.diagnostics["circuit_qec"] = {
            "method": method,
            "channels": channels,
            "p_eff_reference": cal.p_eff_reference,
            "threshold_scale": cal.threshold_scale,
            "crossing_scales": cal.crossing,
            "fit": None
            if cal.model is None
            else {"threshold": cal.model.threshold, "prefactor": cal.model.prefactor},
            "points": [vars(p) for p in cal.points],
            "design_point": [vars(p) for p in cal.design_point],
            "notes": list(cal.notes),
            "idle_pauli": idle_pauli,
            "limiting_basis": basis,
            "bases": {
                b: {"threshold_scale": c.threshold_scale, "crossing_scales": c.crossing}
                for b, c in per_basis.items()
            },
        }
