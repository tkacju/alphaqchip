"""Built-in fidelity-F0 evaluation stages (the TOY pipeline).

candidate -> prefilter -> spin physics -> couplings -> gates -> cell noise
          -> surface code -> cost

What is real and what is toy in these stages:

* real relations: Boltzmann polarisation, point-dipole coupling, Pauli-twirled
  idle channel, coherence-limited gate infidelity, Poisson readout statistics,
  T2 <= 2 T1, Carnot bound, rotated-surface-code qubit count;
* toy rules: error composition along cell sequences, temperature extrapolation,
  spin-bath scaling, the effective-error collapse and the analytic surface-code
  heuristic, the cost/complexity roll-up.

Stages flagged ``is_toy = True`` taint every output they produce. Inputs from
toy data files taint outputs regardless of the stage.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.control.gates import (
    coherence_limited_infidelity,
    cz_duration_from_ising,
    selective_pulse_duration,
)
from alphaqchip.control.pulses import pi_pulse_duration
from alphaqchip.core.constants import FREE_ELECTRON_G
from alphaqchip.core.enums import (
    ArchitectureFamily,
    CouplingMechanism,
    DegreeOfFreedom,
    InitializationMechanism,
    OperationKind,
    QECCodeFamily,
)
from alphaqchip.core.models import Component, Coupling, Operation
from alphaqchip.cost.device_cost import carnot_input_power, select_cooling_class
from alphaqchip.cost.manufacturing import (
    cells_to_fabricate,
    compound_yield,
    gaussian_placement_yield,
    toy_complexity_score,
)
from alphaqchip.device.coupling import dipolar_coupling_ee, dipolar_coupling_en
from alphaqchip.device.initialization import (
    compose_errors,
    thermal_init_error,
    thermal_polarization,
)
from alphaqchip.device.readout import repetitive_readout_error
from alphaqchip.evaluation.context import (
    DECLARATIONS_KEY,
    EvaluationContext,
    ProducerInfo,
    expand_operations,
)
from alphaqchip.evaluation.interfaces import MonteCarloEvaluator
from alphaqchip.evaluation.settings import ToyCostSettings, ToyPhysicsSettings, ToyScalingSettings
from alphaqchip.qec.logical_qubit import ToySurfaceCodeModel, rotated_surface_code_cells
from alphaqchip.qec.noise_model import effective_error_rate
from alphaqchip.spin.coherence import (
    COHERENCE_METRICS,
    effective_t2,
    enforce_t2_bound,
    hyperfine_telegraph_rate,
    t1_orbach,
    t1_power_law,
)
from alphaqchip.spin.hamiltonian import MU_B_OVER_H
from alphaqchip.spin.noise import idle_process_infidelity, pauli_twirled_idle

FloatArray = npt.NDArray[np.float64]


def _ckey(component_id: str, name: str) -> str:
    return f"comp.{component_id}.{name}"


def _okey(op_name: str, name: str) -> str:
    return f"op.{op_name}.{name}"


def _in(component: Component, path: str) -> str:
    return f"components[{component.id}].{path}"


def _nan(ctx: EvaluationContext) -> FloatArray:
    return np.full(ctx.n_samples, np.nan)


# =============================================================== prefilter
class ToyPrefilterStage(MonteCarloEvaluator):
    """Cheap feasibility bookkeeping: thermal stages, readout capability, maturity, consistency.

    Exact bookkeeping on declared data (not a toy model), so ``is_toy`` is False.
    """

    name = "toy.prefilter"
    is_toy = False
    provides = frozenset({"prefilter"})

    def run(self, ctx: EvaluationContext) -> None:
        cand, prod = ctx.candidate, self.producer()
        scenario = ctx.sample("conditions.temperature", cand.conditions.temperature, "K")
        stage_arrays, sources, excess, excess_src = [], [], [], []
        for comp in cand.components:
            if comp.thermal_stage is not None:
                key = _in(comp, "thermal_stage")
                stage_t, src = ctx.sample(key, comp.thermal_stage, "K"), [key]
            else:
                stage_t, src = scenario, ["conditions.temperature"]
            ctx.put(_ckey(comp.id, "stage_temperature"), stage_t, "K", sources=src, producer=prod)
            stage_arrays.append(stage_t)
            sources += src
            if comp.max_operating_temperature is not None:
                key = _in(comp, "max_operating_temperature")
                excess.append(stage_t - ctx.sample(key, comp.max_operating_temperature, "K"))
                excess_src += [*src, key]
        ctx.put(
            "thermal.coldest_stage_temperature",
            np.min(np.vstack(stage_arrays), axis=0),
            "K",
            sources=sources,
            producer=prod,
        )
        if excess:
            ctx.put(
                "thermal.max_temperature_excess",
                np.max(np.vstack(excess), axis=0),
                "K",
                sources=excess_src,
                producer=prod,
            )
        else:
            ctx.flag("no component declares max_operating_temperature; operating range not checked")
            ctx.put(
                "thermal.max_temperature_excess",
                0.0,
                "K",
                sources=[DECLARATIONS_KEY],
                producer=prod,
            )

        measurement = [cand.operation(n) for n in expand_operations(cand, cand.cell.measurement)]
        readouts = [op for op in measurement if op.kind is OperationKind.READOUT]
        if not readouts:
            ctx.flag("cell measurement sequence contains no readout operation")
        single_shot = bool(readouts) and all(bool(op.single_shot) for op in readouts)
        qnd = bool(readouts) and all(bool(op.qnd) for op in readouts)
        ctx.put(
            "cell.readout_single_shot",
            float(single_shot),
            "",
            sources=[DECLARATIONS_KEY],
            producer=prod,
        )
        ctx.put("cell.readout_qnd", float(qnd), "", sources=[DECLARATIONS_KEY], producer=prod)

        cell_ops = expand_operations(cand, sorted(cand.cell.operation_names()))
        ranks = [cand.operation(n).demonstration.rank for n in cell_ops]
        if cand.manufacturing.deterministic_placement is not None:
            ranks.append(cand.manufacturing.deterministic_placement.rank)
        ctx.put(
            "cell.min_demonstration_rank",
            float(min(ranks)),
            "",
            sources=[DECLARATIONS_KEY],
            producer=prod,
        )

        ratios, ratio_src = [0.0], [DECLARATIONS_KEY]
        for comp in cand.components:
            coh = comp.coherence
            # intrinsic T2 values exclude T1 relaxation: the spin stage adds it
            if coh is None or coh.T1 is None or coh.T2_intrinsic:
                continue
            t1_key = _in(comp, "coherence.T1")
            ctx.sample(t1_key, coh.T1, "s")
            for attr in ("T2_star", "T2_hahn", "T2_DD"):
                t2 = getattr(coh, attr)
                if t2 is not None:
                    t2_key = _in(comp, f"coherence.{attr}")
                    ctx.sample(t2_key, t2, "s")
                    ratios.append(t2.magnitude("s") / (2.0 * coh.T1.magnitude("s")))
                    ratio_src += [t1_key, t2_key]
        ctx.put("consistency.max_T2_over_2T1", max(ratios), "", sources=ratio_src, producer=prod)

        cell_platforms = cand.cell_platforms()
        ctx.put(
            "architecture.platform_count",
            float(len(cell_platforms)),
            "",
            sources=[DECLARATIONS_KEY],
            producer=prod,
            notes="platforms sharing the cell's quantum functions: " + ", ".join(cell_platforms),
        )
        ctx.put(
            "architecture.fabricated_parts",
            float(1 + len(cand.parts)),
            "",
            sources=[DECLARATIONS_KEY],
            producer=prod,
            notes="independently fabricated parts per cell",
        )


# ============================================================ spin physics
class ToySpinPhysicsStage(MonteCarloEvaluator):
    """Zeeman frequencies, thermal polarisation and coherence at operating conditions.

    Outputs computed with exact relations only (Zeeman, Boltzmann polarisation, the
    Orbach law with a measured gap, the telegraph model, T2 <= 2 T1) are not tainted
    by the stage; outputs that used a TOY rule (power-law T1 extrapolation, uncertainty
    inflation, a bath scaling without a computed exponent, Zeeman approximation of a
    large ZFS) are. Inputs carry their own provenance either way.
    """

    name = "toy.spin_physics"
    requires = frozenset({"prefilter"})
    provides = frozenset({"spin_physics"})

    def __init__(self, settings: ToyPhysicsSettings) -> None:
        self.settings = settings

    def exact(self) -> ProducerInfo:
        """Producer for outputs computed with exact relations only."""
        return self.exact_producer()

    def _producer(self, toy: bool) -> ProducerInfo:
        return self.producer() if toy else self.exact()

    def run(self, ctx: EvaluationContext) -> None:
        field = ctx.sample(
            "conditions.magnetic_field", ctx.candidate.conditions.magnetic_field, "T"
        )
        if self.settings.electron_telegraph_dephasing:
            # electron spins can dephase each other: every T1 first, then every T2
            for comp in ctx.candidate.components:
                if comp.spin is not None:
                    self._zeeman(ctx, comp, field)
            states = {
                comp.id: self._coherence_t1(ctx, comp)
                for comp in ctx.candidate.components
                if comp.coherence is not None
            }
            for comp in ctx.candidate.components:
                if comp.id in states:
                    self._coherence_t2(ctx, comp, states[comp.id])
            return
        deferred = []  # nuclei whose hyperfine partner's T1 is not known yet
        for comp in ctx.candidate.components:
            if comp.spin is not None:
                self._zeeman(ctx, comp, field)
            if comp.coherence is None:
                continue
            partners = self._hyperfine_partners(ctx, comp)
            if any(not ctx.has(_ckey(electron, "T1")) for _, electron in partners):
                deferred.append(comp)
            else:
                self._coherence(ctx, comp)
        for comp in deferred:
            self._coherence(ctx, comp)

    def _hyperfine_partners(
        self, ctx: EvaluationContext, comp: Component
    ) -> list[tuple[Coupling, str]]:
        """Electron spins whose flips dephase ``comp``: hyperfine-coupled electrons of a
        nuclear spin and, with ``electron_telegraph_dephasing``, electrons coupled to an
        electron spin inside the cell with a given strength."""
        cand = ctx.candidate
        if comp.dof is DegreeOfFreedom.ELECTRON_SPIN and self.settings.electron_telegraph_dephasing:
            found = []
            for coup in cand.couplings:
                if (
                    coup.intercell
                    or coup.strength is None
                    or comp.id not in (coup.source, coup.target)
                ):
                    continue
                other = coup.target if coup.source == comp.id else coup.source
                partner = cand.component(other)
                if partner.dof is DegreeOfFreedom.ELECTRON_SPIN and partner.coherence is not None:
                    found.append((coup, other))
            return found
        if (
            not self.settings.hyperfine_telegraph_dephasing
            or comp.dof is not DegreeOfFreedom.NUCLEAR_SPIN
        ):
            return []
        partners = []
        for coup in cand.couplings:
            if coup.mechanism is not CouplingMechanism.HYPERFINE:
                continue
            if comp.id not in (coup.source, coup.target):
                continue
            other = coup.target if coup.source == comp.id else coup.source
            if cand.component(other).dof is DegreeOfFreedom.ELECTRON_SPIN:
                partners.append((coup, other))
        return partners

    def _telegraph_rate(
        self, ctx: EvaluationContext, comp: Component
    ) -> tuple[FloatArray, list[str]]:
        """Dephasing rate (1/s) of a nucleus from electron flips (``hyperfine_telegraph_rate``)."""
        rate, src = np.zeros(ctx.n_samples), []
        for coup, electron in self._hyperfine_partners(ctx, comp):
            if coup.strength is None:
                ctx.flag(
                    f"{comp.id}: hyperfine coupling {coup.id} has no strength; electron-T1 "
                    "dephasing not included"
                )
                continue
            a_key, t1_key = f"couplings[{coup.id}].strength", _ckey(electron, "T1")
            hyperfine = ctx.sample(a_key, coup.strength, "Hz")
            rate = rate + hyperfine_telegraph_rate(hyperfine, ctx.get(t1_key, "s"))
            src += [a_key, t1_key]
        if src and np.all(rate > 0):
            is_electron = comp.dof is DegreeOfFreedom.ELECTRON_SPIN
            ctx.put(
                _ckey(comp.id, "T2_partner_flip_limit" if is_electron else "T2_hyperfine_limit"),
                1.0 / rate,
                "s",
                sources=src,
                producer=self.exact(),
                notes="Kubo-Anderson telegraph model: electron flips at 1/(2 T1) shift the "
                + ("electron" if is_electron else "nuclear")
                + " frequency by +-pi times the coupling",
            )
            ctx.flag(
                f"{comp.id}: T2 includes dephasing by electron spin flips through the hyperfine "
                "coupling (telegraph model)"
            )
        return rate, src

    def _g_factor(self, ctx: EvaluationContext, comp: Component) -> tuple[FloatArray, list[str]]:
        spin = comp.spin
        assert spin is not None
        if spin.g_iso is not None:
            key = _in(comp, "spin.g_iso")
            return ctx.sample(key, spin.g_iso, ""), [key]
        if spin.g_tensor is not None:
            keys = [_in(comp, f"spin.g_tensor[{i}]") for i in range(3)]
            values = [
                ctx.sample(k, v, "")
                for k, v in zip(keys, spin.g_tensor.principal_values, strict=True)
            ]
            return np.mean(values, axis=0), keys
        ctx.flag(f"{comp.id}: no g-factor given; free-electron g used")
        return np.full(ctx.n_samples, FREE_ELECTRON_G), [DECLARATIONS_KEY]

    def _zeeman(self, ctx: EvaluationContext, comp: Component, field: FloatArray) -> None:
        spin, prod = comp.spin, self.exact()
        assert spin is not None
        if comp.dof is DegreeOfFreedom.NUCLEAR_SPIN or (
            spin.gyromagnetic_ratio is not None and spin.g_iso is None
        ):
            if spin.gyromagnetic_ratio is None:
                ctx.flag(f"{comp.id}: nuclear spin without gyromagnetic ratio")
                return
            key = _in(comp, "spin.gyromagnetic_ratio")
            larmor = np.abs(ctx.sample(key, spin.gyromagnetic_ratio, "Hz/T")) * field
            src = [key, "conditions.magnetic_field"]
        else:
            g, gsrc = self._g_factor(ctx, comp)
            larmor = g * MU_B_OVER_H * field
            src = [*gsrc, "conditions.magnetic_field"]
        ctx.put(_ckey(comp.id, "larmor_frequency"), larmor, "Hz", sources=src, producer=prod)
        if spin.clock_transition_frequency is not None:
            key = _in(comp, "spin.clock_transition_frequency")
            qubit_f, qsrc = ctx.sample(key, spin.clock_transition_frequency, "Hz"), [key]
        else:
            qubit_f, qsrc = larmor, src
            if spin.zfs_D is not None:
                d_hz = abs(spin.zfs_D.magnitude("Hz"))
                if d_hz > self.settings.zfs_warning_ratio * float(np.median(larmor)):
                    ctx.flag(
                        f"{comp.id}: qubit frequency approximated by Zeeman splitting; ZFS ignored"
                    )
                    prod = self.producer()  # TOY approximation
        ctx.put(_ckey(comp.id, "qubit_frequency"), qubit_f, "Hz", sources=qsrc, producer=prod)
        stage_key = _ckey(comp.id, "stage_temperature")
        ctx.put(
            _ckey(comp.id, "thermal_polarization"),
            thermal_polarization(qubit_f, ctx.get(stage_key, "K")),
            "",
            sources=[_ckey(comp.id, "qubit_frequency"), stage_key],
            producer=prod,
        )

    def _coherence(self, ctx: EvaluationContext, comp: Component) -> None:
        self._coherence_t2(ctx, comp, self._coherence_t1(ctx, comp))

    def _coherence_t1(self, ctx: EvaluationContext, comp: Component) -> tuple[Any, ...]:
        """T1 at the operating temperature; returns what the T2 part needs."""
        coh, s = comp.coherence, self.settings
        toy_t1 = False
        assert coh is not None
        stage_key = _ckey(comp.id, "stage_temperature")
        t_stage = ctx.get(stage_key, "K")
        extra_src: list[str] = []
        t_ref = None
        if coh.reference_temperature is None:
            ctx.flag(
                f"{comp.id}: coherence has no reference temperature; "
                "assumed valid at the operating temperature"
            )
        else:
            ref_key = _in(comp, "coherence.reference_temperature")
            t_ref = ctx.sample(ref_key, coh.reference_temperature, "K")
            extra_src = [ref_key, stage_key]
        extrapolate = t_ref is not None and abs(
            float(np.median(t_stage)) - float(np.median(t_ref))
        ) > s.temperature_tolerance * float(np.median(t_ref))

        if coh.T1 is not None:
            t1_key = _in(comp, "coherence.T1")
            t1_ref = ctx.sample(t1_key, coh.T1, "s")
            t1_src = [t1_key]
        else:
            ctx.flag(f"{comp.id}: T1 missing; treated as infinite (optimistic)")
            t1_ref, t1_src = np.full(ctx.n_samples, np.inf), [DECLARATIONS_KEY]

        inflation = np.ones(ctx.n_samples)
        t1 = t1_ref
        if extrapolate and t_ref is not None:
            scaling = coh.temperature_scaling
            if scaling is not None and scaling.process == "orbach":
                assert scaling.orbach_gap is not None
                gap_key = _in(comp, "coherence.temperature_scaling.orbach_gap")
                gap = ctx.sample(gap_key, scaling.orbach_gap, "J")
                t1 = t1_orbach(t1_ref, t_ref, t_stage, gap)
                extra_src.append(gap_key)
                ctx.flag(f"{comp.id}: T1 extrapolated to operating temperature with the Orbach law")
            elif scaling is not None:
                assert scaling.T1_exponent is not None
                exp_key = _in(comp, "coherence.temperature_scaling.T1_exponent")
                exponent = ctx.sample(exp_key, scaling.T1_exponent, "")
                t1 = t1_power_law(t1_ref, t_ref, t_stage, exponent)
                extra_src.append(exp_key)
                toy_t1 = True
                ctx.flag(f"{comp.id}: T1 extrapolated to operating temperature with TOY power law")
            else:
                toy_t1 = True
                inflation = np.exp(
                    ctx.rng.normal(0.0, np.log(s.temperature_extrapolation_gsd), ctx.n_samples)
                )
                t1 = t1_ref * inflation
                ctx.flag(
                    f"{comp.id}: coherence data are for another temperature and no scaling "
                    f"model is given; uncertainty inflated x/{s.temperature_extrapolation_gsd:g}"
                )
        ctx.put(
            _ckey(comp.id, "T1"),
            t1,
            "s",
            sources=[*t1_src, *extra_src],
            producer=self._producer(toy_t1),
        )
        return t1, t1_ref, extrapolate, inflation, extra_src

    def _coherence_t2(
        self, ctx: EvaluationContext, comp: Component, state: tuple[Any, ...]
    ) -> None:
        """T2 values at the operating temperature from the T1 part's ``state``."""
        t1, t1_ref, extrapolate, inflation, extra_src = state
        coh, s = comp.coherence, self.settings
        toy_t2 = False
        assert coh is not None

        bath_factor, bath_src = np.ones(ctx.n_samples), []
        if coh.bath is not None:
            material = ctx.candidate.materials[coh.bath.material or comp.material]
            conc = material.isotope_fraction(coh.bath.element, coh.bath.mass_number)
            f_key = _in(comp, "coherence.bath.bath_limited_fraction")
            f_b = ctx.sample(f_key, coh.bath.bath_limited_fraction, "")
            bath_factor = (1.0 - f_b) + f_b * (
                conc / coh.bath.reference_fraction
            ) ** coh.bath.exponent
            toy_t2 = coh.bath.exponent_source is None
            # a computed exponent is documented by ``exponent_source``; a default one is
            # part of the (possibly toy) declarations
            bath_src = [f_key] if not toy_t2 else [f_key, DECLARATIONS_KEY]

        telegraph, telegraph_src = self._telegraph_rate(ctx, comp)
        t2_values: dict[str, FloatArray] = {}
        for attr, out_name in (("T2_star", "T2_star"), ("T2_hahn", "T2_hahn"), ("T2_DD", "T2_DD")):
            est = getattr(coh, attr)
            if est is None:
                continue
            key = _in(comp, f"coherence.{attr}")
            t2 = ctx.sample(key, est, "s") / bath_factor
            if extrapolate:
                scaling = coh.temperature_scaling
                if scaling is not None and scaling.T2_tracks_T1:
                    t2 = t2 * (t1 / t1_ref)
                elif scaling is None:
                    t2 = t2 * inflation
                    toy_t2 = True
            if telegraph_src:  # rates add; decoupling cannot refocus the electron flips
                t2 = 1.0 / (1.0 / t2 + telegraph)
            if coh.T2_intrinsic:  # relaxation adds to the intrinsic dephasing
                t2 = 1.0 / (1.0 / t2 + 0.5 / t1)
            t2, capped = enforce_t2_bound(t2, t1)
            if capped.any():
                ctx.flag(f"{comp.id}: {out_name} capped at 2*T1 in {capped.mean():.0%} of samples")
            t2_values[out_name] = t2
            ctx.put(
                _ckey(comp.id, out_name),
                t2,
                "s",
                sources=[key, _ckey(comp.id, "T1"), *bath_src, *extra_src, *telegraph_src],
                producer=self._producer(toy_t2),
            )
        if not t2_values:
            return
        t2_eff, used = effective_t2(
            s.coherence_policy,
            T2_star=t2_values.get("T2_star"),
            T2_hahn=t2_values.get("T2_hahn"),
            T2_dd=t2_values.get("T2_DD"),
        )
        name_map = {"T2_DD": "T2_DD", "T2_hahn": "T2_hahn", "T2_star": "T2_star"}
        ctx.put(
            _ckey(comp.id, "T2_eff"),
            t2_eff,
            "s",
            sources=[_ckey(comp.id, name_map[used])],
            producer=self.exact(),
        )
        ctx.diagnostics[f"{comp.id}.T2_eff_source"] = used


# =============================================================== couplings
class ToyCouplingStage(MonteCarloEvaluator):
    """Coupling constants from data or geometry (point-dipole), and heralded link rates."""

    name = "toy.couplings"
    is_toy = False  # closed-form physics; approximations are flagged
    requires = frozenset({"spin_physics"})
    provides = frozenset({"couplings"})

    def run(self, ctx: EvaluationContext) -> None:
        cand, prod = ctx.candidate, self.producer()
        for coup in cand.couplings:
            base = f"coupling.{coup.id}"
            ckey = f"couplings[{coup.id}]"
            if coup.mechanism is CouplingMechanism.OPTICAL:
                if coup.strength is not None:
                    rate, src = (
                        ctx.sample(f"{ckey}.strength", coup.strength, "Hz"),
                        [f"{ckey}.strength"],
                    )
                else:
                    assert coup.attempt_rate is not None
                    assert coup.success_probability is not None
                    rate = ctx.sample(f"{ckey}.attempt_rate", coup.attempt_rate, "Hz") * ctx.sample(
                        f"{ckey}.success_probability", coup.success_probability, ""
                    )
                    src = [f"{ckey}.attempt_rate", f"{ckey}.success_probability"]
                ctx.put(f"{base}.entanglement_rate", rate, "Hz", sources=src, producer=prod)
                if coup.link_fidelity is not None:
                    ctx.put(
                        f"{base}.link_fidelity",
                        ctx.sample(f"{ckey}.link_fidelity", coup.link_fidelity, ""),
                        "",
                        sources=[f"{ckey}.link_fidelity"],
                        producer=prod,
                    )
                continue
            if coup.strength is not None:
                value, src = (
                    ctx.sample(f"{ckey}.strength", coup.strength, "Hz"),
                    [f"{ckey}.strength"],
                )
            elif coup.tensor is not None:
                keys = [f"{ckey}.tensor[{i}]" for i in range(3)]
                value = np.mean(
                    [
                        ctx.sample(k, v, "Hz")
                        for k, v in zip(keys, coup.tensor.principal_values, strict=True)
                    ],
                    axis=0,
                )
                src = keys
            elif coup.mechanism is CouplingMechanism.MAGNETIC_DIPOLAR and coup.distance is not None:
                value, src = self._dipolar(ctx, coup.id)
            else:
                ctx.flag(f"coupling {coup.id}: no strength and no model for {coup.mechanism.value}")
                value, src = _nan(ctx), [DECLARATIONS_KEY]
            ctx.put(f"{base}.strength", value, "Hz", sources=src, producer=prod)

    def _dipolar(self, ctx: EvaluationContext, coupling_id: str) -> tuple[FloatArray, list[str]]:
        cand = ctx.candidate
        coup = cand.coupling(coupling_id)
        assert coup.distance is not None
        dist_key = f"couplings[{coup.id}].distance"
        r = ctx.sample(dist_key, coup.distance, "m")
        angle = 90.0 if coup.angle_to_field_deg is None else coup.angle_to_field_deg
        if coup.angle_to_field_deg is None:
            ctx.flag(f"coupling {coup.id}: angle to field not given; 90 deg assumed")
        ends = [cand.component(coup.source), cand.component(coup.target)]
        electrons = [c for c in ends if c.dof is DegreeOfFreedom.ELECTRON_SPIN]
        nuclei = [c for c in ends if c.dof is DegreeOfFreedom.NUCLEAR_SPIN]
        g_vals, src = [], [dist_key]
        for comp in electrons:
            spin = comp.spin
            if spin is not None and spin.g_iso is not None:
                key = _in(comp, "spin.g_iso")
                g_vals.append(ctx.sample(key, spin.g_iso, ""))
                src.append(key)
            else:
                g_vals.append(np.full(ctx.n_samples, FREE_ELECTRON_G))
        if len(electrons) == 2:
            ctx.flag(
                f"coupling {coup.id}: point-dipole approximation (spin density treated as a point)"
            )
            return dipolar_coupling_ee(r, g_vals[0], g_vals[1], angle), src
        if len(electrons) == 1 and len(nuclei) == 1 and nuclei[0].spin is not None:
            spin = nuclei[0].spin
            if spin.gyromagnetic_ratio is not None:
                key = _in(nuclei[0], "spin.gyromagnetic_ratio")
                gamma = ctx.sample(key, spin.gyromagnetic_ratio, "Hz/T")
                return dipolar_coupling_en(r, g_vals[0], gamma, angle), [*src, key]
        ctx.flag(f"coupling {coup.id}: dipolar model not available for these endpoints")
        return _nan(ctx), src


# =================================================================== gates
class ToyGateStage(MonteCarloEvaluator):
    """Durations and errors of every operation (explicit data win over derived values).

    Exact relations (pi-pulse and CZ durations, coherence-limited infidelity, Boltzmann
    initialisation, Poisson photon-counting readout, independent error composition)
    do not taint; the TOY rule is the duration factor of hyperfine-selective pulses
    (``hyperfine_selective_pulse_factor``), which taints that operation.
    """

    name = "toy.gates"
    requires = frozenset({"spin_physics", "couplings"})
    provides = frozenset({"gates"})

    def __init__(self, settings: ToyPhysicsSettings) -> None:
        self.settings = settings
        self._toy_rule = False

    def run(self, ctx: EvaluationContext) -> None:
        cand = ctx.candidate
        for name in expand_operations(cand, [op.name for op in cand.operations]):
            self._operation(ctx, cand.operation(name))

    def _coherence(
        self, ctx: EvaluationContext, component_id: str
    ) -> tuple[FloatArray, FloatArray, list[str]]:
        k1, k2 = _ckey(component_id, "T1"), _ckey(component_id, "T2_eff")
        t1 = ctx.get(k1) if ctx.has(k1) else np.full(ctx.n_samples, np.inf)
        if ctx.has(k2):
            return t1, ctx.get(k2), [k for k in (k1, k2) if ctx.has(k)]
        comp = ctx.candidate.component(component_id)
        if comp.dof in {
            DegreeOfFreedom.ELECTRON_SPIN,
            DegreeOfFreedom.NUCLEAR_SPIN,
            DegreeOfFreedom.SUPERCONDUCTING_CIRCUIT,
        }:
            ctx.flag(f"{component_id}: no coherence data; decoherence during operations ignored")
        return t1, np.full(ctx.n_samples, np.inf), [k for k in (k1,) if ctx.has(k)]

    def _explicit(
        self, ctx: EvaluationContext, op: Operation, attr: str, unit: str
    ) -> tuple[FloatArray, list[str]] | None:
        est = getattr(op, attr)
        if est is None:
            return None
        key = f"operations[{op.name}].{attr}"
        return ctx.sample(key, est, unit), [key]

    def _operation(self, ctx: EvaluationContext, op: Operation) -> None:
        self._toy_rule = False
        duration, d_src = self._duration(ctx, op)
        error, e_src = self._error(ctx, op, duration)
        prod = self.producer() if self._toy_rule else self.exact_producer()
        if op.source_operations:
            src_err = [ctx.get(_okey(n, "error")) for n in op.source_operations]
            src_dur = [ctx.get(_okey(n, "duration")) for n in op.source_operations]
            error = compose_errors([*src_err, error])
            duration = duration + np.sum(src_dur, axis=0)
            extra = [_okey(n, f) for n in op.source_operations for f in ("error", "duration")]
            e_src, d_src = e_src + extra, d_src + extra
        ctx.put(_okey(op.name, "duration"), duration, "s", sources=d_src, producer=prod)
        ctx.put(
            _okey(op.name, "error"),
            np.clip(error, 0.0, 1.0),
            "",
            sources=e_src + d_src,
            producer=prod,
        )
        for attr in ("leakage", "erasure_fraction"):
            sampled = self._explicit(ctx, op, attr, "")
            if sampled is not None:
                ctx.put(_okey(op.name, attr), sampled[0], "", sources=sampled[1], producer=prod)

    def _duration(self, ctx: EvaluationContext, op: Operation) -> tuple[FloatArray, list[str]]:
        explicit = self._explicit(ctx, op, "duration", "s")
        if explicit is not None:
            return explicit
        kind = op.kind
        if kind is OperationKind.GATE_1Q and op.rabi_frequency is not None:
            key = f"operations[{op.name}].rabi_frequency"
            return pi_pulse_duration(ctx.sample(key, op.rabi_frequency, "Hz")), [key]
        if kind is OperationKind.GATE_2Q and op.coupling is not None:
            jkey = f"coupling.{op.coupling}.strength"
            coup = ctx.candidate.coupling(op.coupling)
            if coup.mechanism is CouplingMechanism.HYPERFINE:
                factor = self.settings.hyperfine_selective_pulse_factor
                self._toy_rule = True  # TOY duration factor
                return selective_pulse_duration(ctx.get(jkey), factor), [jkey]
            return cz_duration_from_ising(ctx.get(jkey)), [jkey]
        if kind is OperationKind.HERALDED_ENTANGLEMENT and op.coupling is not None:
            rkey = f"coupling.{op.coupling}.entanglement_rate"
            return 1.0 / ctx.get(rkey), [rkey]
        if kind in {OperationKind.INITIALIZATION} and op.source_operations:
            return np.zeros(ctx.n_samples), [DECLARATIONS_KEY]
        if kind is OperationKind.READOUT and op.photon_counting is not None:
            pc = op.photon_counting
            key = f"operations[{op.name}].photon_counting.time_per_repetition"
            return pc.repetitions * ctx.sample(key, pc.time_per_repetition, "s"), [key]
        ctx.flag(f"{op.name}: duration unknown (no explicit value and no model)")
        return _nan(ctx), [DECLARATIONS_KEY]

    def _error(
        self, ctx: EvaluationContext, op: Operation, duration: FloatArray
    ) -> tuple[FloatArray, list[str]]:
        kind = op.kind
        if (
            kind is OperationKind.INITIALIZATION
            and op.initialization is InitializationMechanism.THERMAL
        ):
            if op.error is not None:
                ctx.flag(
                    f"{op.name}: explicit error ignored; thermal initialisation follows "
                    "Boltzmann statistics"
                )
            target = op.targets[0]
            fkey, tkey = _ckey(target, "qubit_frequency"), _ckey(target, "stage_temperature")
            if not ctx.has(fkey):
                ctx.flag(f"{op.name}: thermal initialisation of a component without spin frequency")
                return _nan(ctx), [DECLARATIONS_KEY]
            return thermal_init_error(ctx.get(fkey), ctx.get(tkey, "K")), [fkey, tkey]

        explicit = self._explicit(ctx, op, "error", "")
        if explicit is not None:
            return explicit
        control = self._explicit(ctx, op, "control_error", "")
        ctrl, ctrl_src = control if control is not None else (np.zeros(ctx.n_samples), [])

        if kind is OperationKind.READOUT and op.photon_counting is not None:
            pc = op.photon_counting
            kb = f"operations[{op.name}].photon_counting.mean_counts_bright"
            kd = f"operations[{op.name}].photon_counting.mean_counts_dark"
            err = repetitive_readout_error(
                ctx.sample(kb, pc.mean_counts_bright, ""),
                ctx.sample(kd, pc.mean_counts_dark, ""),
                pc.repetitions,
            )
            return compose_errors([err, ctrl]), [kb, kd, *ctrl_src]
        if kind in {OperationKind.GATE_1Q, OperationKind.GATE_2Q}:
            t1s, t2s, src = [], [], []
            for target in op.targets:
                t1, t2, csrc = self._coherence(ctx, target)
                t1s.append(t1)
                t2s.append(t2)
                src += csrc
            err = coherence_limited_infidelity(duration, t1s, t2s)
            crosstalk = self._explicit(ctx, op, "crosstalk", "")
            parts = [err, ctrl]
            if crosstalk is not None:
                parts.append(crosstalk[0])
                src += crosstalk[1]
            return compose_errors(parts), src + ctrl_src
        if kind is OperationKind.HERALDED_ENTANGLEMENT and op.coupling is not None:
            fkey = f"coupling.{op.coupling}.link_fidelity"
            link_err = 1.0 - ctx.get(fkey) if ctx.has(fkey) else _nan(ctx)
            if not ctx.has(fkey):
                ctx.flag(f"{op.name}: heralded link without fidelity")
            t1s, t2s, src = [], [], [fkey] if ctx.has(fkey) else []
            for target in op.targets:
                t1, t2, csrc = self._coherence(ctx, target)
                t1s.append(t1)
                t2s.append(t2)
                src += csrc
            waiting = coherence_limited_infidelity(duration, t1s, t2s)
            return compose_errors([link_err, waiting, ctrl]), src + ctrl_src
        if kind is OperationKind.INITIALIZATION and op.source_operations:
            return ctrl, ctrl_src or [DECLARATIONS_KEY]
        ctx.flag(f"{op.name}: error unknown (no explicit value and no model)")
        return _nan(ctx), [DECLARATIONS_KEY]


# ============================================================== cell noise
#: How a strict evaluation labels the cell-noise composition (see ToyPhysicsSettings.strict).
MODEL_ASSUMPTION = (
    "model assumption: errors along a cell sequence are independent, "
    "p = 1 - prod(1 - p_i); durations add; QEC round = reset + 2 x 1q + 4 x 2q + measurement"
)


#: Neighbour flips (ToyPhysicsSettings.neighbour_flip_dephasing): each identical spin in
#: another cell of a square lattice (pitch a, field along the normal) flips during a round
#: with probability q = 1 - exp(-t_round / 2 T1); a flip at a uniform random time shifts
#: the data spin by J(r) = J_nn (a / r)^3 for the rest of the round. Error per round:
#: q * sum_r <sin^2(pi J(r) t_round u / 2)>_u, counted as independent dephasing (the
#: correlated part - one flip, many dephased neighbours - is not in the circuit model).
NEIGHBOUR_FLIPS = (
    "model assumption: dephasing by random flips (rate 1/2T1) of the identical spins of "
    "neighbouring cells and of the partner spins below them, square-lattice dipolar sums, "
    "counted as independent per-qubit errors"
)
NEIGHBOUR_SHELLS = 6


def _compose_z(split: list[FloatArray], f: FloatArray) -> list[FloatArray]:
    """Pauli probabilities (x, y, z) after an extra Z error with probability ``f``."""
    px, py, pz = split
    pi = 1.0 - px - py - pz
    return [px * (1 - f) + py * f, py * (1 - f) + px * f, pz * (1 - f) + pi * f]


class ToyCellNoiseStage(MonteCarloEvaluator):
    """Compose cell sequences into a per-round circuit noise model (TOY composition rule)."""

    name = "toy.cell_noise"
    requires = frozenset({"gates"})
    provides = frozenset({"circuit_noise"})

    def __init__(self, settings: ToyPhysicsSettings) -> None:
        self.settings = settings

    def _sequence(
        self, ctx: EvaluationContext, names: Sequence[str]
    ) -> tuple[FloatArray, FloatArray, list[str]]:
        errors = [ctx.get(_okey(n, "error")) for n in names]
        durations = [ctx.get(_okey(n, "duration")) for n in names]
        src = [_okey(n, f) for n in names for f in ("error", "duration")]
        return compose_errors(errors), np.sum(durations, axis=0), src

    def run(self, ctx: EvaluationContext) -> None:
        cand, prod, cell = ctx.candidate, self.producer(), ctx.candidate.cell
        # strict mode: the composition below is a stated model assumption, not a TOY rule
        model = self.exact_producer() if self.settings.strict else prod
        note = MODEL_ASSUMPTION if self.settings.strict else None
        prims = {
            "1q": cell.single_qubit_gate,
            "2q": cell.two_qubit_gate,
            "meas": cell.measurement,
            "reset": cell.reset,
        }
        p, t = {}, {}
        for label, names in prims.items():
            p[label], t[label], src = self._sequence(ctx, names)
            ctx.put(f"noise.p_{label}", p[label], "", sources=src, producer=model, notes=note)
            ctx.put(f"noise.t_{label}", t[label], "s", sources=src, producer=model, notes=note)
        t_round = t["reset"] + 2.0 * t["1q"] + 4.0 * t["2q"] + t["meas"]
        ctx.put(
            "noise.t_round",
            t_round,
            "s",
            sources=[f"noise.t_{k}" for k in prims],
            producer=model,
            notes=note,
        )

        data = cell.data_component
        k1, k2 = _ckey(data, "T1"), _ckey(data, "T2_eff")
        split: list[FloatArray] | None = None  # Pauli split (x, y, z) of the idle error
        if ctx.has(k2):
            t1 = ctx.get(k1) if ctx.has(k1) else np.full(ctx.n_samples, np.inf)
            p_idle = idle_process_infidelity(t_round, t1, ctx.get(k2))
            split = list(pauli_twirled_idle(t_round, t1, ctx.get(k2)))
            idle_src = ["noise.t_round", k2, *([k1] if ctx.has(k1) else [])]
        elif cand.error_budget.idle_error_per_round is not None:
            key = "error_budget.idle_error_per_round"
            p_idle, idle_src = ctx.sample(key, cand.error_budget.idle_error_per_round, ""), [key]
        else:
            ctx.flag(
                f"data component {data}: no idle-error model; idle error set to zero (optimistic)"
            )
            p_idle, idle_src = np.zeros(ctx.n_samples), [DECLARATIONS_KEY]
        if self.settings.neighbour_flip_dephasing:
            for key, (p_flip, flip_src) in (
                ("noise.p_idle_neighbour_flips", self._neighbour_flips(ctx, t_round)),
                ("noise.p_idle_partner_flips", self._partner_flips(ctx, t_round)),
            ):
                if not flip_src:
                    continue
                p_idle = compose_errors([p_idle, p_flip])
                idle_src = [*idle_src, *flip_src]
                if split is not None:
                    split = _compose_z(split, p_flip)
                ctx.put(
                    key,
                    p_flip,
                    "",
                    sources=flip_src,
                    producer=self.exact_producer(),
                    notes=NEIGHBOUR_FLIPS,
                )
        ctx.put("noise.p_idle", p_idle, "", sources=idle_src, producer=model, notes=note)
        if split is not None:
            total = split[0] + split[1] + split[2]
            safe = np.where(total > 0, total, 1.0)
            for axis, part in zip("xyz", split, strict=True):
                ctx.put(
                    f"noise.p_idle_{axis}",
                    np.where(total > 0, p_idle * part / safe, p_idle / 3.0),
                    "",
                    sources=idle_src,
                    producer=self.exact_producer(),
                    notes="Pauli split of the idle error (twirled T1/T2 damping; spin flips are Z)",
                )

        leak_keys = [
            _okey(n, "leakage") for n in cell.two_qubit_gate if ctx.has(_okey(n, "leakage"))
        ]
        p_leak = (
            compose_errors([ctx.get(k) for k in leak_keys])
            if leak_keys
            else np.zeros(ctx.n_samples)
        )
        if leak_keys and float(np.max(p_leak)) > 0:
            ctx.flag("leakage folded into depolarising noise (no leakage-reduction model)")
        ctx.put(
            "noise.p_leak",
            p_leak,
            "",
            sources=leak_keys or [DECLARATIONS_KEY],
            producer=model,
            notes=note,
        )

        weights_num, weights_den, er_src = np.zeros(ctx.n_samples), np.zeros(ctx.n_samples), []
        for n in cell.two_qubit_gate:
            err = ctx.get(_okey(n, "error"))
            weights_den = weights_den + err
            if ctx.has(_okey(n, "erasure_fraction")):
                weights_num = weights_num + err * ctx.get(_okey(n, "erasure_fraction"))
                er_src.append(_okey(n, "erasure_fraction"))
        erasure = np.where(
            weights_den > 0, weights_num / np.where(weights_den > 0, weights_den, 1.0), 0.0
        )
        ctx.put(
            "noise.erasure_fraction_2q",
            erasure,
            "",
            sources=er_src or [DECLARATIONS_KEY],
            producer=model,
            notes=note,
        )

        extras = {}
        for attr in ("crosstalk", "correlated_error"):
            est = getattr(cand.error_budget, attr)
            key = f"error_budget.{attr}"
            if est is None:
                extras[attr] = (np.zeros(ctx.n_samples), [DECLARATIONS_KEY])
            else:
                extras[attr] = (ctx.sample(key, est, ""), [key])
        ctx.put(
            "noise.p_crosstalk",
            extras["crosstalk"][0],
            "",
            sources=extras["crosstalk"][1],
            producer=model,
            notes=note,
        )
        ctx.put(
            "noise.p_correlated",
            extras["correlated_error"][0],
            "",
            sources=extras["correlated_error"][1],
            producer=model,
            notes=note,
        )

        p2_total = compose_errors([p["2q"], extras["crosstalk"][0]])
        p_eff = effective_error_rate(
            p_1q=p["1q"],
            p_2q=p2_total,
            p_meas=p["meas"],
            p_reset=p["reset"],
            p_idle=p_idle,
            p_leak=p_leak,
            p_correlated=extras["correlated_error"][0],
            erasure_fraction_2q=erasure,
            weights=self.settings.qec.weights,
        )
        ctx.put(
            "noise.p_eff",
            p_eff,
            "",
            sources=[
                "noise.p_1q",
                "noise.p_2q",
                "noise.p_meas",
                "noise.p_reset",
                "noise.p_idle",
                "noise.p_leak",
                "noise.p_crosstalk",
                "noise.p_correlated",
                "noise.erasure_fraction_2q",
            ],
            producer=prod,
            notes="TOY weighted collapse of the circuit noise model",
        )
        w = self.settings.qec.weights
        p2_weighted = p2_total * ((1.0 - erasure) + w.erasure_weight * erasure)
        contributions = {
            "1q": (w.w_1q * p["1q"], "noise.p_1q"),
            "2q": (w.w_2q * p2_weighted, "noise.p_2q"),
            "meas": (w.w_meas * p["meas"], "noise.p_meas"),
            "reset": (w.w_reset * p["reset"], "noise.p_reset"),
            "idle": (w.w_idle * p_idle, "noise.p_idle"),
            "leak": (w.w_leak * p_leak, "noise.p_leak"),
            "correlated": (w.w_correlated * extras["correlated_error"][0], "noise.p_correlated"),
        }
        for label, (value, key) in contributions.items():
            ctx.put(
                f"noise.contribution.{label}",
                value,
                "",
                sources=[key],
                producer=prod,
                notes="weighted contribution to the toy p_eff (bottleneck diagnosis)",
            )
        if (
            cand.family is ArchitectureFamily.PHOTONIC
            or cand.qec.code is not QECCodeFamily.ROTATED_SURFACE
        ):
            ctx.flag(
                "QEC model mismatch: surface-code circuit-noise mapping applied to an architecture "
                "that would use a different code family (e.g. fusion-based); treat logical numbers "
                "as placeholders"
            )
        if np.isnan(p_eff).any():
            ctx.flag("effective error rate undefined in some samples (missing operation data)")
        self._metrics(ctx)

    def _neighbour_flips(
        self, ctx: EvaluationContext, t_round: FloatArray
    ) -> tuple[FloatArray, list[str]]:
        """Per-round dephasing of the data spin by random flips of the identical spins in
        the other cells (see NEIGHBOUR_FLIPS). Needs the data spin's intercell dipolar
        coupling to its own kind (nearest-neighbour strength) and its T1."""
        cand = ctx.candidate
        data = cand.cell.data_component
        if cand.component(data).dof is not DegreeOfFreedom.ELECTRON_SPIN:
            return np.zeros(ctx.n_samples), []
        links = [
            c
            for c in cand.couplings
            if c.intercell
            and c.source == data
            and c.target == data
            and c.mechanism is CouplingMechanism.MAGNETIC_DIPOLAR
        ]
        jkey, t1key = (f"coupling.{links[0].id}.strength", _ckey(data, "T1")) if links else ("", "")
        if not links or not ctx.has(jkey) or not ctx.has(t1key):
            return np.zeros(ctx.n_samples), []
        j = np.abs(ctx.get(jkey, "Hz"))
        flip = 1.0 - np.exp(-t_round / (2.0 * ctx.get(t1key, "s")))
        total = np.zeros(ctx.n_samples)
        for m in range(-NEIGHBOUR_SHELLS, NEIGHBOUR_SHELLS + 1):
            for n in range(-NEIGHBOUR_SHELLS, NEIGHBOUR_SHELLS + 1):
                if m == 0 and n == 0:
                    continue
                x = np.pi * j * t_round / (m * m + n * n) ** 1.5
                total = total + 0.5 * (1.0 - np.sinc(x / np.pi))  # <sin^2(x u / 2)> over u
        p = np.clip(flip * total, 0.0, 0.5)
        ctx.flag(
            f"data component {data}: idle error includes dephasing by spin flips in neighbouring "
            "cells (telegraph, square-lattice sum)"
        )
        return p, [jkey, t1key, "noise.t_round"]

    def _partner_flips(
        self, ctx: EvaluationContext, t_round: FloatArray
    ) -> tuple[FloatArray, list[str]]:
        """Per-round dephasing of the data spin by random flips (rate 1/2T1) of the partner
        spins of the other cells. Each partner sits on the field line below its own spin, at
        distance r (coupling J to it): its coupling to the data spin of the cell (m, n) of a
        square lattice of pitch a is J (r^3 / 2) |1 - 3 r^2/d^2| / d^3 with
        d^2 = (m^2 + n^2) a^2 + r^2. Same per-flip error as the neighbour flips."""
        cand = ctx.candidate
        data = cand.cell.data_component
        if cand.component(data).dof is not DegreeOfFreedom.ELECTRON_SPIN:
            return np.zeros(ctx.n_samples), []
        pitch = next(
            (
                c.distance.magnitude("nm")
                for c in cand.couplings
                if c.intercell and c.source == data and c.target == data and c.distance
            ),
            None,
        )
        if pitch is None:
            return np.zeros(ctx.n_samples), []
        total, src = np.zeros(ctx.n_samples), []
        for c in cand.couplings:
            if (
                c.intercell
                or c.mechanism is not CouplingMechanism.MAGNETIC_DIPOLAR
                or c.distance is None
                or c.angle_to_field_deg != 0.0
                or data not in (c.source, c.target)
            ):
                continue
            other = c.target if c.source == data else c.source
            jkey, t1key = f"coupling.{c.id}.strength", _ckey(other, "T1")
            if (
                other == data
                or cand.component(other).dof is not DegreeOfFreedom.ELECTRON_SPIN
                or not ctx.has(jkey)
                or not ctx.has(t1key)
            ):
                continue
            j = np.abs(ctx.get(jkey, "Hz"))
            r = c.distance.magnitude("nm")
            flip = 1.0 - np.exp(-t_round / (2.0 * ctx.get(t1key, "s")))
            lattice = np.zeros(ctx.n_samples)
            for m in range(-NEIGHBOUR_SHELLS, NEIGHBOUR_SHELLS + 1):
                for n in range(-NEIGHBOUR_SHELLS, NEIGHBOUR_SHELLS + 1):
                    if m == 0 and n == 0:
                        continue
                    d2 = (m * m + n * n) * pitch**2 + r**2
                    j_x = j * (r**3 / 2.0) * abs(1.0 - 3.0 * r**2 / d2) / d2**1.5
                    x = np.pi * j_x * t_round
                    lattice = lattice + 0.5 * (1.0 - np.sinc(x / np.pi))
            total = compose_errors([total, flip * lattice])
            src += [jkey, t1key]
        if not src:
            return np.zeros(ctx.n_samples), []
        ctx.flag(
            f"data component {data}: idle error includes dephasing by flips of the partner "
            "spins of neighbouring cells (telegraph, square-lattice sum)"
        )
        return np.clip(total, 0.0, 0.5), [*src, "noise.t_round"]

    def _metrics(self, ctx: EvaluationContext) -> None:
        cell, prod = ctx.candidate.cell, self.producer()
        anc = cell.ancilla_component or cell.data_component
        values: dict[str, tuple[str, FloatArray]] = {}
        for label, key in (
            ("T2_eff_data", _ckey(cell.data_component, "T2_eff")),
            ("T2_eff_ancilla", _ckey(anc, "T2_eff")),
            ("t_1q", "noise.t_1q"),
            ("t_2q", "noise.t_2q"),
            ("t_round", "noise.t_round"),
        ):
            if ctx.has(key):
                values[label] = (key, ctx.get(key))
        for name in cell.two_qubit_gate:
            op = ctx.candidate.operation(name)
            jkey = f"coupling.{op.coupling}.strength"
            if op.kind is OperationKind.GATE_2Q and ctx.has(jkey):
                values["J_2q"] = (jkey, ctx.get(jkey))
                break
        for metric_name in self.settings.metrics:
            metric = COHERENCE_METRICS[metric_name]
            if not all(i in values for i in metric.inputs):
                continue
            result = metric.function({i: values[i][1] for i in metric.inputs})
            ctx.put(
                f"metric.{metric_name}",
                result,
                "",
                sources=[values[i][0] for i in metric.inputs],
                producer=prod,
                notes=f"diagnostic: {metric.formula}",
            )


# ============================================================ surface code
class ToySurfaceCodeStage(MonteCarloEvaluator):
    name = "toy.surface_code"
    requires = frozenset({"circuit_noise"})
    provides = frozenset({"qec"})

    def __init__(self, settings: ToyPhysicsSettings) -> None:
        self.settings = settings
        q = settings.qec
        self.model = ToySurfaceCodeModel(
            threshold=q.threshold, prefactor=q.prefactor, max_logical_error=q.max_logical_error
        )

    def law(self, ctx: EvaluationContext) -> tuple[ToySurfaceCodeModel, list[str], str]:
        """The circuit-level law calibrated for this design if available, else the toy law."""
        q = self.settings.qec
        if ctx.has("qec.circuit.threshold") and ctx.has("qec.circuit.prefactor"):
            threshold = float(np.median(ctx.get("qec.circuit.threshold")))
            prefactor = float(np.median(ctx.get("qec.circuit.prefactor")))
            model = ToySurfaceCodeModel(
                threshold=min(threshold, 0.999),
                prefactor=prefactor,
                max_logical_error=q.max_logical_error,
            )
            note = (
                f"circuit-level law p_L = {prefactor:.3g} (p_eff/{threshold:.3g})^((d+1)/2), "
                "calibrated with Stim + PyMatching for this design's noise mix"
            )
            return model, ["qec.circuit.threshold", "qec.circuit.prefactor"], note
        return self.model, [], f"heuristic p_L = {q.prefactor} (p_eff/{q.threshold})^((d+1)/2)"

    def run(self, ctx: EvaluationContext) -> None:
        cand, prod, q = ctx.candidate, self.producer(), self.settings.qec
        p_eff, t_round = ctx.get("noise.p_eff"), ctx.get("noise.t_round", "s")
        d = cand.qec.distance
        model, law_src, law_note = self.law(ctx)
        p_l = model.logical_error_per_round(p_eff, d)
        src = ["noise.p_eff", DECLARATIONS_KEY, *law_src]
        ctx.put("qec.code_distance", float(d), "", sources=[DECLARATIONS_KEY], producer=prod)
        ctx.put(
            "qec.cells_per_logical_qubit",
            float(rotated_surface_code_cells(d)),
            "",
            sources=[DECLARATIONS_KEY],
            producer=prod,
        )
        ctx.put(
            "qec.logical_error_per_round",
            p_l,
            "",
            sources=src,
            producer=prod,
            notes=law_note,
        )
        ctx.put(
            "qec.logical_error_per_second",
            p_l / t_round,
            "Hz",
            sources=["qec.logical_error_per_round", "noise.t_round"],
            producer=prod,
        )
        ctx.put(
            "qec.logical_cycle_time", d * t_round, "s", sources=["noise.t_round"], producer=prod
        )
        ctx.put(
            "qec.p_eff_over_threshold",
            p_eff / model.threshold,
            "",
            sources=["noise.p_eff", *law_src],
            producer=prod,
        )
        below = float(np.mean(p_eff < model.threshold))
        ctx.put(
            "qec.below_threshold_probability",
            below,
            "",
            sources=["noise.p_eff", *law_src],
            producer=prod,
        )

        stat = {"median": 50.0, "p84": 84.0, "p97.5": 97.5}[q.target_statistic]
        finite = p_eff[np.isfinite(p_eff)]
        p_stat = float(np.percentile(finite, stat)) if finite.size else float("nan")
        d_req = model.required_distance(p_stat, q.target_logical_error_per_round, q.d_max)
        if d_req is None:
            ctx.flag(
                f"target logical error {q.target_logical_error_per_round:g}/round unreachable for "
                f"d <= {q.d_max} at the {q.target_statistic} effective error rate"
            )
            ctx.put("qec.required_distance", np.nan, "", sources=src, producer=prod)
            ctx.put("qec.cells_at_required_distance", np.nan, "", sources=src, producer=prod)
        else:
            ctx.put("qec.required_distance", float(d_req), "", sources=src, producer=prod)
            ctx.put(
                "qec.cells_at_required_distance",
                float(rotated_surface_code_cells(d_req)),
                "",
                sources=src,
                producer=prod,
            )
        if below < 1.0:
            ctx.flag(f"effective error rate above threshold in {1.0 - below:.0%} of samples")


# ===================================================================== cost
class ToyCostStage(MonteCarloEvaluator):
    """TOY roll-up of cost, power, area and manufacturing complexity per logical qubit."""

    name = "toy.cost"
    requires = frozenset({"qec", "prefilter"})
    provides = frozenset({"cost"})

    def __init__(self, settings: ToyCostSettings) -> None:
        self.settings = settings

    def _input(
        self, ctx: EvaluationContext, path: str, est: object, unit: str, what: str
    ) -> tuple[FloatArray, list[str]]:
        from alphaqchip.core.estimate import Estimate

        if isinstance(est, Estimate):
            return ctx.sample(path, est, unit), [path]
        if self.settings.missing_input_policy == "zero":
            ctx.flag(f"cost input '{what}' missing; treated as zero (optimistic)")
            return np.zeros(ctx.n_samples), [DECLARATIONS_KEY]
        ctx.flag(f"cost input '{what}' missing; cost marked undefined")
        return _nan(ctx), [DECLARATIONS_KEY]

    def _summed(self, ctx: EvaluationContext, attr: str, unit: str) -> tuple[FloatArray, list[str]]:
        """Top-level cost input (missing-input policy applies) plus what each part declares."""
        cand = ctx.candidate
        est = getattr(cand.cost_inputs, attr)
        total, src = self._input(ctx, f"cost_inputs.{attr}", est, unit, attr)
        for part in cand.parts:
            part_est = getattr(part.cost_inputs, attr)
            if part_est is not None:
                path = f"parts[{part.name}].cost_inputs.{attr}"
                total, src = total + ctx.sample(path, part_est, unit), [*src, path]
        return total, src

    def run(self, ctx: EvaluationContext) -> None:
        cand, prod, s = ctx.candidate, self.producer(), self.settings
        ci, mf = cand.cost_inputs, cand.manufacturing
        cells_key = (
            "qec.cells_per_logical_qubit"
            if s.distance_source == "fixed"
            else "qec.cells_at_required_distance"
        )
        n_cells = ctx.get(cells_key)

        yields, y_src = [], []
        placed: list[FloatArray] = []
        p_src: list[str] = []
        pitch_est = cand.integration.cell_pitch
        blocks = [("manufacturing", mf)]  # every part of the cell must succeed
        blocks += [(f"parts[{p.name}].manufacturing", p.manufacturing) for p in cand.parts]
        for prefix, block in blocks:
            use_model = block.placement_precision is not None and pitch_est is not None
            for attr in ("synthesis_yield", "placement_yield", "device_yield"):
                est = getattr(block, attr)
                if est is not None and not (attr == "placement_yield" and use_model):
                    yields.append(ctx.sample(f"{prefix}.{attr}", est, ""))
                    y_src.append(f"{prefix}.{attr}")
            if use_model:
                assert block.placement_precision is not None
                assert pitch_est is not None
                pitch = ctx.sample("integration.cell_pitch", pitch_est, "m")
                sigma = ctx.sample(f"{prefix}.placement_precision", block.placement_precision, "m")
                per_axis = gaussian_placement_yield(
                    pitch, sigma, block.placement_tolerance_fraction
                )
                placed.append(per_axis**2)
                p_src += ["integration.cell_pitch", f"{prefix}.placement_precision"]
                which = "" if prefix == "manufacturing" else f" of {prefix.split('.')[0]}"
                ctx.flag(
                    f"placement yield{which} from Gaussian placement-error model (tolerance "
                    f"{block.placement_tolerance_fraction:g} x pitch per axis)"
                )
        if placed:
            placement_yield = compound_yield(placed)
            yields.append(placement_yield)
            y_src += p_src
            ctx.put(
                "cost.placement_yield",
                placement_yield,
                "",
                sources=list(dict.fromkeys(p_src)),
                producer=prod,
                notes="Gaussian 2-D placement model"
                + (f", product over {len(placed)} placed parts" if len(placed) > 1 else ""),
            )
        if not yields:
            ctx.flag("no yield data; perfect yield assumed (optimistic)")
        cell_yield = compound_yield(yields) * np.ones(ctx.n_samples)
        ctx.put(
            "cost.cell_yield", cell_yield, "", sources=y_src or [DECLARATIONS_KEY], producer=prod
        )
        fabricated = cells_to_fabricate(n_cells, cell_yield)
        if yields and s.assume_reconfigurable_yield:
            ctx.flag(
                "cost assumes failed cells can be detected and bypassed (reconfigurable array)"
            )
        ctx.put(
            "cost.cells_fabricated",
            fabricated,
            "",
            sources=[cells_key, "cost.cell_yield"],
            producer=prod,
        )

        per_cell: FloatArray = np.zeros(ctx.n_samples)
        pc_src: list[str] = []
        for attr in (
            "material_cost_per_cell",
            "fabrication_cost_per_cell",
            "control_cost_per_cell",
        ):
            value, src = self._summed(ctx, attr, "USD")
            per_cell, pc_src = per_cell + value, pc_src + src
            if attr == "fabrication_cost_per_cell":  # hardware only; the scaling stage
                ctx.put(  # prices control per channel instead of per cell
                    "cost.hardware_per_cell", per_cell, "USD", sources=pc_src, producer=prod
                )
        ctx.put("cost.marginal_per_cell", per_cell, "USD", sources=pc_src, producer=prod)
        fixed_infra, fi_src = self._summed(ctx, "fixed_infrastructure_cost", "USD")

        coldest = ctx.get("thermal.coldest_stage_temperature", "K")
        cooling = select_cooling_class(s.cooling_classes, float(np.median(coldest)))
        ctx.diagnostics["cooling_class"] = cooling.name
        ckey = f"cost_settings.cooling[{cooling.name}]"
        cool_cost = ctx.sample(f"{ckey}.fixed_cost", cooling.fixed_cost, "USD")
        cool_power = ctx.sample(f"{ckey}.fixed_power", cooling.fixed_power, "W")
        fixed = fixed_infra + cool_cost
        ctx.put("cost.fixed", fixed, "USD", sources=[*fi_src, f"{ckey}.fixed_cost"], producer=prod)
        total = fixed + fabricated * per_cell
        ctx.put(
            "cost.total_per_logical_qubit",
            total,
            "USD",
            sources=["cost.fixed", "cost.marginal_per_cell", "cost.cells_fabricated"],
            producer=prod,
            notes=f"cooling class: {cooling.name}",
        )

        heat_inputs = [("cost_inputs.heat_load_per_cell", ci.heat_load_per_cell)]
        heat_inputs += [
            (f"parts[{p.name}].cost_inputs.heat_load_per_cell", p.cost_inputs.heat_load_per_cell)
            for p in cand.parts
        ]
        heat_src = [path for path, est in heat_inputs if est is not None]
        if heat_src:
            heat = np.zeros(ctx.n_samples)
            for path, est in heat_inputs:
                if est is not None:
                    heat = heat + ctx.sample(path, est, "W")
        else:
            heat = np.zeros(ctx.n_samples)
            if cooling.min_stage_temperature_K < s.hot_side_temperature_K * 0.8:
                ctx.flag("cryogenic stage without heat-load data; only fixed cooling power counted")
        lift = (
            carnot_input_power(heat * n_cells, coldest, s.hot_side_temperature_K)
            / cooling.carnot_fraction
        )
        ctrl_power, cp_src = self._summed(ctx, "control_power_per_cell", "W")
        fixed_power, fp_src = self._summed(ctx, "fixed_power", "W")
        power = fixed_power + cool_power + lift + n_cells * ctrl_power
        # size-independent and per-cell parts, used by the scaling stage
        ctx.put(
            "cost.fixed_power",
            fixed_power + cool_power,
            "W",
            sources=[*fp_src, f"{ckey}.fixed_power"],
            producer=prod,
        )
        ctx.put(
            "cost.cooling_power_per_cell",
            carnot_input_power(heat, coldest, s.hot_side_temperature_K) / cooling.carnot_fraction,
            "W",
            sources=[*heat_src, "thermal.coldest_stage_temperature"],
            producer=prod,
        )
        ctx.put(
            "cost.heat_load_per_cell",
            heat,
            "W",
            sources=heat_src or [DECLARATIONS_KEY],
            producer=prod,
            notes="on-chip dissipation per cell (zero if not given)",
        )
        ctx.put(
            "cost.power_per_logical_qubit",
            power,
            "W",
            sources=[
                *fp_src,
                *cp_src,
                *heat_src,
                f"{ckey}.fixed_power",
                cells_key,
                "thermal.coldest_stage_temperature",
            ],
            producer=prod,
        )

        integ = cand.integration
        if integ.footprint_per_cell is not None:
            area_cell = ctx.sample(
                "integration.footprint_per_cell", integ.footprint_per_cell, "m**2"
            )
            a_src = ["integration.footprint_per_cell"]
        elif integ.cell_pitch is not None:
            area_cell = ctx.sample("integration.cell_pitch", integ.cell_pitch, "m") ** 2
            a_src = ["integration.cell_pitch"]
        else:
            ctx.flag("no footprint or cell pitch; area undefined")
            area_cell, a_src = _nan(ctx), [DECLARATIONS_KEY]
        ctx.put(
            "cost.area_per_logical_qubit",
            fabricated * area_cell,
            "m**2",
            sources=[*a_src, "cost.cells_fabricated"],
            producer=prod,
        )

        base, b_src = self._input(
            ctx, "manufacturing.process_complexity", mf.process_complexity, "", "process_complexity"
        )
        placement_status = mf.deterministic_placement
        for part in cand.parts:  # the hardest process sets the base, the least mature placement
            pm = part.manufacturing  # the penalty; heterogeneity adds per material kind below
            if pm.process_complexity is not None:
                path = f"parts[{part.name}].manufacturing.process_complexity"
                base = np.fmax(base, ctx.sample(path, pm.process_complexity, ""))
                b_src.append(path)
            status = pm.deterministic_placement
            if status is not None and (
                placement_status is None or status.rank < placement_status.rank
            ):
                placement_status = status
        used_materials = {cand.materials[c.material].kind for c in cand.components}
        complexity = toy_complexity_score(
            base,
            len(used_materials),
            placement_status,
            per_material_kind=s.complexity_per_material_kind,
            placement_penalty_per_rank=s.complexity_placement_penalty_per_rank,
        )
        ctx.put(
            "cost.manufacturing_complexity",
            complexity,
            "",
            sources=[*b_src, DECLARATIONS_KEY],
            producer=prod,
        )


def build_toy_stages(
    physics: ToyPhysicsSettings,
    cost: ToyCostSettings,
    scaling: ToyScalingSettings | None = None,
) -> list[MonteCarloEvaluator]:
    from alphaqchip.evaluation.circuit_qec_stage import CircuitSurfaceCodeStage
    from alphaqchip.evaluation.scaling_stage import ToyScalingStage

    available: dict[str, MonteCarloEvaluator] = {
        "circuit.surface_code": CircuitSurfaceCodeStage(physics),
        "toy.prefilter": ToyPrefilterStage(),
        "toy.spin_physics": ToySpinPhysicsStage(physics),
        "toy.couplings": ToyCouplingStage(),
        "toy.gates": ToyGateStage(physics),
        "toy.cell_noise": ToyCellNoiseStage(physics),
        "toy.surface_code": ToySurfaceCodeStage(physics),
        "toy.cost": ToyCostStage(cost),
        "toy.scaling": ToyScalingStage(physics, scaling or ToyScalingSettings()),
    }
    unknown = [s for s in physics.stages if s not in available]
    if unknown:
        raise KeyError(f"unknown stages {unknown}; available: {sorted(available)}")
    return [available[s] for s in physics.stages]
