#!/usr/bin/env python
"""Independent verification of the best strict N@C60 results (third round).

For each best result the script
1. traces the strict pipeline's intermediate values (bound scenario);
2. recomputes every intermediate value from the library inputs with its own,
   independent implementation of the formulas (no alphaqchip physics code), and
   compares the two;
3. recomputes the threshold scale independently: Stim circuits built here (its own
   gate-noise insertion), PyMatching decoding, and the crossing of the distance-3 and
   distance-5 logical error rates, next to the pipeline's fitted law;
4. checks physics the pipeline leaves out: flips of the partners of neighbouring
   cells, every partner transition (not only the qubit's) against the secular rule,
   and the dephasing bias of the idle noise (X- and Z-basis memories with the
   actual Pauli split instead of depolarising noise).

Writes results/verification/{verification.json,verification.md}.

    python scripts/verify_best_results.py
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from scipy import constants

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

# ---------------------------------------------------------------- the results
CASES: dict[str, dict[str, Any]] = {
    "R1": {
        "title": "near-surface PL6 divacancy, as measured",
        "kind": "vv",
        "variant": "as measured",
        "pitch": 4.0,
        "detune": "hyperfine",
        "reported": 0.31,
    },
    "R2": {
        "title": "near-surface PL6 + echo T2 23 us + 0.3 nm passivation (the 0.92 case)",
        "kind": "vv",
        "variant": "echo T2 23 us + passivation 0.3 nm",
        "pitch": 3.0,
        "detune": "hyperfine",
        "reported": 0.92,
    },
    "R3": {
        "title": "divacancy PL6, bulk T1/T2 assumed 1 nm below the surface, measured detuning",
        "kind": "cond",
        "key": "divacancy_pl6_4h_sic",
        "depth": 1.0,
        "pitch": 3.0,
        "detune": "hyperfine",
        "reported": 1.30,
    },
    "R4": {
        "title": "divacancy PL6, bulk T1/T2 assumed 1 nm below the surface, field gradient",
        "kind": "cond",
        "key": "divacancy_pl6_4h_sic",
        "depth": 1.0,
        "pitch": 2.0,
        "detune": "gradient",
        "reported": 2.21,
    },
    "R5": {
        "title": "V_Si-, bulk T1/T2 assumed 2 nm below the surface, measured detuning",
        "kind": "cond",
        "key": "v_si_4h_sic",
        "depth": 2.0,
        "pitch": 3.0,
        "detune": "hyperfine",
        "reported": 1.28,
    },
}
BASE = {
    "design": "mol_proc",
    "data": "electron",
    "readout": "direct",
    "field_T": 0.35,
    "temperature_K": 250.0,
}


def library_and_combo(case: dict[str, Any]) -> tuple[Any, Any]:
    import nc60_partner_targets as t

    from alphaqchip.strict.nc60 import Combination
    from alphaqchip.strict.search import SearchSettings, library_for

    lib = library_for(SearchSettings())
    if case["kind"] == "vv":
        lib = t.vv_library(lib, case["variant"])
        partner, dist, init = "vv_sic_alkene", 2.0, "native"
    else:
        lib = t.conditional_library(lib, case["key"], None)
        partner, dist, init = "cond", case["depth"], "native"
    combo = Combination.model_validate(
        {
            **BASE,
            "partner": partner,
            "partner_distance": dist,
            "pitch_nm": case["pitch"],
            "coupler_detuning": case["detune"],
            "init": init,
        }
    )
    return lib, combo


# ------------------------------------------------------- 1. the pipeline trace
TRACE_KEYS = {
    "T1_e": "comp.e.T1",
    "T2_eff_e": "comp.e.T2_eff",
    "T1_p": "comp.p.T1",
    "T2_eff_p": "comp.p.T2_eff",
    "J_pe": "coupling.pe.strength",
    "J_c": "coupling.link.strength",
    "t_x_e": "op.x_e.duration",
    "t_cz": "op.cz_ee.duration",
    "t_swap": "op.swap_pe.duration",
    "r_x_e": "op.x_e.error",
    "r_cz": "op.cz_ee.error",
    "r_swap": "op.swap_pe.error",
    "p_1q": "noise.p_1q",
    "p_2q": "noise.p_2q",
    "p_meas": "noise.p_meas",
    "p_reset": "noise.p_reset",
    "t_round": "noise.t_round",
    "p_nb": "noise.p_idle_neighbour_flips",
    "p_pf": "noise.p_idle_partner_flips",
    "p_idle": "noise.p_idle",
    "p_idle_x": "noise.p_idle_x",
    "p_idle_y": "noise.p_idle_y",
    "p_idle_z": "noise.p_idle_z",
}


def pipeline_trace(case: dict[str, Any]) -> dict[str, Any]:
    from alphaqchip.evaluation.pipeline import Pipeline
    from alphaqchip.evaluation.toy_stages import (
        ToyCellNoiseStage,
        ToyCouplingStage,
        ToyGateStage,
        ToyPrefilterStage,
        ToySpinPhysicsStage,
    )
    from alphaqchip.strict.evaluate import evaluate_strict
    from alphaqchip.strict.inputs import prepare, substitute
    from alphaqchip.strict.nc60 import (
        CombinationError,
        build,
        coupling_summary,
        partner_distance_nm,
    )
    from alphaqchip.strict.search import SearchSettings

    lib, combo = library_and_combo(case)
    settings = SearchSettings(target_errors=500)
    strict = settings.strict()
    try:
        cand = build(combo, lib)
    except CombinationError as exc:
        return {"invalid": str(exc)}
    prepared = prepare(cand, control=strict.control)
    bound_cand = substitute(prepared, "bound")
    phys = strict.physics
    stages = [
        ToyPrefilterStage(),
        ToySpinPhysicsStage(phys),
        ToyCouplingStage(),
        ToyGateStage(phys),
        ToyCellNoiseStage(phys),
    ]
    ev = Pipeline(stages).evaluate(bound_cand, n_samples=1, seed=0, nominal=True)
    from alphaqchip.strict.evaluate import build_strict_pipeline

    full = build_strict_pipeline(phys).evaluate(bound_cand, n_samples=1, seed=0, nominal=True)
    calibration: dict[str, Any] = {}
    for res in full.results:
        info = res.diagnostics.get("circuit_qec")
        if info:
            calibration = {
                "fit": info.get("threshold_scale"),
                "crossing": info.get("crossing_scales"),
                "p_eff": info.get("p_eff_reference"),
                "limiting_basis": info.get("limiting_basis"),
                "bases": info.get("bases"),
                "idle_pauli": info.get("idle_pauli"),
            }
    out: dict[str, Any] = {"calibration": calibration}
    for name, key in TRACE_KEYS.items():
        est = ev.outputs.get(key)
        out[name] = None if est is None else float(np.asarray(est.value).ravel()[0])
    summary = coupling_summary(combo, lib)
    out["r_pe_nm"] = partner_distance_nm(combo, lib)
    out["detuning_pe"] = summary["detuning_pe_hz"]
    out["gradient_mT_per_nm"] = summary["gradient_needed_mT_per_nm"]
    out["unknown_slots"] = [s.path for s in prepared.slots]
    result = evaluate_strict(cand, strict, requirement=True)
    out["bound"] = result.bound
    out["requirement"] = result.requirement
    out["channels"] = result.channels
    calib = result.points[0] if result.points else None
    out["design_logical"] = None if calib is None else calib.logical_error_d
    return out


# --------------------------------------- 2. independent recomputation of the steps
H = constants.h
MU_B = constants.physical_constants["Bohr magneton"][0]
MU0_4PI = constants.mu_0 / (4.0 * math.pi)
K_B = constants.k
EV = constants.e


def dipolar(r_m: float, g1: float, g2: float, cos2: float) -> float:
    """Secular dipolar coupling (Hz): mu0/4pi g1 g2 muB^2 / (h r^3) (1 - 3 cos^2)."""
    return MU0_4PI * g1 * g2 * MU_B**2 / (H * r_m**3) * (1.0 - 3.0 * cos2)


def telegraph(j_hz: float, t1: float) -> float:
    """Kubo-Anderson dephasing rate for jumps of +-pi J at rate w = 1/(2 T1)."""
    delta, w = math.pi * abs(j_hz), 0.5 / t1
    if delta >= w:
        return w
    return delta**2 / (w + math.sqrt(w**2 - delta**2))


def pauli_idle(t: float, t1: float, t2: float) -> tuple[float, float, float]:
    pa = -math.expm1(-t / t1)
    px = 0.25 * pa
    pz = max(0.0, -0.5 * math.expm1(-t / t2) - 0.25 * pa)
    return px, px, pz


def avg_gate(t: float, coh: list[tuple[float, float]]) -> float:
    surv = 1.0
    for t1, t2 in coh:
        surv *= 1.0 - sum(pauli_idle(t, t1, t2))
    d = 2 ** len(coh)
    return (1.0 - surv) * d / (d + 1.0)


def compose(*errs: float) -> float:
    s = 1.0
    for e in errs:
        s *= 1.0 - min(max(e, 0.0), 1.0)
    return 1.0 - s


def orbach_ratio(gap_j: float, t: float, t_ref: float) -> float:
    return math.expm1(gap_j / (K_B * t)) / math.expm1(gap_j / (K_B * t_ref))


def lattice_flip_sum(j_of: Any, t_round: float, shells: int = 6) -> float:
    total = 0.0
    for m in range(-shells, shells + 1):
        for n in range(-shells, shells + 1):
            if m == 0 and n == 0:
                continue
            x = math.pi * abs(j_of(m, n)) * t_round
            total += 0.5 * (1.0 - math.sin(x) / x) if x > 0 else 0.0
    return total


def partner_levels(spin: float, g: float, d_hz: float, b: float) -> dict[str, float]:
    """Axial partner, field along the axis: every Delta m = 1 transition (Hz)."""
    z = g * MU_B * b / H
    ms = np.arange(spin, -spin - 1.0, -1.0)
    e = {float(m): d_hz * (m * m - spin * (spin + 1) / 3.0) + z * m for m in ms}
    out = {}
    for m in ms[:-1]:
        out[f"{m:+g}<->{m - 1:+g}"] = abs(e[float(m)] - e[float(m - 1)])
    return out


@dataclass
class Step:
    name: str
    value: float | None
    unit: str
    how: str
    pipeline: float | None = None

    def agreement(self) -> str:
        if self.pipeline is None or self.value is None:
            return "-"
        if self.value == 0 and self.pipeline == 0:
            return "exact"
        rel = abs(self.value - self.pipeline) / max(abs(self.pipeline), 1e-300)
        return f"{rel:.1e}"


@dataclass
class Recomputation:
    steps: list[Step] = field(default_factory=list)
    channels: dict[str, float] = field(default_factory=dict)
    pauli_idle: tuple[float, float, float] = (0.0, 0.0, 0.0)
    extra: dict[str, Any] = field(default_factory=dict)

    def add(self, name: str, value: float | None, unit: str, how: str, pipe: Any = None) -> None:
        self.steps.append(Step(name, value, unit, how, pipe))


def independent(case: dict[str, Any], trace: dict[str, Any]) -> Recomputation:
    lib, combo = library_and_combo(case)
    rc = Recomputation()
    mol, host = lib.molecule, lib.hosts[combo.host]
    p = lib.partners[combo.partner]
    b, temp, a = combo.field_T, combo.temperature_K, combo.pitch_nm

    # geometry
    standoff = host.cage_spacing.magnitude("nm") - mol.cage_radius.magnitude("nm")
    layer = 0.0 if p.geometry.surface_layer is None else p.geometry.surface_layer.magnitude("nm")
    r = combo.partner_distance + layer + standoff
    rc.add(
        "partner-molecule distance r",
        r,
        "nm",
        f"depth {combo.partner_distance:g} + passivation {layer:g} + standoff "
        f"({host.cage_spacing.magnitude('nm'):.4g} - {mol.cage_radius.magnitude('nm'):.4g})",
        trace["r_pe_nm"],
    )

    # spin Hamiltonians, frequencies
    g_e, g_p = mol.electron.g_iso.value, p.g_iso.value
    f_e = g_e * MU_B * b / H
    d_p = 0.0 if p.zfs_D is None else p.zfs_D.magnitude("Hz")
    z_p = g_p * MU_B * b / H
    if p.spin == 1.0:
        f_p = abs(abs(d_p) - z_p)
    elif p.spin == 1.5:
        f_p = z_p + 2.0 * d_p
    else:
        f_p = z_p
    rc.add("N@C60 line", f_e / 1e9, "GHz", f"g {g_e} x muB B/h at {b} T")
    rc.add(
        "partner qubit line", f_p / 1e9, "GHz", f"spin {p.spin:g}, g {g_p}, D {d_p / 1e9:.4g} GHz"
    )
    det = abs(f_p - f_e)
    rc.add("partner-molecule detuning, qubit line", det / 1e6, "MHz", "|f_p - f_e|")
    all_lines = partner_levels(p.spin, g_p, d_p, b)
    worst = min(abs(f - f_e) for f in all_lines.values())
    rc.extra["partner_transitions_MHz_from_molecule"] = {
        k: round((f - f_e) / 1e6, 3) for k, f in all_lines.items()
    }
    rc.extra["worst_transition_detuning_MHz"] = worst / 1e6
    rc.add(
        "partner-molecule detuning, closest of all partner transitions",
        worst / 1e6,
        "MHz",
        "min over Delta m = 1 lines of the partner |f - f_e| (the builder's value after the fix)",
        None if trace["detuning_pe"] is None else trace["detuning_pe"] / 1e6,
    )

    # couplings
    j_pe = abs(dipolar(r * 1e-9, g_p, g_e, 1.0))  # field along the line: |1 - 3| = 2
    j_c = abs(dipolar(a * 1e-9, g_e, g_e, 0.0))  # in-plane neighbours: |1 - 0| = 1
    rc.add(
        "J partner-molecule (field along the line)",
        j_pe / 1e6,
        "MHz",
        "mu0/4pi g_p g_e muB^2/(h r^3) x 2",
        trace["J_pe"] / 1e6,
    )
    rc.add(
        "J molecule-molecule (in-plane, pitch a)",
        j_c / 1e6,
        "MHz",
        "mu0/4pi g_e^2 muB^2/(h a^3) x 1",
        trace["J_c"] / 1e6,
    )
    rc.add("secular check: detuning / J_pe", det / j_pe, "", "must be >= 10")
    rc.add(
        "secular check over every partner transition: worst detuning / J_pe",
        worst / j_pe,
        "",
        "must be >= 10 (not checked by the builder)",
    )
    if combo.coupler_detuning == "hyperfine":
        rc.add("coupler check: 22 MHz / J_c", 22e6 / j_c, "", "15N hyperfine, must be >= 10")
    else:
        grad = 10.0 * j_c / (g_e * MU_B / H) / (a * 1e-9) * 1e-6  # T/m -> mT/nm
        rc.add(
            "field gradient needed",
            grad,
            "mT/nm",
            "10 J_c / (g_e muB/h) / a",
            trace["gradient_mT_per_nm"],
        )
    own = 2.0 / r**3
    worst_sel = 0.0
    for m in range(-3, 4):
        for n in range(-3, 4):
            if m or n:
                d2 = (m * m + n * n) * a * a + r * r
                worst_sel = max(worst_sel, abs(1.0 - 3.0 * r * r / d2) / d2**1.5)
    rc.add("selectivity ratio", worst_sel / own, "", "worst other molecule / own, must be <= 0.1")

    # durations
    t_e = 1.0 / (2.0 * mol.electron_rabi.magnitude("Hz"))
    t_cz = 1.0 / (2.0 * j_c)
    t_p = 0.0 if p.drive_rabi is None else 1.0 / (2.0 * p.drive_rabi.magnitude("Hz"))
    t_swap = 3.0 / (2.0 * j_pe) + 3.0 * t_e + 3.0 * t_p
    rc.add("N@C60 pi pulse", t_e * 1e9, "ns", "1 / (2 x 6.25 MHz)", trace["t_x_e"] * 1e9)
    rc.add("CZ e-e'", t_cz * 1e9, "ns", "1 / (2 J_c)", trace["t_cz"] * 1e9)
    rc.add(
        "swap p-e",
        t_swap * 1e9,
        "ns",
        "3/(2 J_pe) + 3 x 80 ns + 3 x partner pulse (unknown: 0)",
        trace["t_swap"] * 1e9,
    )

    # coherence at the operating temperature
    t_ref = host.reference_temperature.magnitude("K")
    gap = host.orbach_gap.magnitude("J")
    ratio = orbach_ratio(gap, temp, t_ref)
    t1_e = host.T1.magnitude("s") * ratio
    t2_e = host.T2_hahn.magnitude("s") * ratio
    t1_p = p.T1.magnitude("s")
    t2_p_src = p.T2_DD or p.T2_hahn or p.T2_star  # policy 'dd': DD, then Hahn, then T2*
    t2_p = t2_p_src.magnitude("s")
    rate_e = telegraph(j_pe, t1_p)
    rate_p = telegraph(j_pe, t1_e)
    t2_e_eff = min(1.0 / (1.0 / t2_e + rate_e), 2.0 * t1_e)
    t2_p_eff = min(1.0 / (1.0 / t2_p + rate_p), 2.0 * t1_p)
    rc.add(
        "Orbach factor T1(250 K)/T1(300 K)",
        ratio,
        "",
        f"expm1(D/kT)/expm1(D/kT_ref), D = {gap / EV * 1e3:.3g} meV",
    )
    rc.add("N@C60 T1", t1_e * 1e6, "us", "120 us x factor", trace["T1_e"] * 1e6)
    rc.add("N@C60 T2 (tracks T1)", t2_e * 1e6, "us", "80 us x factor")
    rc.add("telegraph rate on N@C60 from its partner", rate_e, "1/s", "jumps pi J_pe at 1/(2 T1_p)")
    rc.add(
        "N@C60 T2_eff", t2_e_eff * 1e6, "us", "1/(1/T2 + rate), <= 2 T1", trace["T2_eff_e"] * 1e6
    )
    rc.add("partner T1", t1_p * 1e6, "us", "library / what-if", trace["T1_p"] * 1e6)
    rc.add(
        "partner T2_eff",
        t2_p_eff * 1e6,
        "us",
        "Hahn (or T2* if none) with telegraph from N@C60 flips",
        trace["T2_eff_p"] * 1e6,
    )

    # operation errors
    ctrl_e = mol.electron_control_error.value
    r_x = compose(avg_gate(t_e, [(t1_e, t2_e_eff)]), ctrl_e)
    r_cz = avg_gate(t_cz, [(t1_e, t2_e_eff), (t1_e, t2_e_eff)])
    r_swap = compose(avg_gate(t_swap, [(t1_p, t2_p_eff), (t1_e, t2_e_eff)]), *([ctrl_e] * 3))
    rc.add("x_e error", r_x, "", "average infidelity over 80 ns + BB1 control 7e-4", trace["r_x_e"])
    rc.add(
        "CZ error", r_cz, "", "two N@C60 decohering over t_CZ (control unknown: 0)", trace["r_cz"]
    )
    rc.add(
        "swap error",
        r_swap,
        "",
        "p and e decohering over t_swap + 3 x 7e-4 pulse errors (others unknown: 0)",
        trace["r_swap"],
    )

    # cell and round
    t_round = t_swap + 2.0 * t_e + 4.0 * t_cz  # reset = init(0) + swap + init(0); readout 0
    rc.add(
        "QEC round",
        t_round * 1e6,
        "us",
        "t_reset + 2 t_1q + 4 t_2q + t_meas",
        trace["t_round"] * 1e6,
    )
    px, py, pz = pauli_idle(t_round, t1_e, t2_e_eff)
    q = -math.expm1(-t_round / (2.0 * t1_e))
    p_nb = min(q * lattice_flip_sum(lambda m, n: j_c / (m * m + n * n) ** 1.5, t_round), 0.5)
    q_p = -math.expm1(-t_round / (2.0 * t1_p))

    def j_cross(m: int, n: int) -> float:
        d2 = (m * m + n * n) * a * a + r * r
        return j_pe * (r**3 / 2.0) * abs(1.0 - 3.0 * r * r / d2) / d2**1.5

    p_pf = min(q_p * lattice_flip_sum(j_cross, t_round), 0.5)
    p_idle_original = compose(px + py + pz, p_nb)
    p_idle = compose(px + py + pz, p_nb, p_pf)
    rc.add("idle (T1, T2_eff over the round)", px + py + pz, "", "px + py + pz (Pauli twirl)")
    rc.add(
        "neighbour-molecule flips",
        p_nb,
        "",
        "q x sum <sin^2(pi J t u/2)>, q = 1 - exp(-t/2T1)",
        trace["p_nb"],
    )
    rc.add(
        "neighbouring partners' flips (new)",
        p_pf,
        "",
        "q_p x sum over other cells' partners, J_x = J_pe (r^3/2)|1-3cos^2|/d^3",
        trace.get("p_pf"),
    )
    rc.add("p_idle, original model (no partner flips)", p_idle_original, "", "compose(idle, flips)")
    rc.add("p_idle, corrected", p_idle, "", "compose(idle, flips, partner flips)", trace["p_idle"])

    def with_z(split: list[float], f: float) -> list[float]:
        x, y, z = split
        i = 1.0 - x - y - z
        return [x * (1 - f) + y * f, y * (1 - f) + x * f, z * (1 - f) + i * f]

    split = with_z(with_z([px, py, pz], p_nb), p_pf)
    fractions = [v / sum(split) for v in split]
    rc.add(
        "idle X fraction",
        fractions[0],
        "",
        "Pauli split; flips are Z errors",
        None if trace.get("p_idle_x") is None else trace["p_idle_x"] / trace["p_idle"],
    )
    rc.add(
        "idle Z fraction",
        fractions[2],
        "",
        "Pauli split; flips are Z errors",
        None if trace.get("p_idle_z") is None else trace["p_idle_z"] / trace["p_idle"],
    )
    rc.pauli_idle = (p_idle * fractions[0], p_idle * fractions[1], p_idle * fractions[2])
    rc.channels = {
        "depolarize1": 1.5 * r_x,
        "depolarize2": 1.25 * r_cz,
        "idle": p_idle,
        "measure": 0.0,
        "reset": r_swap,
    }
    rc.extra["channels_original_model"] = {**rc.channels, "idle": p_idle_original}
    rc.extra["p_partner_flips"] = p_pf
    rc.extra["J_cross_nearest_MHz"] = j_cross(1, 0) / 1e6
    return rc


# ---------------------------------------------- 3. independent Stim threshold check
def build_circuit(ch: dict[str, float], d: int, basis: str, pauli: tuple[float, ...] | None) -> Any:
    import stim

    circ = stim.Circuit.generated(
        f"surface_code:rotated_memory_{basis}",
        distance=d,
        rounds=d,
        after_clifford_depolarization=0.0,
        before_round_data_depolarization=ch["idle"],
        before_measure_flip_probability=ch["measure"],
        after_reset_flip_probability=ch["reset"],
    )

    def rebuild(block: Any) -> Any:
        out = stim.Circuit()
        for inst in block:
            if isinstance(inst, stim.CircuitRepeatBlock):
                out.append(stim.CircuitRepeatBlock(inst.repeat_count, rebuild(inst.body_copy())))
                continue
            if inst.name == "DEPOLARIZE1" and pauli is not None:
                out.append("PAULI_CHANNEL_1", inst.targets_copy(), list(pauli))
                continue
            out.append(inst)
            if inst.name in ("H", "S", "SQRT_X", "SQRT_X_DAG", "S_DAG") and ch["depolarize1"] > 0:
                out.append("DEPOLARIZE1", inst.targets_copy(), ch["depolarize1"])
            elif inst.name in ("CX", "CZ", "CY", "SWAP") and ch["depolarize2"] > 0:
                out.append("DEPOLARIZE2", inst.targets_copy(), ch["depolarize2"])
        return out

    return rebuild(circ)


def logical_per_round(circ: Any, d: int, target: int = 400, max_shots: int = 400_000) -> float:
    import pymatching

    sampler = circ.compile_detector_sampler(seed=1)
    matching = pymatching.Matching.from_detector_error_model(
        circ.detector_error_model(decompose_errors=True)
    )
    errors = shots = 0
    batch = 2048
    while errors < target and shots < max_shots:
        det, obs = sampler.sample(batch, separate_observables=True)
        pred = matching.decode_batch(det)
        errors += int(np.sum(np.any(pred != obs, axis=1)))
        shots += batch
        batch = min(batch * 2, 65536)
    per_shot = errors / shots
    if per_shot >= 0.5:
        return 0.5
    return 0.5 * (1.0 - (1.0 - 2.0 * per_shot) ** (1.0 / d))  # as the pipeline: rounds = d


def scaled(ch: dict[str, float], s: float) -> dict[str, float]:
    """Every operation error times s (gate channels follow their average infidelities)."""
    return {
        "depolarize1": min(ch["depolarize1"] * s, 0.75),
        "depolarize2": min(ch["depolarize2"] * s, 15 / 16),
        "idle": min(ch["idle"] * s, 0.75),
        "measure": min(ch["measure"] * s, 0.5),
        "reset": min(ch["reset"] * s, 0.5),
    }


def crossing(
    ch: dict[str, float],
    basis: str = "z",
    pauli: tuple[float, ...] | None = None,
    guess: float = 1.0,
    dists: tuple[int, int] = (3, 5),
) -> dict[str, Any]:
    """Scale s at which p_L(d_large) = p_L(d_small), from a geometric scan around ``guess``."""
    grid = sorted({guess * f for f in (0.35, 0.5, 0.7, 0.85, 1.0, 1.2, 1.45, 1.8, 2.4)})
    rows = []
    for s in grid:
        c = scaled(ch, s)
        pl = None if pauli is None else tuple(x * s for x in pauli)
        p3 = logical_per_round(build_circuit(c, dists[0], basis, pl), dists[0])
        p5 = logical_per_round(build_circuit(c, dists[1], basis, pl), dists[1])
        rows.append((s, p3, p5))
    s_cross = None
    for (s0, a0, b0), (s1, a1, b1) in itertools.pairwise(rows):
        r0 = math.log(b0 / a0) if a0 > 0 and b0 > 0 else None
        r1 = math.log(b1 / a1) if a1 > 0 and b1 > 0 else None
        if r0 is not None and r1 is not None and r0 < 0 <= r1:
            t = -r0 / (r1 - r0)
            s_cross = math.exp(math.log(s0) + t * (math.log(s1) - math.log(s0)))
            break
    return {"crossing": s_cross, "scan": [{"s": s, "pL3": p3, "pL5": p5} for s, p3, p5 in rows]}


# ------------------------------------------------------------------------ main
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "verification")
    parser.add_argument("--cases", nargs="*", default=list(CASES))
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {}
    for name in args.cases:
        case = CASES[name]
        print(f"[{name}] {case['title']}", flush=True)
        trace = pipeline_trace(case)
        if "invalid" in trace:
            report[name] = {"case": case, "invalid": trace["invalid"]}
            print(f"   not buildable: {trace['invalid']}", flush=True)
            (args.out / "verification.json").write_text(json.dumps(report, indent=1, default=str))
            continue
        rc = independent(case, trace)
        guess = trace["bound"] or case["reported"]
        original = crossing(rc.extra["channels_original_model"], "z", None, case["reported"])
        corrected = {
            f"{basis}{d0}{d1}": crossing(rc.channels, basis, rc.pauli_idle, guess, (d0, d1))
            for basis in ("z", "x")
            for d0, d1 in ((3, 5), (5, 7))
        }
        report[name] = {
            "case": case,
            "trace": {k: v for k, v in trace.items() if k != "channels"},
            "pipeline_channels": trace["channels"],
            "independent_channels": rc.channels,
            "steps": [s.__dict__ | {"agreement": s.agreement()} for s in rc.steps],
            "extra": rc.extra,
            "stim_original_model_z35": original,
            "stim_corrected": corrected,
        }
        worst = {
            pair: min(
                (c["crossing"] for k, c in corrected.items() if k.endswith(pair) and c["crossing"]),
                default=None,
            )
            for pair in ("35", "57")
        }
        print(
            f"   corrected bound (fit, worst basis) {trace['bound']}, requirement "
            f"{trace['requirement']}; independent worst-basis crossing d3/5 {worst['35']}, "
            f"d5/7 {worst['57']}; original model crossing d3/5 {original['crossing']}",
            flush=True,
        )
        (args.out / "verification.json").write_text(json.dumps(report, indent=1, default=str))
    print(f"wrote {args.out / 'verification.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
