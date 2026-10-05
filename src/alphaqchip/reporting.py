"""Plain-text reports and optional matplotlib plots.

Every report and figure that contains toy-derived numbers carries the banner
``TOY / NOT EXPERIMENTAL DATA``. Reports present trade-offs; they never declare
a single architecture "the winner".
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip import TOY_BANNER
from alphaqchip.core.enums import ConstraintSeverity
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.optimization.objectives import Objective

TRADEOFF_NOTE = (
    "This is a trade-off view, not a ranking: different points are better on different objectives, "
    "and toy inputs carry no scientific weight."
)


def banner(contains_toy: bool) -> str:
    if not contains_toy:
        return ""
    line = "=" * 78
    note = "(synthetic seed values; results have no scientific standing)"
    return f"{line}\n{TOY_BANNER:^78}\n{note:^78}\n{line}"


def fmt(value: float | None, unit: str = "") -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "n/a"
    if isinstance(value, float) and math.isinf(value):
        return "inf"
    text = f"{value:.3g}"
    return f"{text} {unit}".strip()


def fmt_interval(ev: CandidateEvaluation, key: str, unit: str | None = None) -> str:
    est = ev.outputs.get(key)
    if est is None:
        return "n/a"
    med, lo, hi = (est.statistic(s, unit) for s in ("median", "p16", "p84"))
    shown_unit = unit if unit is not None else est.unit
    if math.isnan(lo) or lo == hi:
        return fmt(med, shown_unit)
    return f"{fmt(med)} [{fmt(lo)}, {fmt(hi)}] {shown_unit}".strip()


def table(headers: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    widths = [
        max(len(str(h)), *(len(str(r[i])) for r in rows)) if rows else len(str(h))
        for i, h in enumerate(headers)
    ]

    def line(cells: Sequence[str]) -> str:
        return "  ".join(str(c).ljust(w) for c, w in zip(cells, widths, strict=True))

    out = [line(headers), line(["-" * w for w in widths])]
    out += [line(r) for r in rows]
    return "\n".join(out)


REPORT_KEYS: tuple[tuple[str, str, str | None], ...] = (
    ("coldest stage", "thermal.coldest_stage_temperature", "K"),
    ("p_1q", "noise.p_1q", None),
    ("p_2q", "noise.p_2q", None),
    ("p_meas (readout)", "noise.p_meas", None),
    ("p_reset (init)", "noise.p_reset", None),
    ("p_idle / round", "noise.p_idle", None),
    ("round time", "noise.t_round", "us"),
    ("p_eff (toy collapse)", "noise.p_eff", None),
    ("P(below threshold)", "qec.below_threshold_probability", None),
    ("code distance", "qec.code_distance", None),
    ("logical error / round", "qec.logical_error_per_round", None),
    ("logical error / s", "qec.logical_error_per_second", "Hz"),
    ("required distance", "qec.required_distance", None),
    ("cost / logical qubit", "cost.total_per_logical_qubit", "USD"),
    ("power / logical qubit", "cost.power_per_logical_qubit", "W"),
    ("area / logical qubit", "cost.area_per_logical_qubit", "mm**2"),
    ("manufacturing complexity", "cost.manufacturing_complexity", None),
    ("Q_2q = T2/t_2q", "metric.Q_2q", None),
    ("J / Gamma2", "metric.J_over_Gamma2", None),
    ("T2(data)/round", "metric.T2_memory_over_round", None),
)


def evaluation_report(ev: CandidateEvaluation) -> str:
    parts = [
        banner(ev.contains_toy),
        f"Candidate: {ev.candidate_name}  [{ev.candidate_id}]",
        f"Family: {ev.family.value}   pipeline: {ev.pipeline}   "
        f"min fidelity: F{int(ev.min_fidelity)}"
        f"   MC samples: {ev.n_samples}",
        "",
    ]
    rows = [
        [label, fmt_interval(ev, key, unit)]
        for label, key, unit in REPORT_KEYS
        if key in ev.outputs
    ]
    parts.append(table(["quantity (median [p16, p84])", "value"], rows))
    parts += ["", "Constraints:"]
    for c in ev.constraints:
        mark = (
            "ok " if c.satisfied else ("FAIL" if c.severity is ConstraintSeverity.HARD else "warn")
        )
        parts.append(f"  [{mark}] {c.name} ({c.severity.value}): {c.message}")
    parts.append(f"  => {'FEASIBLE' if ev.feasible else 'INFEASIBLE'} under the hard constraints")
    if ev.flags:
        parts += ["", "Flags (assumptions and model limitations):"]
        parts += [f"  - {f}" for f in ev.flags]
    return "\n".join(p for p in parts if p is not None)


CONTRIBUTIONS = ("1q", "2q", "meas", "reset", "idle", "leak", "correlated")


def dominant_error_source(ev: CandidateEvaluation) -> str:
    """Largest weighted contribution to the toy effective error rate (median)."""
    values = {
        k: ev.outputs[f"noise.contribution.{k}"].statistic("median")
        for k in CONTRIBUTIONS
        if f"noise.contribution.{k}" in ev.outputs
    }
    finite = {k: v for k, v in values.items() if math.isfinite(v)}
    if not finite:
        return "n/a"
    top = max(finite, key=lambda k: finite[k])
    total = sum(finite.values()) or 1.0
    return f"{top} ({finite[top] / total:.0%})"


def physical_layer_table(evaluations: Sequence[CandidateEvaluation]) -> str:
    """One row per physical design (code distance does not change the physical layer)."""
    seen: set[str] = set()
    rows = []
    for ev in evaluations:
        if ev.physics_hash in seen:
            continue
        seen.add(ev.physics_hash)
        rows.append(
            [
                ev.candidate_name[:48],
                fmt_interval(ev, "thermal.coldest_stage_temperature", "K").split(" [")[0],
                fmt(ev.outputs["noise.p_2q"].value) if "noise.p_2q" in ev.outputs else "n/a",
                fmt(ev.outputs["noise.p_meas"].value) if "noise.p_meas" in ev.outputs else "n/a",
                fmt(ev.outputs["noise.p_reset"].value) if "noise.p_reset" in ev.outputs else "n/a",
                fmt(ev.outputs["noise.p_idle"].value) if "noise.p_idle" in ev.outputs else "n/a",
                fmt(ev.outputs["noise.t_round"].statistic("median", "us"), "us")
                if "noise.t_round" in ev.outputs
                else "n/a",
                fmt_interval(ev, "noise.p_eff"),
                fmt(ev.outputs["qec.below_threshold_probability"].value)
                if "qec.below_threshold_probability" in ev.outputs
                else "n/a",
                dominant_error_source(ev),
            ]
        )
    headers = [
        "architecture (physical layer)",
        "coldest stage",
        "p_2q",
        "p_meas",
        "p_reset",
        "p_idle/round",
        "round",
        "p_eff [p16, p84]",
        "P(p<p_th)",
        "dominant error",
    ]
    return table(headers, rows)


def comparison_report(
    evaluations: Sequence[CandidateEvaluation],
    objectives: Sequence[Objective],
    *,
    ranks: Sequence[int],
    pareto_feasible: Sequence[bool],
    pareto_unconstrained: Sequence[bool],
    p_nondominated: Sequence[float] | None,
    title: str,
) -> str:
    contains_toy = any(e.contains_toy for e in evaluations)
    headers = ["candidate", "d", "feasible", "P(feas)", "rank", "P(nd)", "front(all)"]
    headers += [o.name for o in objectives]
    rows = []
    order = sorted(range(len(evaluations)), key=lambda i: (ranks[i], evaluations[i].candidate_name))
    for i in order:
        ev = evaluations[i]
        d = ev.outputs.get("qec.code_distance")
        row = [
            ev.candidate_name[:48],
            fmt(d.value) if d is not None else "-",
            "yes" if ev.feasible else "no",
            "-" if ev.feasibility_probability is None else f"{ev.feasibility_probability:.2f}",
            str(ranks[i]) + ("*" if pareto_feasible[i] else ""),
            "-" if p_nondominated is None else f"{p_nondominated[i]:.2f}",
            "yes" if pareto_unconstrained[i] else "",
        ]
        row += [fmt(o.value(ev), o.unit) for o in objectives]
        rows.append(row)
    n_front = sum(bool(x) for x in pareto_feasible)
    parts = [
        banner(contains_toy),
        title,
        "",
        "Physical layer (medians; p_eff is the TOY weighted collapse, threshold 1e-2):",
        physical_layer_table(evaluations),
        "",
        "Candidates (primary objectives, medians):",
        table(headers, rows),
        "",
        "rank: constrained non-domination rank; rank 0 among feasible candidates is the "
        "Pareto front (*).",
        "P(feas): probability that all hard constraints hold jointly "
        "(must reach the configured level).",
        "P(nd): probability of being non-dominated among feasible candidates over joint MC draws.",
        "front(all): non-dominated when constraints are ignored (what the constraints remove).",
        f"Feasible Pareto front size: {n_front}."
        + (" No candidate satisfies all hard constraints." if n_front == 0 else ""),
        TRADEOFF_NOTE,
    ]
    infeasible = [e for e in evaluations if not e.feasible]
    if infeasible:
        parts += [
            "",
            "Why candidates are infeasible (hard constraints, first occurrence per design):",
        ]
        seen: set[str] = set()
        for ev in infeasible:
            if ev.candidate_name in seen:
                continue
            seen.add(ev.candidate_name)
            failed = [
                c.name
                for c in ev.constraints
                if not c.satisfied and c.severity is ConstraintSeverity.HARD
            ]
            parts.append(f"  - {ev.candidate_name}: {', '.join(failed)}")
    return "\n".join(p for p in parts if p is not None)


def plot_tradeoff(
    evaluations: Sequence[CandidateEvaluation],
    x: Objective,
    y: Objective,
    path: Path,
    *,
    pareto_feasible: Sequence[bool],
    title: str,
) -> Path | None:
    """Scatter of two objectives (median, p16-p84 error bars); None without matplotlib."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    fig, ax = plt.subplots(figsize=(9, 6))
    families = sorted({e.family.value for e in evaluations})
    cmap = plt.get_cmap("tab10")
    for k, fam in enumerate(families):
        for i, ev in enumerate(evaluations):
            if ev.family.value != fam:
                continue
            ex, ey = ev.outputs.get(x.quantity), ev.outputs.get(y.quantity)
            if ex is None or ey is None:
                continue
            xs = [ex.statistic(s, x.unit or None) for s in ("median", "p16", "p84")]
            ys = [ey.statistic(s, y.unit or None) for s in ("median", "p16", "p84")]
            if not all(np.isfinite(xs + ys)):
                continue
            marker = "o" if ev.feasible else "x"
            ax.errorbar(
                xs[0],
                ys[0],
                xerr=[[max(xs[0] - xs[1], 0)], [max(xs[2] - xs[0], 0)]],
                yerr=[[max(ys[0] - ys[1], 0)], [max(ys[2] - ys[0], 0)]],
                fmt=marker,
                color=cmap(k % 10),
                alpha=0.8,
                ms=7 if pareto_feasible[i] else 5,
                mec="black" if pareto_feasible[i] else None,
                label=fam
                if i == next(j for j, e in enumerate(evaluations) if e.family.value == fam)
                else None,
            )
    if x.scale == "log10":
        ax.set_xscale("log")
    if y.scale == "log10":
        ax.set_yscale("log")
    ax.set_xlabel(f"{x.name} [{x.unit or '-'}] (median, p16-p84)")
    ax.set_ylabel(f"{y.name} [{y.unit or '-'}] (median, p16-p84)")
    ax.set_title(title)
    ax.legend(fontsize=8, loc="best", title="o feasible / x infeasible")
    if any(e.contains_toy for e in evaluations):
        fig.text(
            0.5,
            0.5,
            TOY_BANNER,
            fontsize=30,
            color="red",
            alpha=0.15,
            ha="center",
            va="center",
            rotation=25,
            transform=fig.transFigure,
        )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


# ------------------------------------------------------------------ scalability
#: (label, quantity, unit) rows of the scaling tables; quantities live under
#: ``scale.physical.<N>.*`` and ``scale.logical.<L>.*``.
SCALING_ROWS_PHYSICAL: tuple[tuple[str, str, str | None], ...] = (
    ("physical qubits (spins / modes)", "physical_qubits", None),
    ("control channels", "control_channels", None),
    ("readout channels", "readout_channels", None),
    ("external I/O lines", "external_io", None),
    ("connectivity (usable degree)", "connectivity", None),
    ("cells per spatial channel", "spectral_crowding", None),
    ("selectivity margin (slots/cells)", "selectivity_margin", None),
    ("crosstalk error / cell / round", "crosstalk_error", None),
    ("correlated error rate / round", "correlated_error_rate", None),
    ("calibration parameters", "calibration_parameters", None),
    ("power", "power", "W"),
    ("on-chip power density", "power_density", "W/cm**2"),
    ("area", "area", "mm**2"),
    ("fabricated cells (incl. spares)", "fabricated_cells", None),
    ("array yield (all cells good)", "array_yield", None),
    ("placement-limited yield", "placement_array_yield", None),
    ("modules", "modules", None),
    ("inter-module links", "interconnect_links", None),
    ("wiring dilution (pitch factor)", "wiring_dilution", None),
    ("total cost", "total_cost", "USD"),
    ("p_eff at this size", "p_eff", None),
)
SCALING_ROWS_LOGICAL: tuple[tuple[str, str, str | None], ...] = (
    ("code distance", "code_distance", None),
    ("physical qubits", "physical_qubits", None),
    ("physical qubits / logical", "physical_qubits_per_logical", None),
    ("routing overhead / logical", "routing_overhead", None),
    ("logical error / round", "logical_error_per_round", None),
    ("target / logical qubit / round", "logical_target", None),
    ("control channels", "control_channels", None),
    ("readout channels", "readout_channels", None),
    ("calibration parameters", "calibration_parameters", None),
    ("power", "power", "W"),
    ("area", "area", "mm**2"),
    ("modules", "modules", None),
    ("inter-module links", "interconnect_links", None),
    ("total cost", "total_cost", "USD"),
    ("cost / logical qubit", "cost_per_logical_qubit", "USD"),
    ("p_eff at this size", "p_eff", None),
)


def scaling_diagnostics(ev: CandidateEvaluation) -> dict[str, Any] | None:
    for result in ev.results:
        diag = result.diagnostics.get("scaling")
        if isinstance(diag, dict):
            return diag
    return None


def _sweep_sizes(ev: CandidateEvaluation, sweep: str) -> list[int]:
    prefix = f"scale.{sweep}."
    sizes = {
        int(part)
        for key in ev.outputs
        if key.startswith(prefix) and (part := key.split(".")[2]).isdigit()
    }
    return sorted(sizes)


def _median(ev: CandidateEvaluation, key: str, unit: str | None = None) -> float:
    est = ev.outputs.get(key)
    return float("nan") if est is None else est.statistic("median", unit)


def _law(laws: object, sweep: str, quantity: str) -> str:
    if not isinstance(laws, dict):
        return ""
    entry = laws.get(sweep, {}).get(quantity)
    if not isinstance(entry, dict):
        return ""
    tail = entry.get("tail_exponent")
    exponent = f" ({tail:+.2f})" if isinstance(tail, float) and math.isfinite(tail) else ""
    return f"{entry.get('law', '')}{exponent}"


def scaling_report(ev: CandidateEvaluation) -> str:
    """Physical and logical sweeps with scaling laws, credible-path checks, target feasibility."""
    diag = scaling_diagnostics(ev)
    if diag is None:
        return ""
    laws = diag.get("laws")
    parts = [
        "",
        f"Scalability (TOY model, docs/scalability.md); reference scale: "
        f"{diag.get('reference_logical_qubits')} logical qubits",
    ]
    credible = ev.outputs.get("scale.credible_path")
    if credible is not None:
        failing = diag.get("failing_checks") or []
        status = "no credible path" if failing else "credible path"
        parts.append(
            f"  {status}: P(all checks pass) = {credible.statistic('mean'):.2f}"
            + (f"; failing: {', '.join(str(f) for f in failing)}" if failing else "")
        )
        checks = sorted(k for k in ev.outputs if k.startswith("scale.check."))
        parts.append(
            "  checks (pass rate): "
            + ", ".join(
                f"{k.removeprefix('scale.check.')} {ev.outputs[k].statistic('mean'):.2f}"
                for k in checks
            )
        )
    if ev.target_feasibility:
        parts.append(
            "  P(feasible) by target: "
            + ", ".join(f"{t} {p:.2f}" for t, p in ev.target_feasibility.items())
        )
    for sweep, rows, size_label in (
        ("physical", SCALING_ROWS_PHYSICAL, "N"),
        ("logical", SCALING_ROWS_LOGICAL, "L"),
    ):
        sizes = _sweep_sizes(ev, sweep)
        if not sizes:
            continue
        what = "cells (each gives the code one qubit)" if sweep == "physical" else "logical qubits"
        parts += ["", f"{sweep.capitalize()} sweep: {what}; medians; law (tail exponent)"]
        headers = ["quantity", *[f"{size_label}={n}" for n in sizes], "law"]
        table_rows = [
            [
                label,
                *[fmt(_median(ev, f"scale.{sweep}.{n}.{q}", unit), unit or "") for n in sizes],
                _law(laws, sweep, q),
            ]
            for label, q, unit in rows
            if f"scale.{sweep}.{sizes[0]}.{q}" in ev.outputs
        ]
        parts.append(table(headers, table_rows))
    unreachable = diag.get("unreachable")
    if isinstance(unreachable, dict) and unreachable:
        parts.append(
            "  unreachable sizes: " + "; ".join(f"L={n}: {why}" for n, why in unreachable.items())
        )
    return "\n".join(parts)


def scaling_comparison_table(evaluations: Sequence[CandidateEvaluation]) -> str:
    """One row per architecture: its variant closest to a credible path at the reference scale.

    Closest = highest P(credible path), then fewest failing checks; ``variants`` counts the
    evaluated designs of that architecture (search variables, code distances).
    """
    groups: dict[str, list[CandidateEvaluation]] = {}
    for ev in evaluations:
        if "scale.credible_path" in ev.outputs:
            groups.setdefault(ev.candidate_name, []).append(ev)

    def closeness(ev: CandidateEvaluation) -> tuple[float, int]:
        failing = (scaling_diagnostics(ev) or {}).get("failing_checks") or []
        return ev.outputs["scale.credible_path"].statistic("mean"), -len(failing)

    rows = []
    for name, members in groups.items():
        ev = max(members, key=closeness)
        diag = scaling_diagnostics(ev) or {}
        laws = diag.get("laws")
        rows.append(
            [
                name[:44],
                str(len(members)),
                f"{ev.outputs['scale.credible_path'].statistic('mean'):.2f}",
                ", ".join(str(f) for f in diag.get("failing_checks") or []) or "-",
                fmt(_median(ev, "scale.max_resource_exponent")),
                fmt(_median(ev, "scale.ref.code_distance")),
                fmt(_median(ev, "scale.ref.physical_qubits_per_logical")),
                fmt(_median(ev, "scale.ref.cost_per_logical_qubit", "USD"), "USD"),
                _law(laws, "physical", "control_channels"),
                _law(laws, "physical", "calibration_parameters"),
            ]
        )
    headers = [
        "architecture",
        "variants",
        "P(credible)",
        "failing at reference scale (closest variant)",
        "max res. exp.",
        "d",
        "phys./logical",
        "cost/logical",
        "control lines law",
        "calibration law",
    ]
    return table(headers, rows)


def target_fronts_section(
    evaluations: Sequence[CandidateEvaluation],
    target_objectives: dict[str, Sequence[Objective]],
    feasibility_probability: float | None,
    *,
    max_listed: int = 8,
) -> str:
    """Non-dominated designs under each optimisation target (never a single winner).

    Designs differing only in code distance are merged for targets whose objectives
    do not depend on it. If no design is feasible for a target, the designs with the
    highest P(feasible) are listed instead of an unconstrained front (whose at-scale
    objectives would be undefined).
    """
    from alphaqchip.optimization.objectives import objective_matrix
    from alphaqchip.optimization.pareto import pareto_mask

    level = feasibility_probability or 1.0
    lines = [
        "",
        "Designs per optimisation target (best isolated qubit / best logical qubit / best",
        f"scalable architecture; feasible = P(all hard constraints of the target) >= {level:.2f}):",
    ]
    for target, objectives in target_objectives.items():
        primary_objectives = [o for o in objectives if o.role == "primary"]
        uses_distance = any(o.quantity.startswith("qec.") for o in primary_objectives)

        def label(ev: CandidateEvaluation, uses_distance: bool = uses_distance) -> str:
            d = ev.outputs.get("qec.code_distance")
            suffix = f" (d={int(d.value)})" if uses_distance and d is not None else ""
            return ev.candidate_name[:56] + suffix

        probability = [ev.target_feasibility.get(target, 0.0) for ev in evaluations]
        feasible = [i for i, p in enumerate(probability) if p >= level]
        lines.append(f"  {target}: {len(feasible)}/{len(evaluations)} evaluations feasible")
        if feasible:
            F = objective_matrix([evaluations[i] for i in feasible], primary_objectives)
            members = [i for i, m in zip(feasible, pareto_mask(F), strict=True) if m]
            names = list(dict.fromkeys(label(evaluations[i]) for i in members))
            lines += [f"    non-dominated: {n}" for n in names[:max_listed]]
        else:
            best: dict[str, float] = {}
            for i in sorted(range(len(evaluations)), key=lambda i: -probability[i]):
                best.setdefault(label(evaluations[i]), probability[i])
            top = list(best.items())[:3]
            if top and top[0][1] > 0:
                lines += [f"    closest to feasible: {n} (P = {p:.2f})" for n, p in top]
            else:
                lines.append("    every design has P(feasible) = 0 under this target")
        if feasible and len(names) > max_listed:
            lines.append(f"    ... {len(names) - max_listed} more")
    return "\n".join(lines)


def architecture_class_summary(
    evaluations: Sequence[CandidateEvaluation],
    target_objectives: dict[str, Sequence[Objective]],
    feasibility_probability: float | None,
) -> dict[str, Any] | None:
    """Homogeneous vs heterogeneous designs under each target, as data (None if only one
    class was evaluated). Heterogeneous: two or more platforms share the cell functions
    (memory, processor, readout, initialisation, coupler); the module interconnect is not
    counted. Per target: feasible designs per class, the class make-up of the
    non-dominated set of all feasible designs, the best design of each class for every
    primary objective, and, when nothing is feasible, each class's design nearest to the
    QEC threshold (median p_eff / threshold).
    """
    from alphaqchip.optimization.objectives import objective_matrix
    from alphaqchip.optimization.pareto import pareto_mask

    unique = list({ev.candidate_id: ev for ev in evaluations}.values())
    classes = {
        "homogeneous": [ev for ev in unique if not ev.heterogeneous],
        "heterogeneous": [ev for ev in unique if ev.heterogeneous],
    }
    if not all(classes.values()):
        return None
    level = feasibility_probability or 1.0
    summary: dict[str, Any] = {
        "designs": {name: len(evs) for name, evs in classes.items()},
        "targets": {},
    }
    for target, objectives in target_objectives.items():
        primary_objectives = [o for o in objectives if o.role == "primary"]
        feasible = {
            name: [ev for ev in evs if ev.target_feasibility.get(target, 0.0) >= level]
            for name, evs in classes.items()
        }
        entry: dict[str, Any] = {"feasible": {n: len(e) for n, e in feasible.items()}}
        pool = feasible["homogeneous"] + feasible["heterogeneous"]
        if pool:
            mask = pareto_mask(objective_matrix(pool, primary_objectives))
            members = [ev for ev, m in zip(pool, mask, strict=True) if m]
            n_het = sum(ev.heterogeneous for ev in members)
            entry["front"] = {"homogeneous": len(members) - n_het, "heterogeneous": n_het}
            best: dict[str, dict[str, Any]] = {}
            for o in primary_objectives:
                best[o.name] = {"direction": o.direction.value, "statistic": o.statistic}
                for name in classes:
                    evs = feasible[name]
                    values = np.array([o.value(ev) for ev in evs])
                    scores = o.transform(values)
                    if not evs or not np.any(np.isfinite(scores)):
                        best[o.name][name] = None
                        continue
                    i = int(np.argmin(scores))
                    best[o.name][name] = {
                        "value": float(values[i]),
                        "unit": o.unit,
                        "design": evs[i].candidate_name,
                    }
            entry["best"] = best
        else:
            nearest: dict[str, Any] = {}
            for name, evs in classes.items():
                top = max(evs, key=lambda ev: ev.target_feasibility.get(target, 0.0))
                p_top = top.target_feasibility.get(target, 0.0)
                if p_top > 0:
                    nearest[name] = {"design": top.candidate_name, "probability": p_top}
                    continue
                ratio = [_median(ev, "qec.p_eff_over_threshold") for ev in evs]
                i = int(np.nanargmin(ratio)) if np.any(np.isfinite(ratio)) else 0
                nearest[name] = {
                    "design": evs[i].candidate_name,
                    "probability": 0.0,
                    "p_eff_over_threshold": float(ratio[i]),
                }
            entry["nearest"] = nearest
        summary["targets"][target] = entry
    return summary


def architecture_class_section(
    evaluations: Sequence[CandidateEvaluation],
    target_objectives: dict[str, Sequence[Objective]],
    feasibility_probability: float | None,
    *,
    caveats: Sequence[str] = (),
) -> str:
    """Text form of :func:`architecture_class_summary` (never a single winner)."""
    summary = architecture_class_summary(evaluations, target_objectives, feasibility_probability)
    if summary is None:
        return ""
    designs = summary["designs"]
    lines = [
        "",
        f"Homogeneous vs heterogeneous designs ({sum(designs.values())} distinct designs "
        f"evaluated: {designs['homogeneous']} homogeneous, {designs['heterogeneous']} "
        "heterogeneous;",
        "heterogeneous = two or more platforms share the cell functions; module interconnect "
        "not counted):",
    ]
    if caveats:
        lines.append(
            "  CAUTION - requirement-exploration variables open to one class only bias this "
            "comparison:"
        )
        lines += [f"    {c}" for c in caveats]
    for target, entry in summary["targets"].items():
        f = entry["feasible"]
        lines.append(
            f"  {target}: feasible {f['homogeneous']}/{designs['homogeneous']} homogeneous, "
            f"{f['heterogeneous']}/{designs['heterogeneous']} heterogeneous"
        )
        if "nearest" in entry:
            for name, near in entry["nearest"].items():
                if near["probability"] > 0:
                    lines.append(
                        f"    closest {name}: {near['design'][:64]} (P = {near['probability']:.2f})"
                    )
                else:
                    lines.append(
                        f"    {name}: P = 0 for all; nearest to threshold: "
                        f"{near['design'][:64]} "
                        f"(p_eff / threshold = {fmt(near['p_eff_over_threshold'])})"
                    )
            continue
        front = entry["front"]
        n_hom, n_het = front["homogeneous"], front["heterogeneous"]
        if n_het and n_hom:
            verdict = "both classes"
        else:
            verdict = "heterogeneous designs only" if n_het else "homogeneous designs only"
        lines.append(
            f"    non-dominated set: {verdict} ({n_hom} homogeneous, {n_het} heterogeneous)"
        )
        rows = []
        for name, best in entry["best"].items():
            row = [f"{name} ({best['direction']}, {best['statistic']})"]
            for cls in ("homogeneous", "heterogeneous"):
                b = best[cls]
                row.append(
                    "-" if b is None else f"{fmt(b['value'], b['unit'])}  {b['design'][:56]}"
                )
            rows.append(row)
        body = table(["primary objective", "best homogeneous", "best heterogeneous"], rows)
        lines += ["    " + line for line in body.splitlines()]
    return "\n".join(lines)


def invalid_genomes_section(
    points: Sequence[Any], resampled: Mapping[str, int] | None = None
) -> str:
    """Proposals that could not be built, grouped by reason (numbers masked): those
    redrawn before evaluation (``resampled``) and those evaluated as invalid."""
    import re
    from collections import Counter

    number = r"(?<![\w.])\d+(\.\d+)?(e[-+]?\d+)?(?!\w)"  # not '4H', 'v1'

    def mask(reason: str | None) -> str:
        return re.sub(number, "#", reason or "unknown reason")

    counts: Counter[str] = Counter()
    invalid = [getattr(p, "reason", None) for p in points if p.candidate_id == "invalid"]
    counts.update(mask(r) for r in invalid)
    for reason, n in (resampled or {}).items():
        counts[mask(reason)] += n
    if not counts:
        return ""
    n_resampled = sum((resampled or {}).values())
    lines = [
        "",
        f"Rejected combinations ({n_resampled + len(invalid)} proposals could not be built: "
        f"{n_resampled} redrawn before evaluation, {len(invalid)} evaluated as invalid):",
    ]
    lines += [f"  {n:5d} x {reason}" for reason, n in counts.most_common()]
    return "\n".join(lines)
