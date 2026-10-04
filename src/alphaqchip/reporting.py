"""Plain-text reports and optional matplotlib plots.

Every report and figure that contains toy-derived numbers carries the banner
``TOY / NOT EXPERIMENTAL DATA``. Reports present trade-offs; they never declare
a single architecture "the winner".
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from pathlib import Path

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
