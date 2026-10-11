"""Scientific verification gate (research-program Phase 7).

The criteria and thresholds live in ``configs/verification/gate_v<k>.yaml``, written before any
platform was scored. This module only applies them. A result always records the gate version it
was scored with, and nothing here can loosen a threshold.

**Statuses:** pass, conditional, fail and insufficient_evidence, each with its reason. A design
becomes a build candidate only if all five QEC criteria pass and no device screen fails.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

_ROOT = Path(__file__).resolve().parents[3]


def load_gate(version: int = 1) -> dict[str, Any]:
    path = _ROOT / "configs" / "verification" / f"gate_v{version}.yaml"
    with path.open() as fh:
        gate: dict[str, Any] = yaml.safe_load(fh)
    if gate.get("version") != version:
        raise ValueError(f"{path}: version field {gate.get('version')} != {version}")
    return gate


@dataclass
class Verdict:
    criterion: str
    status: str
    reason: str
    numbers: dict[str, Any] = field(default_factory=dict)


@dataclass
class SetResult:
    """What a parameter set ('realistic' or 'bound') produced for one design."""

    eps_prep: float
    eps_round: float
    eps_round_upper: float
    saturated: bool
    round_time_s: float
    baseline_best: float  # best demonstrated physical memory over round_time_s (central value)
    baseline_best_weakest: float  # its 1-sigma-weaker version
    baseline_other: dict[str, float] = field(default_factory=dict)
    readout_provenance: str = "measured"  # measured | transferred | what-if | unknown
    encoding_provenance: str = "measured"
    eps_round_d5: float | None = None
    eps_round_d3: float | None = None
    d5_layout: str = "specified"  # specified | not_specified | unknown_interface


def score(
    realistic: SetResult | None,
    bound: SetResult | None,
    version: int = 1,
    decoder_latency_s: float = 1e-5,
) -> dict[str, Any]:
    """Apply the gate to one design. ``realistic`` may be None (no realistic evaluation possible,
    e.g. an indispensable operation has no demonstrated mechanism)."""
    gate = load_gate(version)
    th1 = gate["criteria"]["C1_initialization"]["threshold"]
    th2 = gate["criteria"]["C2_repeated_stabilizers"]["threshold"]
    v: list[Verdict] = []

    def missing(res: SetResult | None, kind: str) -> bool:
        return res is None or getattr(res, kind) == "unknown"

    # C1
    if missing(realistic, "encoding_provenance") and missing(bound, "encoding_provenance"):
        v.append(Verdict("C1", "insufficient_evidence", "encoding operations without provenance"))
    elif (
        realistic is not None
        and realistic.eps_prep < th1
        and realistic.encoding_provenance in ("measured", "transferred")
    ):
        v.append(
            Verdict(
                "C1",
                "pass",
                f"realistic eps_prep {realistic.eps_prep:.3g} < {th1}",
                {"eps_prep": realistic.eps_prep},
            )
        )
    elif bound is not None and bound.eps_prep < th1:
        v.append(
            Verdict(
                "C1",
                "conditional",
                f"only the bound set reaches eps_prep {bound.eps_prep:.3g} < {th1}",
                {"eps_prep_bound": bound.eps_prep},
            )
        )
    else:
        val = bound.eps_prep if bound is not None else float("nan")
        v.append(
            Verdict("C1", "fail", f"bound eps_prep {val:.3g} >= {th1}", {"eps_prep_bound": val})
        )

    # C2
    if missing(realistic, "readout_provenance") and (
        bound is None or bound.readout_provenance == "unknown"
    ):
        v.append(
            Verdict(
                "C2",
                "insufficient_evidence",
                "no demonstrated single-shot syndrome readout at the operating temperature",
            )
        )
    elif (
        realistic is not None
        and realistic.eps_round < th2
        and realistic.readout_provenance == "measured"
    ):
        v.append(
            Verdict(
                "C2",
                "pass",
                f"realistic eps_round {realistic.eps_round:.3g} < {th2}",
                {"eps_round": realistic.eps_round},
            )
        )
    elif bound is not None and bound.eps_round < th2:
        v.append(
            Verdict(
                "C2",
                "conditional",
                f"only the bound set: eps_round {bound.eps_round:.3g} < {th2}",
                {"eps_round_bound": bound.eps_round},
            )
        )
    else:
        val = bound.eps_round if bound is not None else float("nan")
        v.append(
            Verdict(
                "C2",
                "fail",
                f"bound eps_round {val:.3g} >= {th2}"
                + (" (saturated)" if bound is not None and bound.saturated else ""),
                {"eps_round_bound": val},
            )
        )

    # C3
    rt = realistic.round_time_s if realistic is not None else (bound.round_time_s if bound else 0.0)
    if decoder_latency_s < rt:
        v.append(
            Verdict(
                "C3",
                "pass",
                f"lookup/matching latency {decoder_latency_s:g} s < round "
                f"{rt:.3g} s; corrections are Pauli-frame updates",
            )
        )
    else:
        v.append(Verdict("C3", "fail", "decoder slower than a round"))

    # C4
    if realistic is not None and realistic.eps_round_upper < realistic.baseline_best:
        v.append(
            Verdict(
                "C4",
                "pass",
                "realistic upper bound below the best physical memory",
                {"eps_round_upper": realistic.eps_round_upper, "baseline": realistic.baseline_best},
            )
        )
    elif bound is not None and bound.eps_round_upper < bound.baseline_best_weakest:
        v.append(
            Verdict(
                "C4",
                "conditional",
                "only the bound set beats (the weakest version of) the best physical memory",
                {
                    "eps_round_upper_bound": bound.eps_round_upper,
                    "baseline_weakest": bound.baseline_best_weakest,
                },
            )
        )
    else:
        nums: dict[str, Any] = {}
        if bound is not None:
            nums = {
                "eps_round_upper_bound": bound.eps_round_upper,
                "baseline_weakest": bound.baseline_best_weakest,
                **bound.baseline_other,
            }
        v.append(
            Verdict(
                "C4",
                "fail",
                "the bound set does not beat even the weakest version of "
                "the best demonstrated physical memory over the same time",
                nums,
            )
        )

    # C5
    def c5(res: SetResult | None) -> str | None:
        if res is None or res.eps_round_d5 is None or res.eps_round_d3 is None:
            return None
        return "down" if res.eps_round_d5 < res.eps_round_d3 else "up"

    ref = realistic if realistic is not None else bound
    lay = ref.d5_layout if ref is not None else "not_specified"
    if lay == "unknown_interface":
        v.append(
            Verdict(
                "C5",
                "insufficient_evidence",
                "the d = 5 layout needs an interface of unknown provenance",
            )
        )
    elif lay == "not_specified":
        v.append(Verdict("C5", "fail", "no physically specified d = 5 layout"))
    elif c5(realistic) == "down":
        v.append(Verdict("C5", "pass", "realistic eps_round(d=5) < eps_round(d=3)"))
    elif c5(bound) == "down":
        v.append(Verdict("C5", "conditional", "only the bound set scales down with distance"))
    else:
        nums = {}
        if bound is not None:
            nums = {
                "eps_round_d3_bound": bound.eps_round_d3,
                "eps_round_d5_bound": bound.eps_round_d5,
            }
        v.append(
            Verdict(
                "C5",
                "fail",
                "logical error does not fall from d = 3 to d = 5 even in the bound set",
                nums,
            )
        )

    statuses = [x.status for x in v]
    return {
        "gate_version": version,
        "criteria": [vars(x) for x in v],
        "build_candidate": all(s == "pass" for s in statuses),
        "claims": {
            "threshold_crossing": None,  # filled by the caller (needs the per-round data error)
            "below_threshold_scaling": statuses[4] == "pass",
            "break_even": statuses[3] == "pass",
            "fault_tolerant_computation": False,
        },
    }
