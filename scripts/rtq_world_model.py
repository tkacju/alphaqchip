#!/usr/bin/env python
"""Validate and render the room-temperature ququart world model (OODA graph).

    PYTHONPATH=src python scripts/rtq_world_model.py

Checks:
- node and edge types;
- dangling references;
- one status per claim from the allowed set;
- experiments are "proposed";
- every claim is touched by evidence or calculation;
- every experiment tests something;
- every calculation cites an existing data file;
- every evidence node cites a source in evidence_matrix.yaml.

Writes:
- docs/rt_ququart/figures/fig7_world_model.png;
- a status summary on stdout.
"""

from __future__ import annotations

import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yaml

DOC = Path("docs/rt_ququart")
NODE_TYPES = ["evidence", "calculation", "assumption", "uncertainty", "failure_mode", "claim",
              "subsystem", "experiment", "decision"]
EDGE_TYPES = {"supports": "#1baf7a", "contradicts": "#e34948", "requires": "#52514e",
              "constrains": "#eda100", "tests": "#2a78d6"}
CLAIM_STATUS = {"demonstrated_here": "#1baf7a", "demonstrated_elsewhere": "#7fd3b4",
                "supported_by_calculation": "#2a78d6", "proposed": "#eda100",
                "contradicted": "#e34948"}
TYPE_COLOUR = {"evidence": "#8a8984", "calculation": "#6250d6", "assumption": "#c9c8c3",
               "uncertainty": "#e87ba4", "failure_mode": "#eb6834", "subsystem": "#52514e",
               "experiment": "#2a78d6", "decision": "#0b0b0b"}


def validate(model: dict, sources: set[str]) -> list[str]:
    errors = []
    ids = {n["id"] for n in model["nodes"]}
    if len(ids) != len(model["nodes"]):
        errors.append("duplicate node ids")
    for n in model["nodes"]:
        if n["type"] not in NODE_TYPES:
            errors.append(f"{n['id']}: bad type {n['type']}")
        if n["type"] == "claim" and n.get("status") not in CLAIM_STATUS:
            errors.append(f"{n['id']}: claim status {n.get('status')}")
        if n["type"] == "experiment" and n.get("status") != "proposed":
            errors.append(f"{n['id']}: experiments must be 'proposed'")
        if n["type"] == "calculation" and not (DOC / n.get("file", "?")).exists():
            errors.append(f"{n['id']}: missing data file {n.get('file')}")
        if n["type"] == "evidence" and n.get("source") not in sources:
            errors.append(f"{n['id']}: source {n.get('source')} not in the evidence matrix")
        if n["type"] == "decision" and n.get("reversibility") not in ("Reversible",
                                                                       "Hard to Reverse"):
            errors.append(f"{n['id']}: decision without a reversibility label")
    touched = defaultdict(set)
    for a, et, b in model["edges"]:
        if et not in EDGE_TYPES:
            errors.append(f"edge {a} {et} {b}: bad type")
        for x in (a, b):
            if x not in ids:
                errors.append(f"edge {a} {et} {b}: unknown node {x}")
        touched[b].add((a, et))
        touched[a].add((b, et + "_out"))
    types = {n["id"]: n["type"] for n in model["nodes"]}
    for n in model["nodes"]:
        if n["type"] == "claim" and not any(types.get(s) in ("evidence", "calculation")
                                            for s, _ in touched[n["id"]]):
            errors.append(f"{n['id']}: claim without evidence or calculation")
        if n["type"] == "experiment" and not any(e == "tests_out"
                                                 for _, e in touched[n["id"]]):
            errors.append(f"{n['id']}: experiment tests nothing")
    return errors


def render(model: dict, out: Path) -> None:
    cols = {t: i for i, t in enumerate(NODE_TYPES)}
    by_type = defaultdict(list)
    for n in model["nodes"]:
        by_type[n["type"]].append(n)
    pos = {}
    for t, nodes in by_type.items():
        k = len(nodes)
        for i, n in enumerate(nodes):
            pos[n["id"]] = (cols[t] * 1.55, (k - 1) / 2 - i)
    fig, ax = plt.subplots(figsize=(17, 12.5))
    for a, et, b in model["edges"]:
        (x0, y0), (x1, y1) = pos[a], pos[b]
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops={"arrowstyle": "-|>", "color": EDGE_TYPES[et], "lw": 0.7,
                                "alpha": 0.55, "shrinkA": 9, "shrinkB": 9,
                                "connectionstyle": "arc3,rad=0.08"})
    for n in model["nodes"]:
        x, y = pos[n["id"]]
        colour = (CLAIM_STATUS[n["status"]] if n["type"] == "claim"
                  else TYPE_COLOUR[n["type"]])
        ax.scatter([x], [y], s=210, color=colour, edgecolor="white", zorder=3)
        ax.text(x + 0.11, y, n["id"], fontsize=7.2, va="center", zorder=4, color="#0b0b0b")
    for t, i in cols.items():
        ax.text(i * 1.55, max(p[1] for p in pos.values()) + 1.4, t.replace("_", " "),
                ha="center", fontsize=9, fontweight="bold", color="#52514e")
    handles = [plt.Line2D([], [], color=c, lw=2, label=e) for e, c in EDGE_TYPES.items()]
    handles += [plt.Line2D([], [], marker="o", ls="", color=c,
                           label="claim: " + s.replace("_", " "))
                for s, c in CLAIM_STATUS.items()]
    ax.legend(handles=handles, loc="lower center", ncol=5, fontsize=8, frameon=False,
              bbox_to_anchor=(0.5, -0.06))
    ax.set_axis_off()
    ax.set_title("World model of the room-temperature ququart question (nodes by type; "
                 "edge colour = relation; claim colour = status)", fontsize=11,
                 fontweight="bold", loc="left", pad=34)
    fig.tight_layout()
    fig.savefig(out, dpi=180)
    plt.close(fig)


def main() -> None:
    model = yaml.safe_load((DOC / "world_model.yaml").read_text())
    ev = yaml.safe_load((DOC / "evidence_matrix.yaml").read_text())
    sources = {s["id"] for s in ev["sources"]}
    errors = validate(model, sources)
    counts = Counter(n["type"] for n in model["nodes"])
    claims = Counter(n["status"] for n in model["nodes"] if n["type"] == "claim")
    print("nodes:", dict(counts), "edges:", len(model["edges"]))
    print("claims by status:", dict(claims))
    print("edges by type:", dict(Counter(e[1] for e in model["edges"])))
    if errors:
        print("VALIDATION ERRORS:")
        for e in errors:
            print("  -", e)
        sys.exit(1)
    (DOC / "figures").mkdir(parents=True, exist_ok=True)
    render(model, DOC / "figures" / "fig7_world_model.png")
    print("valid; figure written")


if __name__ == "__main__":
    main()
