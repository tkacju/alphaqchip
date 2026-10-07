#!/usr/bin/env python
"""Aspect-by-design status matrix of several designs (see alphaqchip.dossier).

    python scripts/dossier_matrix.py
    python scripts/dossier_matrix.py --circuit \
        --designs fullerene/n15_c60_literature diamond/nv_literature

Cells: S sourced, C computed, D design, H heuristic, T toy, M missing, - n/a.
Critical aspects are marked with *. The last row is the end-to-end score.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from alphaqchip.architectures import build_candidate
from alphaqchip.config import load_architecture, load_config
from alphaqchip.dossier import REGISTRY, Status, assess, score
from alphaqchip.workflows.evaluate_candidate import build_pipeline

LETTER = {
    Status.SOURCED: "S",
    Status.COMPUTED: "C",
    Status.DESIGN: "D",
    Status.HEURISTIC: "H",
    Status.TOY: "T",
    Status.MISSING: "M",
    Status.NA: "-",
}
DEFAULT = (
    "fullerene/full_15n_c60",
    "fullerene/n15_c60_literature",
    "diamond/nv_like",
    "diamond/nv_literature",
    "sic/sic_vsi",
    "molecular_spin/generic_s_half",
    "heterogeneous/role_library",
)


def matrix(designs: list[str], circuit: bool, samples: int) -> str:
    cfg, _ = load_config(["physics=circuit"] if circuit else [])
    pipeline = build_pipeline(cfg.physics, cfg.cost, cfg.scaling)
    columns = {}
    for option in designs:
        cand = build_candidate(load_architecture(option))
        columns[option] = assess(cand, pipeline.evaluate(cand, n_samples=samples, seed=cfg.seed))
    short = [d.split("/")[-1] for d in designs]
    lines = [
        "| aspect | " + " | ".join(short) + " |",
        "|---|" + "---|" * len(designs),
    ]
    for i, aspect in enumerate(REGISTRY):
        mark = "*" if aspect.critical else ""
        cells = [LETTER[columns[d][i].status] for d in designs]
        lines.append(
            f"| {aspect.layer.split()[0]}. {aspect.title}{mark} | " + " | ".join(cells) + " |"
        )
    scores = [score(columns[d]) for d in designs]
    lines.append(
        "| **end-to-end score (critical S/C/D)** | "
        + " | ".join(f"{s.good}/{s.critical}" for s in scores)
        + " |"
    )
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--designs", nargs="*", default=list(DEFAULT))
    parser.add_argument("--circuit", action="store_true", help="circuit-level QEC (Stim)")
    parser.add_argument("--samples", type=int, default=128)
    parser.add_argument("--out", default="results/dossier/matrix.md")
    args = parser.parse_args(argv)
    text = matrix(args.designs, args.circuit, args.samples)
    print(text)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
