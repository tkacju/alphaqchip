#!/usr/bin/env python
"""Toy surface-code law versus circuit-level QEC (Stim + PyMatching) for chosen designs.

For each design: the toy collapse (p_eff against the fixed 1 % threshold) and
the circuit-level calibration of its own noise mix:
- the threshold scale (> 1: below threshold by that factor; < 1: every error
  rate must shrink by that factor);
- the fitted law (A, p_th);
- simulated logical error per round of the design itself at d = 3, 5, 7;
- the distance needed for 1e-6 per round.

Needs the `qec` extra. TOY inputs stay toy.

    python scripts/circuit_qec_comparison.py
    python scripts/circuit_qec_comparison.py --designs diamond/nv_literature sic/sic_vsi
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.architectures import build_candidate
from alphaqchip.architectures.base import Override
from alphaqchip.config import load_architecture, load_config
from alphaqchip.workflows.evaluate_candidate import build_pipeline

LIBRARY = "heterogeneous/role_library"
DEFAULT_DESIGNS: dict[str, tuple[str, dict[str, Any]]] = {
    "NV, literature values": ("diamond/nv_literature", {}),
    "NV, toy seed": ("diamond/nv_like", {}),
    "SiC V_Si, toy": ("sic/sic_vsi", {}),
    "15N@C60, toy": ("fullerene/full_15n_c60", {}),
    "molecular spin, toy": ("molecular_spin/generic_s_half", {}),
    "fullerene + SiC hybrid, toy": ("hybrid/fullerene_sic", {}),
    "hetero: diamond + fullerene readout, toy": (
        LIBRARY,
        {
            "roles.memory": "diamond.electron",
            "roles.processor": "diamond",
            "roles.readout": "fullerene",
            "roles.initialization": "diamond",
            "roles.interconnect": "diamond",
            "interface.distance": Override(2.0, unit="nm"),
        },
    ),
    "hetero: requirement example, toy": (LIBRARY, {}),
    "superconducting transmon reference (cryogenic), toy": (
        "reference/superconducting_transmon",
        {},
    ),
}


def median(ev: Any, key: str) -> float:
    est = ev.outputs.get(key)
    return float("nan") if est is None else est.statistic("median")


def compare(designs: dict[str, tuple[str, dict[str, Any]]], n_samples: int) -> list[dict[str, Any]]:
    toy_cfg, _ = load_config([])
    circuit_cfg, _ = load_config(["physics=circuit"])
    toy = build_pipeline(toy_cfg.physics, toy_cfg.cost, toy_cfg.scaling)
    circuit = build_pipeline(circuit_cfg.physics, circuit_cfg.cost, circuit_cfg.scaling)
    rows = []
    for label, (option, raw) in designs.items():
        overrides = {k: v if isinstance(v, Override) else Override(v) for k, v in raw.items()}
        cand = build_candidate(load_architecture(option), overrides=overrides or None)
        ev_toy = toy.evaluate(cand, n_samples=n_samples, seed=1)
        start = time.perf_counter()
        ev = circuit.evaluate(cand, n_samples=n_samples, seed=1)
        seconds = time.perf_counter() - start
        diag = next(
            (
                r.diagnostics.get("circuit_qec", {})
                for r in ev.results
                if "circuit_qec" in r.diagnostics
            ),
            {},
        )
        rows.append(
            {
                "design": label,
                "option": option,
                "p_eff": median(ev_toy, "noise.p_eff"),
                "toy_over_threshold": median(ev_toy, "qec.p_eff_over_threshold"),
                "toy_required_distance": median(ev_toy, "qec.required_distance"),
                "threshold_scale": median(ev, "qec.circuit.threshold_scale"),
                "fit_threshold": median(ev, "qec.circuit.threshold"),
                "fit_prefactor": median(ev, "qec.circuit.prefactor"),
                "circuit_over_threshold": median(ev, "qec.p_eff_over_threshold"),
                "circuit_required_distance": median(ev, "qec.required_distance"),
                "p_L_d3": median(ev, "qec.circuit.logical_error_d3"),
                "p_L_d5": median(ev, "qec.circuit.logical_error_d5"),
                "p_L_d7": median(ev, "qec.circuit.logical_error_d7"),
                "flags": [f for f in ev.flags if f.startswith("circuit-level")],
                "seconds": seconds,
                "contains_toy": ev.contains_toy,
                "diagnostics": diag,
            }
        )
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--designs", nargs="*", help="architecture options (default: a fixed set)")
    parser.add_argument("--samples", type=int, default=256)
    parser.add_argument("--out", default="results/qec/circuit_qec_comparison.json")
    args = parser.parse_args(argv)
    designs = {option: (option, {}) for option in args.designs} if args.designs else DEFAULT_DESIGNS
    rows = compare(designs, args.samples)
    header = (
        f"{'design':52s} {'p_eff':>7s} {'toy x thr':>9s} {'circuit scale':>13s} "
        f"{'fit p_th':>9s} {'fit A':>7s} {'p_L d3':>8s} {'p_L d5':>8s} {'p_L d7':>8s} "
        f"{'d(1e-6)':>7s}"
    )
    print(header)
    for r in rows:
        d_req = r["circuit_required_distance"]
        print(
            f"{r['design'][:52]:52s} {r['p_eff']:7.3g} {r['toy_over_threshold']:9.3g} "
            f"{r['threshold_scale']:13.3g} {r['fit_threshold']:9.3g} {r['fit_prefactor']:7.3g} "
            f"{r['p_L_d3']:8.3g} {r['p_L_d5']:8.3g} {r['p_L_d7']:8.3g} "
            f"{'-' if np.isnan(d_req) else int(d_req):>7}"
        )
    for r in rows:
        for flag in r["flags"]:
            print(f"  {r['design'][:40]}: {flag}")
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=2, default=str))
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
