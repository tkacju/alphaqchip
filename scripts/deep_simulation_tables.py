#!/usr/bin/env python
"""Render results/deep_simulation/{device,qec}.json as markdown tables (tables.md).

python scripts/deep_simulation_tables.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "deep_simulation"
BUDGET = 0.0023823004324442505


def e(x: float | None) -> str:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "-"
    if abs(x) < 1e-12:
        return "< 1e-12"
    if abs(x) >= 0.01:
        return f"{x:.3f}"
    return f"{x:.1e}"


def table(head: list[str], rows: list[list[Any]]) -> str:
    out = ["| " + " | ".join(head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def min_zfs(rows: list[dict[str, Any]], target: float) -> float | None:
    """Smallest D' (MHz) at which the best pulse reaches ``target`` (log-log interpolation)."""
    best: dict[float, float] = {}
    for r in rows:
        z = r["zfs_MHz"]
        best[z] = min(best.get(z, 1.0), r["infidelity"])
    pts = sorted((z, v) for z, v in best.items() if z > 0)
    prev = None
    for z, v in pts:
        if v <= target:
            if prev is None:
                return z
            z0, v0 = prev
            t = (math.log(target) - math.log(v0)) / (math.log(v) - math.log(v0))
            return math.exp(math.log(z0) + t * (math.log(z) - math.log(z0)))
        prev = (z, v)
    return None


def device_tables(dev: dict[str, Any]) -> list[str]:
    md: list[str] = []
    a = dev["A"]["rows"]
    zfs = sorted({r["zfs_MHz"] for r in a})
    durs = sorted({r["duration_ns"] for r in a})
    md.append("## A. Selective control of the S = 3/2 electron\n")
    md.append(dev["A"]["what"] + ".\n")
    for enc in ("inner", "outer"):
        for gate in ("X/2", "X"):
            md.append(f"**{enc} encoding, {gate}: best of square / Gaussian / Gaussian+DRAG**\n")
            rows = []
            for dur in durs:
                row = [f"{dur:g} ns"]
                for z in zfs:
                    vals = [
                        r["infidelity"]
                        for r in a
                        if r["encoding"] == enc
                        and r["gate"] == gate
                        and r["duration_ns"] == dur
                        and r["zfs_MHz"] == z
                    ]
                    row.append(e(min(vals)))
                rows.append(row)
            md.append(table(["pulse"] + [f"D' {z:g} MHz" for z in zfs], rows) + "\n")
    rows = []
    for enc in ("inner", "outer"):
        for gate in ("X/2", "X"):
            for dur in durs:
                sub = [
                    r
                    for r in a
                    if r["encoding"] == enc and r["gate"] == gate and r["duration_ns"] == dur
                ]
                rows.append(
                    [enc, gate, f"{dur:g}"] + [e(min_zfs(sub, t)) for t in (BUDGET, 1e-3, 1e-4)]
                )
    md.append("**Smallest static splitting D' (MHz) for a given gate error**\n")
    md.append(
        table(["encoding", "gate", "pulse (ns)", "<= 0.24 %", "<= 1e-3", "<= 1e-4"], rows) + "\n"
    )

    b = dev["B"]
    md.append(f"## B. The 15N state (D' = {b['zfs_MHz']:g} MHz, 80 ns Gaussian+DRAG)\n")
    md.append(b["what"] + ".\n")
    md.append(
        table(
            ["encoding", "gate", "drive", "case", "error", "leakage"],
            [
                [
                    r["encoding"],
                    r["gate"],
                    r["drive"],
                    r.get("nuclear_state") or f"lines shifted {r['line_shift_MHz']:+g} MHz",
                    e(r["infidelity"]),
                    e(r["leakage"]),
                ]
                for r in b["rows"]
            ],
        )
        + "\n"
    )

    c = dev["C"]
    md.append("## C. Always-on couplings to the other molecules during single-qubit pulses\n")
    md.append(
        c["what"] + f". Offset distribution: nearest-neighbour J {c['J_nn_MHz']:.3f} MHz, standard "
        f"deviation {c['offset_std_MHz']:.2f} MHz, largest {c['offset_max_MHz']:.1f} MHz.\n"
    )
    rabis = sorted({r["rabi_MHz"] for r in c["rows"]})
    rows = []
    for gate in ("X/2", "X"):
        for pulse in ("square", "gaussian", "corpse"):
            sub = {r["rabi_MHz"]: r for r in c["rows"] if r["gate"] == gate and r["pulse"] == pulse}
            rows.append([gate, pulse] + [e(sub[x]["mean_error"]) for x in rabis])
    md.append(table(["gate", "pulse"] + [f"{x:g} MHz" for x in rabis], rows) + "\n")
    md.append("(peak Rabi frequency of a two-level transition; mean error over the offsets)\n")

    d = dev["D"]
    md.append(
        f"## D. CZ between neighbouring molecules (J = {d['J_MHz']:.3f} MHz, "
        f"model t = {d['t_model_ns']:.2f} ns)\n"
    )
    md.append(d["what"] + ".\n")
    md.append(
        table(
            [
                "Delta/J",
                "encoding",
                "D' (MHz)",
                "error at 1/2J",
                "leakage",
                "best error",
                "at t / t_model",
            ],
            [
                [
                    f"{r['detuning_over_J']:g}",
                    r["encoding"],
                    f"{r['zfs_MHz']:g}",
                    e(r["error_at_1/2J"]),
                    e(r["leakage_at_1/2J"]),
                    e(r["best_error"]),
                    f"{r['best_t_over_model']:.4f}",
                ]
                for r in d["rows"]
            ],
        )
        + "\n"
    )
    md.append("**Lindblad (R4: Delta = 10 J, D' = 1 GHz, T1 and partner-flip dephasing)**\n")
    md.append(
        table(
            ["encoding", "f_rank1", "infidelity", "leakage", "model r_CZ"],
            [
                [
                    r["encoding"],
                    f"{r['f_rank1']:g}",
                    e(r["infidelity"]),
                    e(r["leakage"]),
                    e(r["model_r_cz"]),
                ]
                for r in d["lindblad"]
            ],
        )
        + "\n"
    )

    ee = dev["E"]
    md.append("## E. Couplings a CZ layer and the echo cannot remove\n")
    md.append(ee["what"] + ".\n")
    md.append(
        table(
            ["neighbour", "offset", "J (MHz)", "phase per CZ layer (rad)", "phase per round (rad)"],
            [
                [
                    s["neighbour"],
                    f"({s['offset'][0]},{s['offset'][1]})",
                    f"{s['J_MHz']:.3f}",
                    f"{s['conditional_phase_per_CZ_layer_rad']:.2f}",
                    f"{s['conditional_phase_per_round_rad']:.2f}",
                ]
                for s in ee["shells"]
            ],
        )
        + "\n"
    )
    key = f"field_range_across_d{ee['patch_distance']}_patch_mT"
    md.append(
        table(
            [
                "gradient along",
                "equal-frequency pair",
                "distance (nm)",
                "J (MHz)",
                "ZZ phase / round (rad)",
                "exchange angle / round, spin 1/2 / inner (rad)",
                "gradient (mT/nm)",
                f"field range, d = {ee['patch_distance']} patch (mT)",
            ],
            [
                [
                    f"({p['gradient_direction'][0]},{p['gradient_direction'][1]})",
                    f"({p['equal_frequency_neighbour'][0]},{p['equal_frequency_neighbour'][1]})",
                    f"{p['its_distance_nm']:.2f}",
                    f"{p['its_J_MHz']:.3f}",
                    f"{p['zz_phase_per_round_rad']:.2f}",
                    f"{p['exchange_angle_per_round_spin 1/2_rad']:.3f} / "
                    f"{p['exchange_angle_per_round_inner_rad']:.3f}",
                    e(p.get("gradient_mT_per_nm")),
                    e(p.get(key)),
                ]
                for p in ee["linear_gradient_patterns"]
            ],
        )
        + "\n"
    )

    f = dev["F"]
    md.append(f"## F. Partner reset (D' = {f['zfs_MHz']:g} MHz, J_pe = {f['J_pe_MHz']:.2f} MHz)\n")
    md.append(f["what"] + ".\n")
    rows = []
    for r in f["rows"]:
        if "reset_error_isolated" in r:
            rows.append(
                [
                    r["encoding"],
                    r["construction"] + f", {r['pulse_ns']:g} ns",
                    e(r["reset_error_isolated"]),
                    e(r["reset_error_with_neighbour_couplings"]),
                ]
            )
        else:
            rows.append(
                [r["encoding"], r["construction"], e(r["swap_infidelity"]) + " (swap)", "-"]
            )
    md.append(
        table(["encoding", "construction", "error (isolated)", "error (with neighbours)"], rows)
        + "\n"
    )

    g = dev["G"]
    md.append("## G. S = 3/2 relaxation statistics per QEC round\n")
    md.append(g["what"] + ".\n")
    md.append(
        table(
            [
                "f_rank1",
                "encoding",
                "leak",
                "in-code flip",
                "events dm=1",
                "events dm=2",
                "spin-1/2 model events",
            ],
            [
                [
                    f"{r['f_rank1']:g}",
                    r["encoding"],
                    e(r["leak_per_round"]),
                    e(r["in_code_flip_per_round"]),
                    e(r["events_per_round_dm1"]),
                    e(r["events_per_round_dm2"]),
                    e(r["spin_half_model_events_per_round"]),
                ]
                for r in g["rows"]
            ],
        )
        + "\n"
    )
    md.append(
        "Partner (S = 1, re-pumped to m = 0) events per round: "
        f"{e(g['partner_events_per_round_s1'])} "
        f"(model: {e(g['partner_events_per_round_model'])}).\n"
    )
    md.append(
        table(
            ["f_rank1", "encoding", "neighbour flips", "partner flips"],
            [
                [f"{r['f_rank1']:g}", r["encoding"], e(r["p_nb"]), e(r["p_pf"])]
                for r in g["flip_sums"]
            ],
        )
        + "\n"
    )
    md.append(
        f"(model: neighbour flips {e(dev['parameters']['p_nb'])}, partner flips "
        f"{e(dev['parameters']['p_pf'])})\n"
    )

    if "I" in dev:
        it = dev["I"]["rows"]
        md.append("## I. S = 3/2 selectivity and neighbour couplings together\n")
        md.append(dev["I"]["what"] + ".\n")
        zs = sorted({r["zfs_MHz"] for r in it})
        rows = []
        for enc in ("inner", "outer"):
            for gate in ("X/2", "X"):
                row = [enc, gate]
                for z in zs:
                    sub = [
                        r
                        for r in it
                        if r["encoding"] == enc and r["gate"] == gate and r["zfs_MHz"] == z
                    ]
                    best = min(sub, key=lambda r: r["error_with_neighbours"])
                    row.append(
                        f"{e(best['error_with_neighbours'])} ({best['pulse']} {best['param']:g})"
                    )
                rows.append(row)
        md.append(table(["encoding", "gate"] + [f"D' {z:g} MHz" for z in zs], rows) + "\n")
        md.append(
            "(best pulse in brackets: Gaussian+DRAG duration in ns, or CORPSE Rabi "
            "frequency in MHz)\n"
        )

    h = dev["H"]
    md.append(f"## H. Drive on neighbours detuned by {h['detuning_MHz']:.1f} MHz\n")
    md.append(h["what"] + ".\n")
    zs = sorted({r["zfs_MHz"] for r in h["rows"]})
    md.append(
        table(
            ["encoding"] + [f"D' {z:g}" for z in zs],
            [
                [enc]
                + [
                    e(
                        next(
                            r["neighbour_error"]
                            for r in h["rows"]
                            if r["encoding"] == enc and r["zfs_MHz"] == z
                        )
                    )
                    for z in zs
                ]
                for enc in ("inner", "outer")
            ],
        )
        + "\n"
    )
    return md


def qec_tables(q: dict[str, Any]) -> list[str]:
    md: list[str] = ["## II. Logical qubit\n"]
    ch = q["channels"]
    md.append(
        "Channels (bound): "
        + ", ".join(f"{k} {e(v)}" for k, v in ch.items() if k != "split")
        + f"; idle split X/Y/Z {', '.join(f'{x:.3f}' for x in ch['split'])}.\n"
    )
    for name in ("distance_css", "distance_xzzx"):
        res = q[name]
        md.append(
            f"**{'CSS' if name == 'distance_css' else 'XZZX (bias-tailored)'}: "
            "logical error per round**\n"
        )
        ds = sorted({r["d"] for r in res["rows"]})
        rows = []
        for b in ("x", "z"):
            sub = {r["d"]: r for r in res["rows"] if r["basis"] == b}
            rows.append([b.upper()] + [e(sub[d]["p_round"]) for d in ds])
        md.append(table(["memory"] + [f"d = {d}" for d in ds], rows) + "\n")
        for b in ("x", "z"):
            fit = res[f"fit_{b}"]
            if fit.get("Lambda"):
                md.append(
                    f"- {b.upper()}: Lambda {fit['Lambda']:.3f}"
                    + "".join(
                        f"; 1e-{k}: d = {fit.get(f'd_for_1e-{k:02d}')}, "
                        f"{fit.get(f'cells_for_1e-{k:02d}')} cells"
                        for k in (6, 9, 12)
                        if fit.get(f"d_for_1e-{k:02d}")
                    )
                    + "\n"
                )
    md.append("**Threshold crossing (all channels x s) vs distance pair**\n")
    rows = []
    for c in q["crossings"]:
        rows.append(
            [("XZZX" if c["tailored"] else "CSS"), c["basis"].upper()]
            + [e(p["crossing_scale"]) for p in c["pairs"]]
        )
    pairs = [p["pair"] for p in q["crossings"][0]["pairs"]]
    md.append(table(["code", "memory", *pairs], rows) + "\n")
    md.append("**Correlated spin flips vs the independent model (same marginals), scale 1**\n")
    rows = []
    corr = q["correlated"]
    for d in sorted({r["d"] for r in corr}):
        for b in ("x", "z"):
            for v in ("data", "all"):
                sub = {
                    r["mode"]: r
                    for r in corr
                    if r["d"] == d and r["basis"] == b and r["variant"] == v
                }
                ind, cor = sub["independent"]["p_round"], sub["correlated"]["p_round"]
                rows.append([d, b.upper(), v, e(ind), e(cor), f"{cor / ind:.2f}" if ind else "-"])
    md.append(table(["d", "memory", "idle on", "independent", "correlated", "ratio"], rows) + "\n")
    md.append(
        "**Idle channel with S = 3/2 / S = 1 statistics (independent model) and its "
        "threshold crossings**\n"
    )
    rows = []
    for s in q["s32"]:
        cx = [p["crossing_scale"] for p in s["crossings_x"]]
        cz = [p["crossing_scale"] for p in s["crossings_z"]]
        tx = [p["crossing_scale"] for p in s["crossings_x_xzzx"]]
        tz = [p["crossing_scale"] for p in s["crossings_z_xzzx"]]
        rows.append(
            [
                f"{s['f_rank1']:g}",
                s["encoding"],
                e(s["leak_per_round"]),
                e(s["p_nb"]),
                e(s["p_pf"]),
                e(s["idle"]),
                " / ".join(e(x) for x in cx),
                " / ".join(e(x) for x in cz),
                " / ".join(e(x) for x in tx),
                " / ".join(e(x) for x in tz),
            ]
        )
    md.append(
        table(
            [
                "f_rank1",
                "encoding",
                "leak",
                "nb flips",
                "partner flips",
                "idle",
                "CSS X (3/5, 5/7)",
                "CSS Z",
                "XZZX X",
                "XZZX Z",
            ],
            rows,
        )
        + "\n"
    )
    return md


def qec2_tables(q: dict[str, Any]) -> list[str]:
    md: list[str] = ["## II-b. S = 3/2 statistics and correlated flips together\n"]
    md.append("**Threshold crossing with the S = 3/2 / S = 1 idle channel (independent model)**\n")
    rows = []
    for c in q["s32"]:
        cells = []
        for key in ("crossings_x", "crossings_z", "crossings_x_xzzx", "crossings_z_xzzx"):
            cells.append(" / ".join(e(p["crossing_scale"]) for p in c[key]))
        rows.append([f"{c['f_rank1']:g}", c["encoding"], e(c["idle"]), *cells])
    md.append(
        table(
            ["f_rank1", "encoding", "idle", "CSS X (3/5, 5/7, 7/9)", "CSS Z", "XZZX X", "XZZX Z"],
            rows,
        )
        + "\n"
    )
    md.append(
        "**Threshold crossing, correlated flips vs independent (same marginals), d 3/5 and 5/7**\n"
    )
    rows = []
    for c in q["corr_crossings"]:
        ind = c["modes"]["independent"]["pairs"]
        cor = c["modes"]["correlated"]["pairs"]
        rows.append(
            [
                c["case"],
                "XZZX" if c["tailored"] else "CSS",
                c["basis"].upper(),
                " / ".join(e(p["crossing_scale"]) for p in ind),
                " / ".join(e(p["crossing_scale"]) for p in cor),
            ]
        )
    md.append(table(["noise", "code", "memory", "independent", "correlated"], rows) + "\n")
    return md


def qec3_tables(q: dict[str, Any]) -> list[str]:
    md: list[str] = ["## II-c. Logical error at the actual noise (scale 1)\n"]
    md.append(
        "Per noise model and code: logical error per round for d = 3, 5, 7, 9, the suppression "
        "factor Lambda (fit), and the code distance and cells (2d^2 - 1) for 1e-6 and 1e-9 per "
        "round. All gates as in the strict bound (Layer I problems assumed solved).\n"
    )
    rows = []
    for r in q["rows"]:
        p = r["p_round"]
        rows.append(
            [
                r["noise"],
                r["code"],
                r["basis"].upper(),
                r["mode"],
                *(e(p[k]) for k in ("3", "5", "7", "9")),
                f"{r['Lambda']:.3f}" if r.get("Lambda") else "-",
                str(r.get("d_for_1e-06", "-")),
                str(r.get("cells_for_1e-06", "-")),
                str(r.get("d_for_1e-09", "-")),
                str(r.get("cells_for_1e-09", "-")),
            ]
        )
    md.append(
        table(
            [
                "noise",
                "code",
                "memory",
                "flips",
                "d=3",
                "d=5",
                "d=7",
                "d=9",
                "Lambda",
                "d (1e-6)",
                "cells",
                "d (1e-9)",
                "cells",
            ],
            rows,
        )
        + "\n"
    )
    return md


def main() -> int:
    md = ["# Deep simulation of R4: tables\n", "Generated by scripts/deep_simulation_tables.py.\n"]
    dev_path, qec_path = OUT / "device.json", OUT / "qec.json"
    if dev_path.exists():
        md += device_tables(json.loads(dev_path.read_text()))
    if qec_path.exists():
        md += qec_tables(json.loads(qec_path.read_text()))
    if (OUT / "qec2.json").exists():
        md += qec2_tables(json.loads((OUT / "qec2.json").read_text()))
    if (OUT / "qec3.json").exists():
        md += qec3_tables(json.loads((OUT / "qec3.json").read_text()))
    (OUT / "tables.md").write_text("\n".join(md))
    print(f"wrote {OUT / 'tables.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
