"""Phase IV, Task 1: does the 5 K island survive the complete flag-reset channel?

**Inputs:**
- `docs/phase4/data/flag_channel.json`: exact transfer tables (echo, parked same-class
  spectator at 25 nm), residual flags after the physical resets, process fidelities against
  the noise-free phase;
- `docs/phase3/data/nc60_lru.json`: parked-neighbour disturbance at 25 nm.

**Groups** (run separately: ``python scripts/phase4_island_repair.py G2``; ``merge`` combines
them):
- **G0, averaging test:** the Phase III operating point and timing, Phase III averaged
  model vs periodic repair, k = 1, 2, 4.
- **G1, flags only:** Phase III timing and qubit errors, plus the literature residual flags.
- **G2, Protocol A design (a), autonomous:**
  - the data qubit stays in the electron during the repair window (dephasing at T2_dd);
  - echo;
  - the molecular flag gets an NV-mediated pre- and post-reset;
  - the NV flag gets an optical reset.
- **G3, Protocol A design (b):** the data is held in its nitrogen during the window, and the
  repair covers both m_I branches (+4.9 us).
- **G4, Protocol A' design (b):** no dedicated pre-reset; the molecular flag relies on the
  standard measurement-based ancilla reset (0.49 %).
- **G5, Protocol B design (b):**
  - flag readout by the ancilla's NV (majority readout, 206 us, 0.49 %), conditional reset;
  - heralds to the decoder (soft erasures), with and without erasure-aware decoding.
- **G6, requirement map:** Protocol A design (b), k = 2, d = 5 and 7; residual flag
  0-3 % x reset time 5-200 us.

Output: `docs/phase4/data/island_repair_<group>.json` and, after ``merge``,
`island_repair.json`.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

from phase2_candidate_c import Island
from phase3_island_lru import IslandLRU

from alphaqchip.phase2.leakage import leaky_memory
from alphaqchip.phase2.metrics import ratio_ci
from alphaqchip.phase4.island_sampler import (
    OUTCOMES,
    RepairSchedule,
    RepairSpec,
    ideal_table,
    periodic_memory,
)

DATA = Path("docs/phase4/data")
SHOTS = {3: 120_000, 5: 80_000, 7: 48_000, 9: 24_000}
SHOTS_MAP = {5: 40_000, 7: 24_000}
SEED = 20261013
K_SUB = math.sqrt(3) / 2 * (25.0 / 4.3) ** 2 / 2  # the 25 nm schedule (14.64 sub-layers)
T_NV_INIT = 2e-6  # resonant optical pumping (Robledo 2011: spin flip time 0.39 us on A1)
T2DD = Island().t2dd
T2N = Island().t2n


def class_table(tt: dict[str, Any]) -> dict[str, dict[str, float]]:
    """Average the per-level rows of a transfer table into flag classes."""
    out = {}
    for tc in ("comp", "leak"):
        for fc in ("ref", "flagged", "other"):
            rows = [v for k, v in tt["table"].items() if k.startswith(f"{tc}|{fc}:")]
            out[f"{tc}|{fc}"] = {o: sum(r[o] for r in rows) / len(rows) for o in OUTCOMES}
    return out


def inputs() -> dict[str, Any]:
    fc = json.loads((DATA / "flag_channel.json").read_text())
    tabs = fc["transfer_tables"]
    mol = tabs["molecule|parked|echo=True"]
    nv = tabs["nv_ref-1|parked|echo=True"]
    ref_mol = next(k for k in mol["process_fidelity"] if k.startswith("ref"))
    ref_nv = next(k for k in nv["process_fidelity"] if k.startswith("ref"))
    mr = fc["molecule_reset"]["base"]["transition"]
    nvr = fc["nv_reset"]["ref-1"]
    lru3 = json.loads(Path("docs/phase3/data/nc60_lru.json").read_text())["rows"]
    spect = {r["group"]: r["spectator_disturbance"] for r in lru3
             if r["config"]["spectator"] == "parked" and r["config"]["r_ts_nm"] == 25.0}
    t_win = mol["timing"]["t_coherent_pulses_s"]
    t_rep_pair = mol["timing"]["t_repair_pulses_s"]
    return {
        "table_mol": class_table(mol), "table_nv": class_table(nv),
        "depol_mol": 1 - mol["process_fidelity"][ref_mol],
        "depol_nv": 1 - nv["process_fidelity"][ref_nv],
        "spect_mol": spect["molecule_spectator"], "spect_nv": spect["nv_ref-1_spectator"],
        "mol_reset_ref_to_flagged": mr["+0.5"]["-0.5"],
        "mol_reset_flagged_to_ref": mr["-0.5"]["+0.5"],
        "t_mol_reset": fc["molecule_reset"]["base"]["t_reset_s"],
        "nv_res_flagged": nvr["+0.0"], "nv_res_other": nvr["+1.0"] + nvr["nv0"],
        "t_win": t_win, "t_win_b": t_win + t_rep_pair,
    }


def specs(inp: dict[str, Any], design: str, eps_mol: float, herald: float | None = None
          ) -> tuple[RepairSpec, RepairSpec]:
    if design == "a":  # data in the electron during the window: dynamic dephasing at T2_dd
        z = inp["t_win"] / (2 * T2DD)
        dep = inp["depol_mol"]
    else:  # data in its nitrogen; the electron's coherent errors do not touch it
        z = inp["t_win_b"] / (2 * T2N)
        dep = 0.0
    data = RepairSpec(inp["table_mol"], eps_flagged=eps_mol, eps_other=3e-4, depol=dep,
                      z_extra=z, spectator=inp["spect_mol"], repaired_random=True,
                      herald_error=herald)
    anc = RepairSpec(inp["table_nv"], eps_flagged=inp["nv_res_flagged"],
                     eps_other=inp["nv_res_other"], depol=0.0, spectator=inp["spect_nv"],
                     repaired_random=False)
    return data, anc


def t_pass(inp: dict[str, Any], protocol: str, design: str,
           t_mol_reset: float | None = None) -> float:
    t_m = inp["t_mol_reset"] if t_mol_reset is None else t_mol_reset
    t_win_d = inp["t_win"] if design == "a" else inp["t_win_b"]
    anc_part = K_SUB * (inp["t_win"] + T_NV_INIT)
    if protocol == "A":  # pre- and post-reset of the molecular flag through its NV
        return anc_part + K_SUB * (t_win_d + 2 * t_m)
    if protocol == "A'":  # post-reset only
        return anc_part + K_SUB * (t_win_d + t_m)
    if protocol == "B":  # flag readout of all ancillas in parallel, then a conditional pi
        return anc_part + K_SUB * t_win_d + Island().t_ro + 0.5e-6
    raise ValueError(protocol)


def run_periodic(sched: RepairSchedule, ds: tuple[int, ...], seed: int,
                 shots: dict[int, int], erasure: bool = False, post: float = 0.5,
                 isl: Island | None = None) -> dict[str, Any]:
    isl = Island() if isl is None else isl
    n, lk = isl.channels()
    runs = {}
    for d in ds:
        t0 = time.time()
        r = periodic_memory(n, isl.p_leak_cz, lk.p_seep, sched, d, d, shots[d],
                            seed=seed + d, erasure_decoding=erasure, herald_posterior=post)
        r["runtime_s"] = time.time() - t0
        runs[d] = r
    return summarise(runs, isl.round_time() + sched.t_pass / sched.every)


def summarise(runs: dict[int, dict[str, Any]], mean_round: float) -> dict[str, Any]:
    ds = sorted(runs)
    lam = {}
    for a, b in itertools.pairwise(ds):
        ra, rb = runs[a], runs[b]
        lam[f"{a}->{b}"] = ratio_ci(ra["errors"], ra["shots"], ra["rounds"], rb["errors"],
                                    rb["shots"], rb["rounds"])
    return {"per_round": {d: runs[d]["per_round"] for d in ds},
            "errors": {d: runs[d]["errors"] for d in ds}, "Lambda": lam,
            "mean_leaked_fraction": {d: runs[d].get("mean_leaked_fraction") for d in ds},
            "heralds_per_shot": {d: runs[d].get("heralds_per_shot") for d in ds},
            "mean_round_us": mean_round * 1e6,
            "matched_memory_per_round": mean_round * (1 / (2 * T2N) + 1 / (2 * 0.227))}


def show(name: str, r: dict[str, Any], t0: float) -> None:
    lam = {k: f"{v['Lambda']:.2f} [{v['lo']:.2f}, {v['hi']:.2f}]" for k, v in r["Lambda"].items()}
    print(name, f"round {r['mean_round_us']:.0f} us", lam,
          {d: f"{v:.2e}" for d, v in r["per_round"].items()}, f"({time.time() - t0:.0f} s)",
          flush=True)


def group(g: str) -> dict[str, Any]:
    t0 = time.time()
    inp = inputs() if g != "G0" else {}
    out: dict[str, Any] = {"inputs": {k: v for k, v in inp.items()
                                      if not k.startswith("table")}}
    ds = (3, 5, 7, 9)
    if g == "G0":
        op = json.loads(Path("docs/phase3/data/island_lru.json").read_text())["operating_point"]
        sp = op["spectator_by_r"]["25.0"]
        ind = op["induced_isolated"] + sp["induced"]
        t_layer = K_SUB * (op["t_coherent"] + 5e-6)
        for k in (1, 2, 4):
            isl3 = IslandLRU(lru=0.0, lru_every=k, lru_repair=op["repair"],
                             lru_induced_leak=ind, lru_disturb=op["disturb"],
                             lru_spectator=sp["spectator"], t_lru_layer=t_layer)
            n3, lk3 = isl3.channels()
            runs = {}
            for d in ds:
                runs[d] = leaky_memory(n3, lk3, d, d, SHOTS[d], seed=SEED + 31 * k + d)
            r = summarise(runs, isl3.round_time())
            out[f"averaged (Phase III), every {k}"] = r
            show(f"G0 averaged k={k}", r, t0)
            spec = RepairSpec(ideal_table(op["repair"], ind), depol=op["disturb"],
                              spectator=sp["spectator"], repaired_random=True)
            sched = RepairSchedule(every=k, t_pass=t_layer, burn_rounds=10 * k + 10,
                                   data=spec, ancilla=spec)
            r = run_periodic(sched, ds, SEED + 37 * k, SHOTS)
            out[f"periodic, every {k}"] = r
            show(f"G0 periodic k={k}", r, t0)
    elif g == "G1":
        op = json.loads(Path("docs/phase3/data/island_lru.json").read_text())["operating_point"]
        sp = op["spectator_by_r"]["25.0"]
        t_layer = K_SUB * (op["t_coherent"] + 5e-6)
        eps_mol = inp["mol_reset_ref_to_flagged"]
        for k in (1, 2, 4):
            data = RepairSpec(inp["table_mol"], eps_flagged=eps_mol, eps_other=3e-4,
                              depol=op["disturb"], spectator=sp["spectator"])
            anc = RepairSpec(inp["table_nv"], eps_flagged=inp["nv_res_flagged"],
                             eps_other=inp["nv_res_other"], depol=op["disturb"],
                             spectator=sp["spectator"], repaired_random=True)
            sched = RepairSchedule(every=k, t_pass=t_layer, burn_rounds=10 * k + 10,
                                   data=data, ancilla=anc)
            r = run_periodic(sched, ds, SEED + 41 * k, SHOTS)
            out[f"flags only, every {k}"] = r
            show(f"G1 k={k}", r, t0)
    elif g in ("G2", "G3", "G4"):
        design = "a" if g == "G2" else "b"
        protocol = "A'" if g == "G4" else "A"
        eps_mol = (0.0049 if protocol == "A'" else
                   inp["mol_reset_ref_to_flagged"] + 0.0049 * (1 - inp["mol_reset_flagged_to_ref"]))
        data, anc = specs(inp, design, eps_mol)
        tp = t_pass(inp, protocol, design)
        out["t_pass_s"] = tp
        out["eps_flagged_data"] = eps_mol
        for k in (1, 2, 4):
            sched = RepairSchedule(every=k, t_pass=tp, burn_rounds=10 * k + 10, data=data,
                                   ancilla=anc)
            r = run_periodic(sched, ds, SEED + 43 * k + ord(g[1]), SHOTS)
            out[f"Protocol {protocol} design ({design}), every {k}"] = r
            show(f"{g} k={k} t_pass {tp * 1e6:.0f} us", r, t0)
    elif g == "G5":
        eps_mol = 0.0049
        data, anc = specs(inp, "b", eps_mol, herald=0.0049)
        tp = t_pass(inp, "B", "b")
        out["t_pass_s"] = tp
        for k in (1, 2, 4):
            f_leak = k * 4 * Island().p_leak_cz  # leak-in between applications
            p_true = f_leak * 0.99 + eps_mol
            post = p_true / (p_true + 0.0049)
            for er in (False, True):
                sched = RepairSchedule(every=k, t_pass=tp, burn_rounds=10 * k + 10,
                                       data=data, ancilla=anc)
                r = run_periodic(sched, ds, SEED + 47 * k, SHOTS, erasure=er, post=post)
                r["herald_posterior"] = post
                out[f"Protocol B design (b), every {k}, erasure decoding {er}"] = r
                show(f"G5 k={k} erasure={er} post={post:.3f}", r, t0)
    elif g == "G6":
        out["grid"] = []
        for eps in (0.0, 1e-3, 3e-3, 1e-2, 3e-2):
            for t_m in (5e-6, inp["t_mol_reset"], 50e-6, 200e-6):
                data, anc = specs(inp, "b", eps)
                anc = replace(anc, eps_flagged=eps, eps_other=0.0)
                tp = t_pass(inp, "A", "b", t_mol_reset=t_m)
                sched = RepairSchedule(every=2, t_pass=tp, burn_rounds=30, data=data,
                                       ancilla=anc)
                r = run_periodic(sched, (5, 7), SEED + int(eps * 1e5) + int(t_m * 1e7),
                                 SHOTS_MAP)
                r.update({"eps_flagged": eps, "t_mol_reset_s": t_m, "t_pass_s": tp})
                out["grid"].append(r)
                show(f"G6 eps {eps:g} t_reset {t_m * 1e6:.1f} us", r, t0)
    elif g == "G7":
        # coherent-addition upper bound: the four CZ windows of a round add their quasi-static
        # phases with one sign (no echo between windows): per-round quasi-static error x4,
        # emulated by doubling the quasi-static rms (error ~ sigma^2). Protocol A design (b).
        eps_mol = inp["mol_reset_ref_to_flagged"] + 0.0049 * (1 - inp["mol_reset_flagged_to_ref"])
        data, anc = specs(inp, "b", eps_mol)
        tp = t_pass(inp, "A", "b")
        for factor in (2.0,):
            isl = replace(Island(), quasi_rms_hz=Island().quasi_rms_hz * factor)
            sched = RepairSchedule(every=2, t_pass=tp, burn_rounds=30, data=data, ancilla=anc)
            r = run_periodic(sched, ds, SEED + 53, SHOTS, isl=isl)
            r["quasi_rms_factor"] = factor
            out[f"Protocol A design (b), every 2, quasi-static x{factor ** 2:g} per round"] = r
            show(f"G7 quasi x{factor ** 2:g}", r, t0)
    else:
        raise ValueError(g)
    out["runtime_s"] = time.time() - t0
    (DATA / f"island_repair_{g}.json").write_text(json.dumps(out, indent=1, default=float))
    return out


def merge() -> None:
    out = {}
    for g in ("G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7"):
        f = DATA / f"island_repair_{g}.json"
        if f.exists():
            out[g] = json.loads(f.read_text())
    (DATA / "island_repair.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    if sys.argv[1] == "merge":
        merge()
    else:
        for grp in sys.argv[1:]:
            group(grp)
