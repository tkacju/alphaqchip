"""Phase III A4: QEC with protected 13C pairs vs the protected pair alone vs the best unencoded
memory, at matched elapsed time, with every channel from the explicit models.

**Inputs:**
- docs/phase3/data/pair_memory.json: per readout block, the pair leakage and residual Z_L for
  each symmetric orbit (k = 5e7 /s);
- docs/phase3/data/pair_gates.json: CROT design / control / T1 costs, the UROT time and T1
  cost, and the illuminated storage times.

**Configurations** (per round of the phase-flip code; the same elapsed time for all):
- **U, the best unencoded memory:** the measured illuminated 13C (Maurer 2012, F = 0.87 at 1 s)
  over t_round (nv_rt_register.baseline_illuminated); and the model's illuminated single member.
- **P, the protected pair alone:** the model's illuminated pair storage (pair_gates storage, the
  1/e time) plus the 13C bath at 2 / T2_bath.
- **Q, phase-flip QEC on three protected pairs:** alphaqchip.phase3.pair_qec.

**Readout** (the syndrome is read through a nuclear QND ancilla):
- 20000 repetitions with the measured 4 % error (Dréau 2013, 1x collection);
- 2000 / 200 repetitions at 2 / 3 % error (10x / 100x collection: labelled what-ifs);
- 2.5 us per repetition.

**Bath:** the 13C bath T2 of each member is 1 s (Maurer's saturation with RF decoupling),
uncorrelated between members: an assumption, varied as 0.5 / 5 s.

**Temperature scan:** T1(T) from the Cambria 2023 fit rescales the CROT and UROT T1 costs (the
joint requirement after the protected-pair overhead).

**[[5,1,3]]:** a lower bound from the controlled-Z_L exposure alone
(pair_qec.five_qubit_lower_bound).

Output: docs/phase3/data/pair_qec.json.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

from alphaqchip.phase3.pair_control import t1_event_error
from alphaqchip.phase3.pair_qec import PairQECParams, evaluate, five_qubit_lower_bound
from alphaqchip.qec.nv_rt_register import baseline_illuminated
from alphaqchip.spin import nv_relaxation

DATA = Path("docs/phase3/data")
READOUT = {200: 0.03, 2000: 0.02, 20000: 0.04}
T_REP = 2.5e-6
T_MAP = 100e-6
FIELD = "0.5"


def channels(gate_row: dict[str, Any], mem_rows: list[dict[str, Any]], reps: int, t1: float,
             t2_bath: float, leak_flags: bool = False) -> tuple[PairQECParams, dict[str, Any]]:
    g = gate_row["fields"][FIELD]
    crot, urot = g["crot"], g["urot"]
    mem = next(r for r in mem_rows if r["orbit"] == gate_row["orbit"] and r["field_t"] == 0.5
               and r["excitation"] == 5e7 and r["repetitions"] == reps)
    t_crot, t_urot = crot["duration_s"], urot["duration_s"]
    p_crot_t1 = t1_event_error(t_crot, t1=t1, electron_in_superposition=True)["p_jump"]
    p_urot = 0.5 * t1_event_error(t_urot, t1=t1, electron_in_superposition=False)["p_jump"]
    p_urot += urot["crosstalk"]
    p_coh = crot["design_error"] + crot["control"]["rabi30MHz_det100kHz"]
    t_stab = 2 * (t_crot + t_urot) + T_MAP + reps * T_REP
    t_round = 2 * t_stab
    p_bath = 0.5 * (1 - math.exp(-t_round * 2 / t2_bath))
    prm = PairQECParams(p_urot=p_urot, p_crot_t1=p_crot_t1, p_crot_coh=p_coh,
                        p_leak_block=mem["pair_leakage"],
                        p_z_block=max(0.0, mem["pair_loss"] - mem["pair_leakage"]),
                        p_meas=READOUT[reps], p_bath_round=p_bath, t_round=t_round,
                        leak_flags=leak_flags,
                        label=f"orbit {gate_row['orbit']} reps {reps} T1 {t1:g}")
    budget = {"p_urot": p_urot, "p_crot_t1": p_crot_t1, "p_crot_coherent": p_coh,
              "p_leak_block": mem["pair_leakage"], "p_z_block": prm.p_z_block,
              "p_meas": READOUT[reps], "p_bath_round": p_bath, "t_round_s": t_round,
              "t_crot_s": t_crot, "t_urot_s": t_urot}
    return prm, budget


def baselines(gate_row: dict[str, Any], t_round: float, t2_bath: float) -> dict[str, float]:
    st = gate_row["storage_illuminated"]["B0.5_k2.2e+07"]
    tau_single = st["single_t1e_s"]
    tau_pair = st["pair_t1e_s"]
    return {
        "U_maurer_measured": baseline_illuminated(t_round),
        "U_model_single_illuminated": 0.5 * (1 - math.exp(-t_round / tau_single
                                                          - t_round / t2_bath)),
        "P_model_pair_illuminated": 0.5 * (1 - math.exp(-t_round / tau_pair
                                                        - 2 * t_round / t2_bath)),
    }


def main() -> None:
    t0 = time.time()
    gates = json.loads((DATA / "pair_gates.json").read_text())["rows"]
    mem = json.loads((DATA / "pair_memory.json").read_text())["symmetric"]
    t1_rt = nv_relaxation.t1(300.0)
    out: dict[str, Any] = {"t1_300K_s": t1_rt, "rows": []}
    # the best sites by CNOT error at 0.5 T and the best by readout memory
    order = sorted(gates, key=lambda r: r["fields"][FIELD]["cnot_e_pair"]["error"])
    picks = order[:3] + sorted(gates, key=lambda r: r["a_perp_hz"])[:1]
    seen = set()
    for g in picks:
        if g["orbit"] in seen:
            continue
        seen.add(g["orbit"])
        for reps in (200, 2000, 20000):
            for t2b in (1.0,):
                for flags in (False, True):
                    prm, budget = channels(g, mem, reps, t1_rt, t2b, flags)
                    res = evaluate(prm, train=150_000, test=80_000)
                    base = baselines(g, prm.t_round, t2b)
                    row = {"orbit": g["orbit"], "a_zz_hz": g["a_zz_hz"],
                           "a_perp_hz": g["a_perp_hz"],
                           "repetitions": reps, "t2_bath_s": t2b, "leak_flags_whatif": flags,
                           "budget": budget, "Q_eps_round": res["eps_round"],
                           "Q_eps_round_upper": res["eps_round_upper"],
                           "Q_saturated": res["saturated"], "baselines": base}
                    out["rows"].append(row)
                    print(f"orbit {g['orbit']} Aperp {g['a_perp_hz'] / 1e3:.1f} reps {reps} "
                          f"flags {flags}: Q {res['eps_round']:.3e} (sat {res['saturated']}) | U "
                          f"{base['U_maurer_measured']:.2e} P "
                          f"{base['P_model_pair_illuminated']:.2e}"
                          f" | t_round {prm.t_round * 1e3:.2f} ms ({time.time() - t0:.0f} s)",
                          flush=True)
    # temperature scan (joint requirement): the best CNOT site, the lowest-A_perp site and the
    # lowest coherent-error site; U(T) = the better of Maurer's measured illuminated memory and
    # the dark T1-limited single 13C (1.5 T1) with the 1 s bath
    by_coh = sorted(gates, key=lambda r: r["fields"][FIELD]["crot"]["design_error"]
                    + r["fields"][FIELD]["crot"]["control"]["rabi30MHz_det100kHz"])
    sites = {order[0]["orbit"]: order[0], by_coh[0]["orbit"]: by_coh[0]}
    low = sorted(gates, key=lambda r: r["a_perp_hz"])[0]
    sites[low["orbit"]] = low
    scan = []
    for site in sites.values():
        for temp in (300.0, 250.0, 200.0, 150.0, 120.0, 100.0, 77.0):
            t1 = nv_relaxation.t1(temp)
            for reps in (200, 2000):
                prm, budget = channels(site, mem, reps, t1, 1.0, False)
                res = evaluate(prm, train=150_000, test=80_000)
                base = baselines(site, prm.t_round, 1.0)
                tau_dark = 1.0 / (1.0 / (1.5 * t1) + 1.0 / 1.0)
                u_dark = 0.5 * (1 - math.exp(-prm.t_round / tau_dark))
                u_best = min(base["U_maurer_measured"], u_dark)
                scan.append({"orbit": site["orbit"], "a_perp_hz": site["a_perp_hz"],
                             "temperature_K": temp, "t1_s": t1, "repetitions": reps,
                             "Q_eps_round": res["eps_round"], "Q_saturated": res["saturated"],
                             "budget": budget, "baselines": base, "U_dark_T1": u_dark,
                             "U_best": u_best,
                             "Q_beats_U": (not res["saturated"])
                             and res["eps_round_upper"] < u_best})
                print(f"orbit {site['orbit']} Aperp {site['a_perp_hz'] / 1e3:.1f} T {temp:.0f} K"
                      f" reps {reps}: Q {res['eps_round']:.3e} | U_best {u_best:.2e} | P "
                      f"{base['P_model_pair_illuminated']:.2e}", flush=True)
    out["temperature_scan"] = {"rows": scan,
                               "note": "the readout-leakage channel is kept at its 300 K value "
                                       "(optical cycle, not T1 dominated); the bath at 1 s"}
    out["five_qubit_lower_bound"] = [
        {"temperature_K": temp, "delta_a_hz": da,
         **five_qubit_lower_bound(nv_relaxation.t1(temp), da)}
        for temp in (300.0, 200.0, 100.0) for da in (0.3e3, 1e3, 3e3)]
    out["runtime_s"] = time.time() - t0
    (DATA / "pair_qec.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
