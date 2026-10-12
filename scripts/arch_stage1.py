"""Architecture program, Phase 3: Stage-1 (analytic) screen of architecture families A, B, C,
with D (chemistry) and E (spin-1/2) as species variations.

**For every design point:**
- the gate errors, round time, spectral classes and spectral span (alphaqchip.arch.addressing);
- the readout route at that temperature, each with its evidence status;
- p_eff and Lambda = p_th / p_eff (p_th = 1.1 %, computed with Stim);
- the coherence T2 needed for Lambda = 2, against the available T2 and the 2 T1 ceiling.

**Verdicts:**
- **rejected:** a hard physical limit or a measured contradiction;
- **conditional:** no hard limit, but the design needs at least one unmeasured hypothesis
  (listed);
- **survivor:** neither.

Rows that use the idealised readout bound (1 us, error-free) are **diagnostic**: they show what
the rest of the architecture would need, and are never candidates.

**Hard rules:**
1. The readout route is infeasible (molecule T1 shorter than the readout needs) or contradicted
   by a measurement: the N@C60 signal is lost at 300 K under the NV laser (Pinto 2020).
2. More spectral classes than the frequency-engineering budget (30), or a span above 1 GHz.
3. S = 3/2: J_nn > D'/4 (the coupling mixes central and satellite transitions), or
   single-qubit leakage above 1e-3 at the chosen Rabi frequency.
4. Global decoupling of spin-1/2 needs a Rabi frequency of about 33 J_nn
   (alphaqchip.arch.decoupling) above the control limit.
5. The T2 needed exceeds 2 T1, or no T2 suffices.
6. Readout back-action: optical readout of a hub NV dephases every data spin coupled to it by
   more than about 1/(2 pi t_flip). The NV flips about every 8 us under resonant readout (Robledo
   2011), so the limit is about 20 kHz. Such data must sit in a nuclear memory during readout
   (a hypothesis).

**Species**, from evidence or labelled what-ifs. The measured 295 K rates split into the proton
bath (CCE on the model solid: Hahn 16.7, CPMG 163 us, temperature independent) and the
remainder, which tracks T1 (1/T1 ~ T^2.2, measured law):
- **measured:** N@C60-C9H8O, S = 3/2, aligned D' = 17.17 MHz; T2 Hahn 7.63, CPMG 38.2, T1
  174 us at 295 K;
- **T1-tracking:** the paper's statement that T2 follows T1 above 20 K, read literally as
  T2 ~ T1. This is the upper bracket below 295 K, and contradicts the CCE proton bath below
  about 150 K;
- **deuterated (what-if):** the 2H bath (CCE: Hahn 219, CPMG 2141 us) plus the remainder;
- **deuterated and purified (what-if):** the 2H bath only. The remainder is assumed to be
  paramagnetic byproducts that HPLC removes; an untested hypothesis (M1);
- **spin-1/2 (what-if):** the measured coherence without the multiplicity.

Every T2 is capped at 2 T1.

**Readout routes**, molecule to NV by DEER (J from a 3 nm NV depth):
- **non-resonant NV:** photon statistics with contrast 0.3 and 0.3 photons per shot
  (optimistic) at any temperature;
- **nuclear QND via NV:** the same, with the molecule mapped onto its 14N first, which needs
  nuclear T1 >= t_read / eps;
- **resonant NV, <= 10 K:** single shot at 93.2 % in 40 us (Robledo 2011), majority vote of m
  shots, each with its own mapping error from the shallow-NV T2 of 2.5 us (Pinto 2020);
- **bound:** 1 us, error-free (diagnostic only).

Output: docs/arch_program/data/stage1.json (summary, readout routes, species and the
conditional design points), stage1_rows.json.gz (every design point) and stage1.md.

    PYTHONPATH=src python scripts/arch_stage1.py
"""

from __future__ import annotations

import gzip
import itertools
import json
import math
from collections import Counter
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.arch.addressing import (
    P_THRESHOLD,
    ArrayErrors,
    Control,
    Species,
    array_errors,
    surface_code_projection,
)
from alphaqchip.arch.designs import (
    CLASS_SOURCES,
    DEPTH_NM,
    NV_FLIP_TIME,
    P_RESONANT,
    SPECIES,
    SPECIES_CONDITIONS,
    STORAGE_B1,
    SWAP_B0,
    T_RESONANT,
    TARGET_P,
    TRACKING,
    Route,
    bisect_t2,
    readout_routes,
    round_budget,
    species_at,
)
from alphaqchip.arch.dipolar import J0_HZ_NM3, square
from alphaqchip.arch.highfid import cz_gate, swap_budget
from alphaqchip.arch.hybrid import (
    coupling,
)
from alphaqchip.arch.noise import fit_ou

OUT = Path("docs/arch_program/data")
TEMPS = (300.0, 250.0, 77.0, 5.0)
SPAN_BUDGET_HZ = 1.0e9
CLASS_BUDGET = 30
def verdict(hard: list[str], conditions: list[str], diagnostic: bool) -> str:
    if hard:
        return "rejected"
    if diagnostic:
        return "diagnostic"
    return "conditional" if conditions else "survivor"


# ------------------------------------------------------------------------------- family A
def p_array(e: ArrayErrors, t2: float) -> float:
    """p_eff of an array design point with a common T2 for gates and idles (the classes,
    timings and coherent errors do not depend on T2); same formulas as array_errors."""
    eps_1q = e.t_1q / t2 + e.notes["coherent_1q"] + 1e-4
    eps_cz = 2.0 * e.t_cz / t2 + 2e-4 + (e.eps_cz - 2.0 * e.t_cz / e.notes["t2_gate"] - 2e-4)
    return max(eps_cz, eps_1q, e.eps_meas, e.eps_init, e.t_round / t2 / 4.0)


def family_a(rows: list[dict[str, Any]]) -> None:
    """Uniform square arrays, field normal to the plane, every ancilla read out through a
    sensor (route by temperature)."""
    fdir = np.array([0.0, 0.0, 1.0])
    for t in TEMPS:
        for route in readout_routes(t):
            ro = route.readout()
            for sp_name in SPECIES:
                sp = species_at(sp_name, t)
                if sp is None:
                    continue
                for pitch in (1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0):
                    lay = square(pitch, 13)
                    for rabi in (5e6, 10e6, 20e6, 50e6):
                        for dec in ((None, 1e-3) if sp.spin == 0.5 else (None,)):
                            ctl = Control(rabi_hz=rabi, dynamically_protected=True,
                                          global_decoupling_residual=dec)
                            e = array_errors(lay, fdir, sp, ctl, ro)
                            pr = surface_code_projection(e)

                            def p_of(t2: float, e: ArrayErrors = e) -> float:
                                return p_array(e, t2)

                            need = bisect_t2(p_of)
                            hard: list[str] = []
                            if route.status == "rejected":
                                hard.append("readout: " + route.note)
                            if e.classes_needed > CLASS_BUDGET:
                                hard.append(f"{e.classes_needed} classes > {CLASS_BUDGET}")
                            if e.spectral_span_needed_hz > SPAN_BUDGET_HZ:
                                hard.append(f"span {e.spectral_span_needed_hz / 1e9:.2g} GHz"
                                            " > 1 GHz")
                            if dec and 33.0 * e.j_nn_hz > rabi:
                                hard.append(f"decoupling needs Rabi {33 * e.j_nn_hz / 1e6:.0f}"
                                            f" MHz > {rabi / 1e6:.0f} MHz")
                            if sp.spin > 0.5 and e.j_nn_hz > 0.25 * sp.d_prime_hz:
                                hard.append("J_nn > D'/4 (central-satellite mixing)")
                            if sp.spin > 0.5 and e.leak_1q > 1e-3:
                                hard.append(f"1q leakage {e.leak_1q:.2g} at Rabi"
                                            f" {rabi / 1e6:.0f} MHz")
                            if need > 2 * sp.t1:
                                hard.append("needed T2 > 2 T1 (or none suffices)")
                            elif need > sp.t2_dd:
                                hard.append(f"needed T2 {need * 1e6:.3g} us > available"
                                            f" {sp.t2_dd * 1e6:.3g} us")
                            conds = SPECIES_CONDITIONS[sp_name] + route.conditions
                            terms = {"CZ": e.eps_cz, "1q": e.eps_1q, "readout": e.eps_meas,
                                     "init": e.eps_init,
                                     "data idle per round": e.eps_idle_round / 4.0}
                            rows.append({
                                "family": "A uniform array",
                                "limiting": max(terms, key=lambda k: terms[k]),
                                "T_K": t, "species": sp_name,
                                "route": route.name, "pitch_nm": pitch, "rabi_MHz": rabi / 1e6,
                                "decoupling_residual": dec, "p_eff": pr["p_eff"],
                                "Lambda": pr["Lambda"], "classes": e.classes_needed,
                                "span_GHz": e.spectral_span_needed_hz / 1e9,
                                "t_round_us": e.t_round * 1e6, "eps_cz": e.eps_cz,
                                "eps_1q": e.eps_1q, "J_nn_MHz": e.j_nn_hz / 1e6,
                                "T2_available_us": sp.t2_dd * 1e6, "T2_needed_us": need * 1e6,
                                "T1_us": sp.t1 * 1e6, "hard": hard, "conditions": conds,
                                "verdict": verdict(hard, conds, route.status == "diagnostic"),
                            })


# ------------------------------------------------------------------------------- family B
def family_b(rows: list[dict[str, Any]]) -> None:
    """Islands of k = 3 or 5 molecules (field normal to the island plane, J = J0 / r^3) read out
    by one hub NV each: a few-qubit register (the M5 demonstrator). Gates from the Stage-2
    simulation (alphaqchip.arch.highfid.cz_gate: calibrated free-evolution CZ with virtual Z,
    full 16-level S = 3/2 pair with satellites and flip-flops) for each class source. Memory:
    phase-flip repetition code, two CZ layers, four single-qubit layers, the k // 2 ancillas
    read one after the other through the hub NV. Modular scaling needs a link between islands;
    the only native one is the dipolar coupling at the island spacing."""
    gates = {}
    for src, cs in CLASS_SOURCES.items():
        for intra in (4.0, 5.0, 6.0):
            g = cz_gate(J0_HZ_NM3 / intra**3, cs["delta_hz"], mode="free")
            gates[(src, intra)] = (g["duration_ns"] * 1e-9, g["infidelity"])
    sigma_cache: dict[tuple[str, float], float] = {}
    cz_cache: dict[tuple[str, float, float], float] = {}

    def bath_sigma(sp: Species, t: float) -> float:
        """Quasi-static rms (Hz) of the species' bath: OU fit to its Hahn and CPMG-16 T2."""
        key = (sp.name, t)
        if key not in sigma_cache:
            e = max(0.05, math.log(sp.t2_dd / sp.t2_hahn) / math.log(16.0))
            sigma_cache[key] = fit_ou(sp.t2_hahn, e).b / (2 * math.pi)
        return sigma_cache[key]

    def noisy_cz(src: str, intra: float, sigma: float) -> float:
        key = (src, intra, round(sigma, -1))
        if key not in cz_cache:
            cz_cache[key] = cz_gate(J0_HZ_NM3 / intra**3, CLASS_SOURCES[src]["delta_hz"],
                                    mode="free", sigma_hz=sigma, shots=200,
                                    seed=11)["infidelity"]
        return cz_cache[key]
    for t in TEMPS:
        for route in readout_routes(t):
            for sp_name in SPECIES:
                sp = species_at(sp_name, t)
                if sp is None or sp.spin == 0.5:
                    continue  # the island gate model is the S = 3/2 simulation
                for ((src, intra), (t_cz, coherent)), (trk, fac) in itertools.product(
                        gates.items(), TRACKING.items()):
                    cs = CLASS_SOURCES[src]
                    t_1q = 1.0 / (2 * cs["rabi_hz"] * 0.495)  # Gaussian pi at the class limit
                    sigma = bath_sigma(sp, t) / fac
                    cz_err = noisy_cz(src, intra, sigma)  # coherent + quasi-static (Stage 2)
                    for k in (3, 5):
                        t_gates = 2 * t_cz + 4 * t_1q
                        t_ro = (k // 2) * route.t_meas
                        j_hub = coupling(DEPTH_NM, intra)
                        backaction = j_hub > 1.0 / (2 * math.pi * NV_FLIP_TIME)
                        for b1 in STORAGE_B1:
                            swap = (None if b1 is None else
                                    swap_budget("14N", SWAP_B0, b1, sp.t2_dd)["eps_decoherence"])
                            hard: list[str] = []
                            if route.status == "rejected":
                                hard.append("readout: " + route.note)
                            conds = (SPECIES_CONDITIONS[sp_name] + route.conditions
                                     + cs["conditions"])
                            if fac > 1.0:
                                conds = [*conds, "slow-bath frequency tracking (3x lower rms)"]
                            if backaction and b1 is None and route.status != "diagnostic":
                                hard.append(f"hub-readout back-action ({j_hub / 1e6:.2g} MHz "
                                            "coupling) dephases unstored data")

                            def p_of(t2: float, swap: float | None = swap,
                                     t_gates: float = t_gates, t_ro: float = t_ro,
                                     route: Route = route, t_cz: float = t_cz,
                                     coherent: float = cz_err, t_1q: float = t_1q,
                                     t1e: float = sp.t1) -> float:
                                return round_budget(t2, t1e, t_gates, 2 * t_cz / t2 + coherent,
                                                    t_1q / t2 + 1e-4, t_ro, route.eps_meas,
                                                    route.eps_init, swap).p

                            rb = round_budget(sp.t2_dd, sp.t1, t_gates,
                                              2 * t_cz / sp.t2_dd + cz_err,
                                              t_1q / sp.t2_dd + 1e-4, t_ro, route.eps_meas,
                                              route.eps_init, swap)
                            need = bisect_t2(p_of)
                            if need > 2 * sp.t1:
                                hard.append("needed T2 > 2 T1 (or none suffices)")
                            elif need > sp.t2_dd:
                                hard.append(f"needed T2 {need * 1e6:.3g} us > available"
                                            f" {sp.t2_dd * 1e6:.3g} us")
                            if swap is not None and route.status != "diagnostic":
                                if rb.t2n_needed is None or rb.t2n_needed > sp.t1:
                                    hard.append("nuclear storage bounded by T1e: needs T2n "
                                                f"{(rb.t2n_needed or math.inf) * 1e3:.3g} ms "
                                                f"> T1e {sp.t1 * 1e3:.3g} ms")
                                else:
                                    conds = [*conds, f"molecular 14N T2 >= "
                                             f"{rb.t2n_needed * 1e3:.3g} ms at {t:.0f} K",
                                             f"electron-14N swap at B1 = {b1 * 1e3:.0f} mT RF "
                                             f"(error {swap:.1e})"]
                            for inter in (10.0, 15.0, 25.0):
                                j_out = J0_HZ_NM3 / inter**3
                                eps_link = 2 * (1.0 / (2 * j_out)) / sp.t2_dd
                                hard_b = hard + ([f"inter-island CZ error {eps_link:.2g} > "
                                                  "p_th: no modular scaling"]
                                                 if eps_link > P_THRESHOLD else [])
                                rows.append({
                                    "family": "B islands", "T_K": t, "species": sp_name,
                                    "route": route.name, "classes": src, "k": k,
                                    "tracking": trk, "bath_sigma_kHz": sigma * fac / 1e3,
                                    "cz_error_sim": cz_err,
                                    "intra_nm": intra, "inter_nm": inter,
                                    "storage_B1_mT": None if b1 is None else b1 * 1e3,
                                    "swap_error": swap, "t_cz_ns": t_cz * 1e9,
                                    "cz_coherent": coherent, "t_round_us": rb.t_round * 1e6,
                                    "p_eff": rb.p, "Lambda": P_THRESHOLD / rb.p,
                                    "limiting": rb.limiting, "eps_link": eps_link,
                                    "hub_coupling_MHz": j_hub / 1e6,
                                    "T2n_needed_ms": (rb.t2n_needed * 1e3
                                                      if rb.t2n_needed is not None else None),
                                    "T2_available_us": sp.t2_dd * 1e6,
                                    "T2_needed_us": need * 1e6, "T1_us": sp.t1 * 1e6,
                                    "hard": hard_b, "conditions": conds,
                                    "verdict": verdict(hard_b, conds,
                                                       route.status == "diagnostic"),
                                })


# ------------------------------------------------------------------------------- family C
def family_c(rows: list[dict[str, Any]]) -> None:
    """NV hub as the ancilla: each molecule couples to its NV (depth d, lateral 1 nm); the NV
    measures the parity by DEER-type CZ gates and is read optically. Above 10 K the NV
    electron is not single-shot readable; its 14N/13C repetitive readout gives 83 % in 20 ms
    (Dréau 2013, measured). At <= 10 K the resonant readout gives 93.2 % in 40 us (Robledo
    2011). The data couple to the hub at MHz, so hub readout dephases them unless stored."""
    for t in TEMPS:
        for sp_name in SPECIES:
            sp = species_at(sp_name, t)
            if sp is None:
                continue
            if t <= 10.0:
                t_ro, eps_meas = T_RESONANT, P_RESONANT
                ro_note = "resonant NV readout (Robledo 2011), single shot"
                eps_init = 0.003
            else:
                t_ro, eps_meas = 20e-3, 0.17
                ro_note = "NV 14N repetitive readout (Dréau 2013: 83 % in 20 ms)"
                eps_init = 0.03  # charge-state post-selection (Waldherr 2014: ~97 %)
            for depth in (2.0, 3.0, 5.0):
                j = coupling(depth, 1.0)
                t_cz = 1.0 / (2 * j)
                for nv_t2 in (2.5e-6, 20e-6, 100e-6):
                    for b1 in STORAGE_B1:
                        swap = (None if b1 is None else
                                swap_budget("14N", SWAP_B0, b1, sp.t2_dd)["eps_decoherence"])
                        eps_cz = t_cz / sp.t2_dd + t_cz / nv_t2
                        rb = round_budget(sp.t2_dd, sp.t1, 4 * t_cz, eps_cz, 1e-4, t_ro,
                                          eps_meas, eps_init, swap)
                        hard: list[str] = []
                        if t >= 295.0:
                            hard.append("NV laser: N@C60 signal lost at 300 K (Pinto 2020)")
                        if swap is None:
                            hard.append("hub-readout back-action dephases unstored data "
                                        f"({j / 1e6:.2g} MHz coupling)")
                        elif rb.t2n_needed is None or rb.t2n_needed > sp.t1:
                            hard.append("nuclear storage bounded by T1e")
                        if rb.p > P_THRESHOLD:
                            hard.append(f"above threshold: limited by {rb.limiting}")
                        conds = [*SPECIES_CONDITIONS[sp_name],
                                 f"shallow NV T2 >= {nv_t2 * 1e6:.3g} us next to molecules"]
                        if swap is not None and rb.t2n_needed is not None:
                            conds += [f"molecular 14N T2 >= {rb.t2n_needed * 1e3:.3g} ms",
                                      f"electron-14N swap at B1 = {(b1 or 0) * 1e3:.0f} mT RF"]
                        rows.append({
                            "family": "C NV hub", "T_K": t, "species": sp_name,
                            "route": ro_note, "depth_nm": depth, "J_MHz": j / 1e6,
                            "nv_T2_us": nv_t2 * 1e6,
                            "storage_B1_mT": None if b1 is None else b1 * 1e3, "swap_error": swap,
                            "t_round_us": rb.t_round * 1e6, "eps_cz": eps_cz, "p_eff": rb.p,
                            "Lambda": P_THRESHOLD / rb.p, "limiting": rb.limiting,
                            "T2_available_us": sp.t2_dd * 1e6, "T1_us": sp.t1 * 1e6,
                            "hard": hard, "conditions": conds,
                            "verdict": verdict(hard, conds, False),
                        })


# ------------------------------------------------------------------------------- report
def summarise(rows: list[dict[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for fam in sorted({r["family"] for r in rows}):
        fr = [r for r in rows if r["family"] == fam]
        out[fam] = {"points": len(fr), "verdicts": dict(Counter(r["verdict"] for r in fr))}
        reasons: Counter[str] = Counter()
        for r in fr:
            for h in r["hard"]:
                reasons[h.split(":")[0].split(" (")[0][:60]] += 1
        out[fam]["top_rejections"] = reasons.most_common(8)
        best: dict[str, Any] = {}
        for t in TEMPS:
            cand = [r for r in fr if r["T_K"] == t and r["verdict"] in ("conditional", "survivor")]
            pool = cand or [r for r in fr if r["T_K"] == t and r["verdict"] != "diagnostic"]
            if pool:
                best[str(t)] = dict(min(pool, key=lambda r: r["p_eff"]))
        out[fam]["best_by_T"] = best
    return out


def write_md(summary: dict[str, Any]) -> None:
    lines = ["# Stage-1 screen (analytic)", "",
             "Generated by `scripts/arch_stage1.py`; data in `stage1.json`. Verdicts: rejected "
             "(hard limit or measured contradiction), conditional (needs the listed unmeasured "
             "hypotheses), survivor (neither), diagnostic (idealised readout bound).", ""]
    for fam, s in summary.items():
        lines += [f"## {fam}", "", f"{s['points']} design points: {s['verdicts']}", "",
                  "Most frequent hard limits:", ""]
        lines += [f"- {n} x {why}" for why, n in s["top_rejections"]]
        lines += ["", "Best design point by temperature (lowest p_eff among conditional and "
                  "surviving points, else among all non-diagnostic points):", "",
                  "| T (K) | verdict | species | route | p_eff | Lambda | limited by | "
                  "T2 needed (us) | T2 available (us) | why / conditions |",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        for t, b in s["best_by_T"].items():
            why = "; ".join(b["hard"]) if b["hard"] else "; ".join(b["conditions"])
            lines.append(f"| {t} | {b['verdict']} | {b['species']} | {b['route']} | "
                         f"{b['p_eff']:.3g} | {b['Lambda']:.3g} | {b.get('limiting', '')} | "
                         f"{b.get('T2_needed_us', float('nan')):.3g} | "
                         f"{b['T2_available_us']:.3g} | {why} |")
        lines.append("")
    (OUT / "stage1.md").write_text("\n".join(lines))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    family_a(rows)
    family_b(rows)
    family_c(rows)
    summary = summarise(rows)
    routes = {str(t): [asdict(r) for r in readout_routes(t)] for t in TEMPS}
    species: dict[str, Any] = {}
    for t in TEMPS:
        species[str(t)] = {}
        for n in SPECIES:
            s = species_at(n, t)
            species[str(t)][n] = asdict(s) if s else None
    candidates = [r for r in rows if r["verdict"] in ("conditional", "survivor")]
    (OUT / "stage1.json").write_text(json.dumps(
        {"p_threshold": P_THRESHOLD, "target_p": TARGET_P, "species": species,
         "readout_routes": routes, "summary": summary, "n_rows": len(rows),
         "candidates": candidates, "all_rows": "stage1_rows.json.gz"},
        indent=1, default=float))
    # every design point, compact and compressed (about 1 MB instead of 16 MB)
    with gzip.open(OUT / "stage1_rows.json.gz", "wt", encoding="utf-8") as fh:
        json.dump(rows, fh, separators=(",", ":"), default=float)
    write_md(summary)
    print(json.dumps(summary, indent=1, default=str)[:8000])


if __name__ == "__main__":
    main()
