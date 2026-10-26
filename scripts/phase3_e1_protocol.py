"""Phase III C: pre-registered predictions for E1 (single 13C vs protected pair under repeated NV
readout at 300 K), the three thresholds, and the PL6 back-action characterised on its own
(no NV transfer).

**E1 configuration.** A symmetric C3v pair in the data window, and as the matched single
reference one member of the same orbit (identical hyperfine, field and readout):
- field 0.5 T along the NV axis;
- readout blocks of 200 repetitions (1 us MW + 1 us laser + 0.5 us wait), M blocks;
- prediction: single-member coherence C_s(M), pair logical coherence C_p(M), pair leakage(M).

**Uncertainty budget** (one at a time, then combined in quadrature in log space):
- excitation k: 2.5e7 / 1e8 (nominal 5e7);
- chi_es, chi_0: 0 / 1.5;
- NV0 spin-flip rate: 1e7 / 1e10;
- field tilt: 0.5 / 1 degree (two azimuths);
- T1: 4.8 / 6.0 ms;
- hyperfine scale: x0.8 / x1.2 (the point-dipole error).

**Thresholds** (kept distinct):
1. **Protected-memory demonstration:** the per-block pair error ≤ 0.1 x the single's, at M
   where C_s ≈ 0.5.
2. **Phase-flip break-even** (three pairs, matched time): the maximum per-block leakage at which
   the QEC round beats the best unencoded memory. It is computed with the pair_qec sampler at
   120 K and 77 K (gate T1 costs negligible); at 300 K no leakage value suffices (gates).
3. **[[5,1,3]] break-even:** not reachable through suppression alone (controlled-Z_L lower
   bound, pair_qec.json). Reported as such.

**PL6** (Ren 2026 register; Supplemental Material not retrievable: arXiv v1 omits it, APS
returns 401):
- the stored n1-n2 Bell state (A_zz 9.6 / 12.5 MHz; A_perp unknown: 0 / 0.5 / 2 MHz) at 33 mT;
- the coherence after 1 and 10 readout cycles;
- the PL6 optical cycle parameterised: excited lifetime 15 ns, ISC 0.1 / 0.5, metastable
  lifetime 10 / 100 / 500 ns (no NV numbers assumed).

Output: docs/phase3/data/e1_protocol.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase3.pair_qec import evaluate

OUT = Path("docs/phase3/data")
BLOCK = o.ReadoutBlock(repetitions=200, t_laser=1.0e-6, t_wait=0.5e-6, t_mw=1.0e-6)
M_BLOCKS = (1, 2, 5, 10, 20, 50, 100)


def curves(nuclei: list[o.Nucleus], fld: o.Field, cyc: o.ChargeCycle) -> dict[str, list[float]]:
    hs = o.level_hamiltonians(nuclei, fld, cyc)
    d = 2 ** len(nuclei)
    out: dict[str, list[float]] = {"coherence": [], "leakage": []}
    props = {f: o.block_propagator(cyc, hs, replace(BLOCK, flips=f)) for f in (True, False)}
    for m in M_BLOCKS:
        vals = []
        for f in (True, False):
            chan = o.nuclear_channel(np.linalg.matrix_power(props[f], m), d, o.ground_start())
            vals.append(o.single_metrics(chan) if d == 2 else o.pair_metrics(chan))
        out["coherence"].append(0.5 * (vals[0]["coherence"] + vals[1]["coherence"]))
        out["leakage"].append(0.0 if d == 2 else 0.5 * (vals[0]["leakage"] + vals[1]["leakage"]))
    return out


def per_block_error(c: list[float]) -> float:
    """Per-block error from the first block (1 - C after one block)."""
    return 1.0 - c[0]


def scaled(nuc: o.Nucleus, f: float) -> o.Nucleus:
    return o.Nucleus(nuc.position_nm, tensor=tuple(map(tuple, f * nuc.a())))


def e1_site(tab: lp.SiteTable, orbit: int) -> dict[str, Any]:
    ob = next(x for x in lp.orbit_summary(tab) if x["orbit"] == orbit)
    a, b = (o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2])
    nominal = o.ChargeCycle(excitation=5e7)
    fld = o.Field(0.5)
    base_s = curves([a], fld, nominal)
    base_p = curves([a, b], fld, nominal)
    variations = {
        "k 2.5e7": (nominal.__class__(excitation=2.5e7), fld, 1.0),
        "k 1e8": (o.ChargeCycle(excitation=1e8), fld, 1.0),
        "chi_es 0": (replace(nominal, chi_es=0.0), fld, 1.0),
        "chi_es 1.5": (replace(nominal, chi_es=1.5), fld, 1.0),
        "chi_0 0": (replace(nominal, chi_0=0.0), fld, 1.0),
        "chi_0 1.5": (replace(nominal, chi_0=1.5), fld, 1.0),
        "NV0 flip 1e7": (replace(nominal, k_flip0=1e7), fld, 1.0),
        "NV0 flip 1e10": (replace(nominal, k_flip0=1e10), fld, 1.0),
        "tilt 0.5 deg az 0": (nominal, o.Field(0.5, math.radians(0.5), 0.0), 1.0),
        "tilt 1 deg az 0": (nominal, o.Field(0.5, math.radians(1.0), 0.0), 1.0),
        "tilt 1 deg az 90": (nominal, o.Field(0.5, math.radians(1.0), math.pi / 2), 1.0),
        "T1 4.8 ms": (replace(nominal, t1=4.8e-3), fld, 1.0),
        "T1 6.0 ms": (replace(nominal, t1=6.0e-3), fld, 1.0),
        "hyperfine x0.8": (nominal, fld, 0.8),
        "hyperfine x1.2": (nominal, fld, 1.2),
    }
    var_rows = {}
    logs_s, logs_p = [], []
    e_s0, e_p0 = per_block_error(base_s["coherence"]), per_block_error(base_p["coherence"])
    for name, (cyc, f_, sc) in variations.items():
        aa, bb = (scaled(a, sc), scaled(b, sc)) if sc != 1.0 else (a, b)
        s = curves([aa], f_, cyc)
        p = curves([aa, bb], f_, cyc)
        es, ep = per_block_error(s["coherence"]), per_block_error(p["coherence"])
        var_rows[name] = {"single_per_block": es, "pair_per_block": ep,
                          "pair_leak_per_block": p["leakage"][0]}
        logs_s.append(math.log(es / e_s0))
        logs_p.append(math.log(ep / e_p0))
    # combined uncertainty: half-range per parameter group, quadrature
    def combine(logs: list[float]) -> float:
        pairs = [logs[i:i + 2] for i in range(0, len(logs) - 1, 2)]
        return math.sqrt(sum((0.5 * (max(p_) - min(p_))) ** 2 for p_ in pairs if len(p_) == 2))
    sig_s, sig_p = combine(logs_s), combine(logs_p)
    ratio = e_p0 / e_s0
    m_half = None
    for m, c in zip(M_BLOCKS, base_s["coherence"], strict=True):
        if c <= 0.5:
            m_half = m
            break
    return {"orbit": orbit, "a_zz_hz": ob["a_zz_hz"], "a_perp_hz": ob["a_perp_hz"],
            "r_nm": ob["r_nm"], "m_blocks": list(M_BLOCKS), "single": base_s, "pair": base_p,
            "per_block": {"single": e_s0, "pair": e_p0, "ratio": ratio,
                          "log_sigma_single": sig_s, "log_sigma_pair": sig_p,
                          "ratio_range": [ratio * math.exp(-math.hypot(sig_s, sig_p)),
                                          ratio * math.exp(math.hypot(sig_s, sig_p))]},
            "m_where_single_half": m_half, "variations": var_rows,
            "threshold_demo": {"criterion": "pair per-block error <= 0.1 x single",
                               "predicted_ratio": ratio, "pass_predicted": ratio <= 0.1}}


def phase_flip_threshold(qec: dict[str, Any]) -> list[dict[str, Any]]:
    """Largest per-block leakage for which phase-flip QEC beats the best unencoded memory, at
    the cold temperatures where the gate T1 costs vanish (from pair_qec.json budgets)."""
    from alphaqchip.phase3.pair_qec import PairQECParams

    rows = []
    cold = [r for r in qec["temperature_scan"]["rows"]
            if r["temperature_K"] in (120.0, 77.0) and r["repetitions"] == 200]
    for r in cold:
        b = r["budget"]
        found = None
        for mult in (1.0, 0.5, 0.25, 0.1, 0.05, 0.02):
            prm = PairQECParams(p_urot=b["p_urot"], p_crot_t1=b["p_crot_t1"],
                                p_crot_coh=b["p_crot_coherent"],
                                p_leak_block=b["p_leak_block"] * mult, p_z_block=b["p_z_block"],
                                p_meas=b["p_meas"], p_bath_round=b["p_bath_round"],
                                t_round=b["t_round_s"])
            q = evaluate(prm, train=100_000, test=60_000)["eps_round"]
            if q < r["U_best"]:
                found = {"leak_multiplier": mult, "p_leak_block": b["p_leak_block"] * mult,
                         "Q": q}
                break
        rows.append({"orbit": r["orbit"], "temperature_K": r["temperature_K"],
                     "U_best": r["U_best"], "Q_at_model_leakage": r["Q_eps_round"],
                     "p_leak_block_model": b["p_leak_block"], "threshold": found})
    return rows


def pl6_backaction() -> list[dict[str, Any]]:
    rows = []
    fld = o.Field(0.033)
    for a_perp in (0.0, 0.5e6, 2e6):
        n1 = o.Nucleus((0.0, 0.0, 0.3), isotope="29Si",
                       tensor=((0, 0, 0), (0, 0, 0), (a_perp, 0.0, 9.6e6)))
        n2 = o.Nucleus((0.0, 0.3, 0.0), isotope="29Si",
                       tensor=((0, 0, 0), (0, 0, 0), (0.0, a_perp, 12.5e6)))
        for p_isc in (0.1, 0.5):
            for tau_s in (10e-9, 100e-9, 500e-9):
                cyc = o.ChargeCycle(excitation=5e7, tau_es0=15e-9, tau_es1=15e-9,
                                    p_isc0=0.5 * p_isc, p_isc1=p_isc, tau_singlet=tau_s,
                                    sigma_ion=0.0, sigma_rec=1.0, t1=149e-6)
                hs = o.level_hamiltonians([n1, n2], fld, cyc, include_nn=False)
                out = {}
                for reps in (1, 10):
                    blk = o.ReadoutBlock(repetitions=reps, t_laser=1e-6, t_wait=0.5e-6,
                                         t_mw=0.0, flips=False)
                    prop = o.block_propagator(cyc, hs, blk)
                    chan = o.nuclear_channel(prop, 4, o.ground_start(0.0))  # electron in -1
                    out[f"cycles_{reps}"] = o.pair_metrics(chan)
                rows.append({"a_perp_hz": a_perp, "p_isc": p_isc, "tau_metastable_s": tau_s,
                             "bell_coherence_after_1": out["cycles_1"]["coherence"],
                             "bell_coherence_after_10": out["cycles_10"]["coherence"],
                             "leak_after_1": out["cycles_1"]["leakage"]})
    return rows


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    tab = lp.site_table(2.5, 0.7)
    out: dict[str, Any] = {"block": {"repetitions": BLOCK.repetitions, "t_mw_s": BLOCK.t_mw,
                                     "t_laser_s": BLOCK.t_laser, "t_wait_s": BLOCK.t_wait},
                           "field_t": 0.5}
    out["e1_sites"] = []
    for orbit in (1478, 1419):
        row = e1_site(tab, orbit)
        out["e1_sites"].append(row)
        pb = row["per_block"]
        print(f"E1 orbit {orbit}: single {pb['single']:.3e} pair {pb['pair']:.3e} ratio "
              f"{pb['ratio']:.4f} range {pb['ratio_range']} ({time.time() - t0:.0f} s)", flush=True)
    qec = json.loads((OUT / "pair_qec.json").read_text())
    out["threshold_phase_flip"] = phase_flip_threshold(qec)
    print("PF thresholds", out["threshold_phase_flip"], flush=True)
    out["threshold_five_qubit"] = {
        "status": "not reachable by suppression: the controlled-Z_L exposure alone exceeds "
                  "the best unencoded memory per round at 300 K for any dA, and at 100 K "
                  "for dA <= 1 kHz",
        "lower_bounds": qec["five_qubit_lower_bound"]}
    out["pl6"] = pl6_backaction()
    out["pl6_supplement"] = {
        "arxiv_v1": "Notes 1-7 referenced, not included (no ancillary files)",
        "aps_supplemental": "HTTP 401 (authentication required); not bypassed",
        "consequence": "A_perp of n1, n2 and this centre's T1 / T2 propagated as unknowns"}
    out["runtime_s"] = time.time() - t0
    (OUT / "e1_protocol.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
