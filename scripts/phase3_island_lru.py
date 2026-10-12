"""Phase III B1 + B3: the 5 K N@C60 island with the explicit leakage-repair operation instead of a
free p_LRU.

**B1, reproduction and classification of the Phase II numbers** (the same model, shots and
seeds as `phase2_candidate_c.py --refine`):
- **Lambda ≈ 0.92, no leakage removal:** a simulated logical-error ratio under the Phase II
  island model (Pauli channels plus leakage tracking). It is an actual simulation result, and
  conditional on H1-H9.
- **Lambda ≈ 2.08-2.19, 50 % LRU:** a simulated ratio. It depends on the hypothesis H10 (a
  free LRU efficiency) and is not a physical result.
- **Lambda ≈ 1.73:** an approximation. The Pauli model's quasi-static term was scaled by a
  factor taken from 5-molecule, 3-round trajectories. It is NOT a validated large-system noise
  model, and is reported here only as a pessimistic bracket.

**B3, the island with the explicit operation** (alphaqchip.phase3.nc60_lru; nc60_lru.json):
- **Ancilla molecules** use the NV flag; **data molecules** use the neighbouring ancilla
  molecule as the flag. Per application: repair success, induced leakage on a non-leaked
  molecule, qubit disturbance, and parked-spectator disturbance at the scheduling exclusion
  radius.
- **Schedule.** The operation is a ~10-20 us active window (much longer than a 2 us gate
  window), so it needs its own same-class exclusion radius R_LRU to keep the spectator
  flip-flop small. Every molecule receives it once per k rounds, multiplexed into
  k_sub(R_LRU) sub-layers. This adds t_layer / k to the round, and the longer round raises
  every storage error.
- **No flag readout** (coherent repair; the decoder is unaware of flags), so the decoding is
  conservative. Reading the flag adds 206 us per sub-layer and would only help an
  erasure-aware decoder, which is not implemented here (an upside).

**Distances:** d = 3, 5, 7, 9 (rounds = d), leakage-aware sampler, pymatching.

**Pass / fail.** The operation fails the architecture if the island with it does worse than
with no leakage removal (Lambda <= the no-LRU value) or Lambda <= 1.

Output: docs/phase3/data/island_lru.json.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

from phase2_candidate_c import Island, lam

from alphaqchip.arch.qec_sim import NoiseParams
from alphaqchip.phase2.leakage import LeakageParams, leaky_memory
from alphaqchip.phase2.metrics import ratio_ci

DATA = Path("docs/phase3/data")
SHOTS = {3: 120_000, 5: 80_000, 7: 48_000, 9: 24_000}
SEED = 20261017


@dataclass(frozen=True)
class IslandLRU(Island):
    lru_every: int = 1
    lru_repair: float = 0.0  # per application, removes leakage
    lru_induced_leak: float = 0.0  # per application, on a non-leaked molecule
    lru_disturb: float = 0.0  # per application, qubit process infidelity
    lru_spectator: float = 0.0  # per application, disturbance of a parked neighbour
    t_lru_layer: float = 0.0  # time to give every molecule one application (multiplexed)

    def round_time(self) -> float:
        return super().round_time() + self.t_lru_layer / self.lru_every

    def channels(self) -> tuple[NoiseParams, LeakageParams]:
        n, _ = super().channels()
        k = self.lru_every
        n = replace(n, data_depol=n.data_depol + (self.lru_disturb + self.lru_spectator) / k)
        lk = LeakageParams(self.p_leak_cz, self.round_time() / self.t_exit_storage,
                           self.lru_repair / k, p_leak_round=self.lru_induced_leak / k)
        return n, lk


def run_d(isl: Island, ds: tuple[int, ...], seed: int) -> dict[int, dict[str, Any]]:
    n, lk = isl.channels()
    out = {}
    for d in ds:
        t0 = time.time()
        r = leaky_memory(n, lk, d, d, SHOTS[d], seed=seed + d)
        r["runtime_s"] = time.time() - t0
        out[d] = r
    return out


def summarise(runs: dict[int, dict[str, Any]]) -> dict[str, Any]:
    ds = sorted(runs)
    lam_ = {}
    for a, b in itertools.pairwise(ds):
        ra, rb = runs[a], runs[b]
        lam_[f"{a}->{b}"] = ratio_ci(ra["errors"], ra["shots"], ra["rounds"], rb["errors"],
                                     rb["shots"], rb["rounds"])
    return {"per_round": {d: runs[d]["per_round"] for d in ds},
            "errors": {d: runs[d]["errors"] for d in ds}, "Lambda": lam_,
            "stationary_leak": runs[ds[0]]["stationary_leaked_fraction"]}


def operating_points(lru: dict[str, Any]) -> dict[str, Any]:
    """Average of the ancilla (NV flag) and data (molecule flag) operating points at the
    chosen pulse length, and the spectator disturbance vs distance."""
    rows = lru["rows"]
    nv = next(r for r in rows if r["group"] == "nv_width_noise"
              and r["config"]["flag_widths"] == 2.0 and r["config"]["sigma_flag_hz"] == 50e3)
    mol = next(r for r in rows if r["group"] == "molecule_width"
               and r["config"]["flag_widths"] == 2.0)
    spect: dict[float, dict[str, float]] = {}
    for r in rows:
        # the improved design: NV flag referenced in mS = -1 (ancillas), molecule flag (data)
        if r["group"] not in ("nv_ref-1_spectator", "molecule_spectator"):
            continue
        if r["config"]["spectator"] == "parked":
            rr = r["config"]["r_ts_nm"]
            s = spect.setdefault(rr, {"spectator": 0.0, "induced": 0.0, "n": 0})
            s["spectator"] += r["spectator_disturbance"]
            s["induced"] += r["p_leak_induced"]
            s["n"] += 1
    spect = {k: {"spectator": v["spectator"] / v["n"], "induced": v["induced"] / v["n"]}
             for k, v in spect.items()}
    return {
        "repair": 0.5 * (nv["repair_success"] + mol["repair_success"]),
        "induced_isolated": 0.5 * (nv["p_leak_induced"] + mol["p_leak_induced"]),
        "disturb": 0.5 * ((1 - nv["qubit_fidelity"]) + (1 - mol["qubit_fidelity"])),
        "t_coherent": 0.5 * (nv["added_time_coherent_s"] + mol["added_time_coherent_s"]),
        "spectator_by_r": spect,
    }


def main() -> None:
    t0 = time.time()
    out: dict[str, Any] = {}
    # ---------------------------------------------------------------- B1 reproduction
    cc = json.loads(Path("docs/phase2/data/candidate_c.json").read_text())
    ref = cc["refined_100k_64k_shots"]
    repro = {}
    for name, isl in (("no LRU", replace(Island(), lru=0.0)),
                      ("baseline (plausible, LRU 0.5)", Island())):
        r = lam(isl, shots=(100_000, 64_000), seed=21)
        repro[name] = {"Lambda_rerun": r["Lambda_ratio"],
                       "Lambda_phase2": ref[name]["Lambda_ratio"],
                       "errors_rerun": [r["errors5"], r["errors7"]],
                       "errors_phase2": [ref[name]["errors5"], ref[name]["errors7"]]}
        print("B1", name, repro[name], flush=True)
    out["b1_reproduction"] = repro
    out["b1_classification"] = {
        "0.92": "simulated logical-error ratio (Phase II island model, no leakage removal)",
        "2.08-2.19": "simulated ratio conditional on H10 (a free 50 % LRU): not physical",
        "1.73": "scalar trajectory correction from 5 molecules / 3 rounds: an approximation, "
                "used here only as a pessimistic bracket",
    }
    # ---------------------------------------------------------------- B3 explicit LRU
    lru = json.loads((DATA / "nc60_lru.json").read_text())
    op = operating_points(lru)
    out["operating_point"] = op
    base = Island()
    scen = {}
    # no removal at these shots (the reference for pass / fail)
    scen["no LRU"] = summarise(run_d(replace(base, lru=0.0), (3, 5, 7, 9), SEED))
    print("no LRU", scen["no LRU"]["Lambda"], flush=True)
    for r_lru in sorted(op["spectator_by_r"]):
        sp = op["spectator_by_r"][r_lru]
        k_sub = max(1.0, math.sqrt(3) / 2 * (r_lru / base.pitch_nm) ** 2 / base.n_classes)
        t_layer = k_sub * (op["t_coherent"] + 5e-6)
        for every in (1, 2, 4):
            isl = IslandLRU(lru=0.0, lru_every=every, lru_repair=op["repair"],
                            lru_induced_leak=op["induced_isolated"] + sp["induced"],
                            lru_disturb=op["disturb"], lru_spectator=sp["spectator"],
                            t_lru_layer=t_layer)
            name = f"R_LRU {r_lru:g} nm, every {every} rounds"
            res = summarise(run_d(isl, (3, 5, 7, 9), SEED + 7 * every + int(r_lru)))
            res.update({"round_time_us": isl.round_time() * 1e6, "k_sub_lru": k_sub,
                        "t_layer_us": t_layer * 1e6})
            scen[name] = res
            print(name, f"round {isl.round_time() * 1e6:.0f} us", res["Lambda"],
                  {d: f"{v:.2e}" for d, v in res["per_round"].items()},
                  f"({time.time() - t0:.0f} s)", flush=True)
    out["scenarios"] = scen
    # the best explicit scenario with the pessimistic coherent-error bracket (not validated)
    best = max((k for k in scen if k != "no LRU"),
               key=lambda k: scen[k]["Lambda"]["5->7"]["Lambda"])
    out["best_scenario"] = best
    out["runtime_s"] = time.time() - t0
    (DATA / "island_lru.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
