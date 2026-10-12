"""Phase II Task 4: constrained architecture search, run after the benchmark models were validated.

**Grammar.** Every design is a choice of:
- **platform and memory assignment:** an electron ancilla with nuclear data (NV-13C or PL6-29Si),
  or the molecular island (N@C60, candidate C);
- **data-coupling regime:** strong (>= 1 MHz) or weak (5-50 kHz);
- **readout strategy:** repetitive QND through a readout nucleus, with photon collection 1x /
  10x / 100x Dréau;
- **initialisation:** computed optical pumping, or heralded / improved (p+1 = 1e-3);
- **control:** standard 0 <-> -1 pulses, or spin-1 decoupling of +1 sojourns (what-if);
- **code:** phase-flip-3 (a repetition code against dephasing only: a memory diagnostic,
  not a logical qubit) or [[5,1,3]] (the smallest code correcting any single-qubit error);
- **thermal environment:** 300 / 250 / 200 / 137 K (NV T1 from the Cambria fit; PL6 T1 is known
  only at room temperature).

**Conservative filters, before any simulation** (each with the evidence behind it):
- F1. Strongly coupled data with optical readout of the same electron: rejected. Every
  readout repetition that finds the electron in m_s = -1 repumps it through the metastable
  singlet at a random time (~100-300 ns), imprinting a random phase of order 2 pi A x 300 ns
  on each data nucleus: ~2 rad at 1 MHz, so the stored coherence is randomised
  (data/candidates_ab_grid.json, PL6 proxy rows). Populations survive, which is why a
  strongly coupled nucleus still works as a readout ancilla.
- F2. PL6 below 295 K: rejected for lack of data (T1(T) of PL6 unmeasured), not on physics.
- F3. 1x collection at >= 250 K with weak coupling: rejected. The data saturate (grid rows).
- F4. Heterogeneous designs need every interface operation physically specified. The only one
  specified here is the molecular island's NV readout (candidate C); it is taken from
  data/candidate_c.json.

**Evaluation.** Survivors go through the validated sampler (alphaqchip.qec.nv_rt_register). The
outputs are the logical error per round, the round time, the break-even margin against the
best demonstrated physical memory at that temperature, and the list of unmeasured
capabilities.

Output: docs/phase2/data/archsearch.json.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from alphaqchip.qec.nv_rt_register import (
    FIVE_QUBIT,
    PHASE_FLIP,
    NVRTParams,
    Readout,
    baseline_dark,
    baseline_illuminated,
    evaluate,
    ideal_register,
    init_populations,
)
from alphaqchip.spin import nv_relaxation

OUT = Path("docs/phase2/data")
SHOTS = {"train_shots": 120_000, "test_shots": 60_000}
SEED = 20261014
COLLECTION = {"1x": (20000, 0.01), "10x": (2000, 0.02), "100x": (200, 0.03)}


@dataclass(frozen=True)
class Design:
    platform: str  # "NV" or "PL6"
    temperature_k: float
    coupling_hz: float
    collection: str
    init: str  # "computed" or "improved"
    plus_one_decoupling: bool
    code: str  # "phase_flip_3" or "five_qubit"


def unmeasured(d: Design) -> list[str]:
    out = []
    if d.collection != "1x":
        out.append(f"photon collection {d.collection} Dreau (nanophotonics)")
    if d.init == "improved":
        out.append("initialisation leakage into +1 <= 1e-3 (heralded or improved pumping)")
    if d.plus_one_decoupling:
        out.append("spin-1 decoupling of +1 sojourns during CROT gates")
    if d.platform == "PL6":
        out += ["room-temperature QND readout of a PL6 readout nucleus",
                "PL6 optical-cycle back-action (NV proxy used)"]
        if d.coupling_hz < 1e6:
            out.append("weakly coupled data nuclei near PL6 (uncharacterised at 295 K)")
    if d.code == "five_qubit":
        out.append("five weakly coupled data nuclei with selective CROTs")
    if d.temperature_k < 290:
        out.append(f"operation at {d.temperature_k:.0f} K (cryostat or cold stage)")
    return out


def filters(d: Design) -> list[str]:
    why = []
    if d.coupling_hz >= 1e6:
        why.append("F1: strongly coupled data scrambled by the optical readout")
    if d.platform == "PL6" and d.temperature_k < 295:
        why.append("F2: PL6 T1(T) unmeasured below room temperature")
    if d.collection == "1x" and d.temperature_k >= 250 and d.coupling_hz <= 50e3:
        why.append("F3: 1x collection saturates the memory at >= 250 K")
    return why


def params(d: Design) -> NVRTParams:
    reps, err = COLLECTION[d.collection]
    ro = Readout(f"{reps}x6us", err, reps, 6e-6, 1e-6, f"{d.collection} collection")
    if d.platform == "NV":
        t1 = nv_relaxation.t1(d.temperature_k)
        g_o = nv_relaxation.gamma(d.temperature_k) / nv_relaxation.omega(d.temperature_k)
    else:
        t1, g_o = 149e-6, 1.0
    _, pm, pp = init_populations()
    p_plus = 1e-3 if d.init == "improved" else pp
    p_minus = 1e-3 if d.init == "improved" else pm
    n = 5 if d.code == "five_qubit" else 3
    return NVRTParams(ideal_register(n, d.coupling_hz), ro, t1=t1, gamma_over_omega=g_o,
                      p_plus=p_plus, p_minus=p_minus, plus_one_dephasing=not d.plus_one_decoupling,
                      label=json.dumps(asdict(d)))


def baseline(d: Design, t: float) -> dict[str, float]:
    """Best demonstrated physical memory over the same time: the illuminated 13C (Maurer 2012,
    room temperature), plus the dark 13C. Below 290 K this is a lenient baseline (colder
    physical memories are better and unmeasured here), so a break-even found there would be
    optimistic and would need a measured cold baseline before it could be claimed."""
    return {"illuminated_13C": baseline_illuminated(t), "dark_13C": baseline_dark(t)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    space = [Design(*x) for x in itertools.product(
        ("NV", "PL6"), (300.0, 250.0, 200.0, 137.0), (20e3, 2e6), ("1x", "10x", "100x"),
        ("computed", "improved"), (False, True), ("phase_flip_3", "five_qubit"))]
    rejected, survivors = [], []
    for d in space:
        why = filters(d)
        (rejected if why else survivors).append((d, why))
    evaluated = []
    for d, _ in survivors:
        prm = params(d)
        code = FIVE_QUBIT if d.code == "five_qubit" else PHASE_FLIP
        r = evaluate(code, prm, rounds=(1, 2, 3), seed=SEED, **SHOTS)
        t = r["round_time_s"]
        base = baseline(d, t)
        row = {"design": asdict(d), "round_time_s": t, "eps_round": r["eps_round"],
               "eps_round_upper": r["eps_round_upper"], "saturated": r["saturated"],
               "baseline": base,
               # a saturated memory has no error rate to compare: margin 0 (a failure)
               "margin_vs_illuminated": (0.0 if r["saturated"]
                                         else base["illuminated_13C"] / r["eps_round"]
                                         if r["eps_round"] > 0 else math.inf),
               "break_even_illuminated": (not r["saturated"])
               and r["eps_round_upper"] < base["illuminated_13C"],
               "beats_dark_13C": (not r["saturated"]) and r["eps_round_upper"] < base["dark_13C"],
               "unmeasured": unmeasured(d)}
        evaluated.append(row)
        print(f"{d.platform} {d.temperature_k:.0f}K A={d.coupling_hz / 1e3:g}kHz "
              f"{d.collection} {d.init} dec={d.plus_one_decoupling}: eps {r['eps_round']:.4f} "
              f"t {t * 1e3:.2f} ms vs illum {base['illuminated_13C']:.4f} "
              f"(margin {row['margin_vs_illuminated']:.3g})", flush=True)
    # Pareto: minimise eps/baseline margin^-1, maximise temperature, minimise unmeasured count
    def objs(r: dict[str, Any]) -> tuple[float, float, float]:
        m = r["margin_vs_illuminated"]
        return (-(m if math.isfinite(m) else 1e9), -r["design"]["temperature_k"],
                len(r["unmeasured"]))
    front = []
    for r in evaluated:
        o = objs(r)
        if not any(all(a <= b for a, b in zip(objs(s), o, strict=True)) and objs(s) != o
                   for s in evaluated):
            front.append(r)
    out = {"space_size": len(space), "rejected": [{"design": asdict(d), "why": w}
                                                  for d, w in rejected],
           "evaluated": evaluated, "pareto": front, "shots": SHOTS, "seed": SEED,
           "runtime_s": time.time() - t0}
    (OUT / "archsearch.json").write_text(json.dumps(out, indent=1, default=float))
    print(f"{len(space)} designs, {len(rejected)} rejected by filters, {len(evaluated)} "
          f"evaluated, {len(front)} on the Pareto front", flush=True)


if __name__ == "__main__":
    main()
