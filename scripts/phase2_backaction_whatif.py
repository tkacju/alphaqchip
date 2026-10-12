"""Phase II, candidate B: is readout back-action the binding term at 300 K?

The best 300 K design from the architecture search (NV, 20 kHz data, 100x collection, improved
initialisation, +1 decoupling), the same at 10x collection (closer to demonstrated photonics), and
both without the initialisation and decoupling what-ifs, are re-evaluated with the readout
dwell-time variance scaled:
- **2:** the scale that would match Unden et al. 2016. The rate model reproduces at most half of
  their measured decoherence (`NVRTParams.backaction_scale`, scripts/rt_validation.py).
- **1:** the rate model.
- **0.1 / 0.01 / 0:** what-ifs.

**Physical reading of the small scales.** Data stored in a decoherence-protected pair of nuclei
with equal A_zz (Reiserer et al., PRX 6, 021040 (2016), cryogenic NV) see only the mismatch
dA of the common random phase, so the scale is (dA/A)^2. The pair must be decoded for each
gate, and that dark-time overhead is NOT modelled here. The rows are therefore an upper bound
on what such an encoding could gain, not a design.

Output: docs/phase2/data/backaction_whatif.json.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from dataclasses import replace
from pathlib import Path

from phase2_archsearch import SEED, SHOTS, Design, baseline, params, unmeasured

from alphaqchip.qec.nv_rt_register import FIVE_QUBIT, PHASE_FLIP, evaluate

OUT = Path("docs/phase2/data")
SCALES = (2.0, 1.0, 0.1, 0.01, 0.0)


#: (collection, init, +1 decoupling, scales): the best design at 100x and at 10x (near the
#: state of the art), and both without the initialisation and decoupling what-ifs
VARIANTS = (("100x", "improved", True, SCALES), ("10x", "improved", True, SCALES),
            ("100x", "computed", False, (1.0, 0.01)), ("10x", "computed", False, (1.0, 0.01)))


def main() -> None:
    t0 = time.time()
    rows = []
    for (coll, init, dec, scales), (code_name, code) in itertools.product(
            VARIANTS, (("phase_flip_3", PHASE_FLIP), ("five_qubit", FIVE_QUBIT))):
        d = Design("NV", 300.0, 20e3, coll, init, dec, code_name)
        for s in scales:
            prm = replace(params(d), backaction_scale=s, readout_backaction=s > 0)
            r = evaluate(code, prm, rounds=(1, 2, 3), seed=SEED, **SHOTS)
            base = baseline(d, r["round_time_s"])["illuminated_13C"]
            eps = r["eps_round"]
            row = {"code": code_name, "collection": coll, "init": init,
                   "plus_one_decoupling": dec, "backaction_scale": s,
                   "round_time_s": r["round_time_s"], "eps_round": eps,
                   "eps_round_upper": r["eps_round_upper"], "saturated": r["saturated"],
                   "illuminated_13C": base,
                   "margin": 0.0 if r["saturated"] else (base / eps if eps > 0 else math.inf),
                   "break_even": (not r["saturated"]) and r["eps_round_upper"] < base,
                   "unmeasured": unmeasured(d) + ([f"back-action variance x{s:g} (e.g. a "
                                                   "protected nuclear-pair encoding)"]
                                                  if s < 1 else [])}
            rows.append(row)
            print(f"{code_name} {coll} {init} dec={dec} scale {s:g}: eps {eps:.5f} (up "
                  f"{r['eps_round_upper']:.5f}) vs {base:.5f} margin {row['margin']:.3g}",
                  flush=True)
    out = {"design": "NV 300 K, 20 kHz data", "rows": rows,
           "shots": SHOTS, "seed": SEED, "runtime_s": time.time() - t0}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "backaction_whatif.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
