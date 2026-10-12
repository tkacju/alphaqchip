"""Phase II Task 2: the PL6 room-temperature register benchmark against the measured coherences.

Config: configs/phase2/sic_pl6_register.yaml (every parameter with its evidence record).
Model: alphaqchip.phase2.sic (exact 12-level Lindblad dynamics: S = 1 electron, two 29Si).

**What it checks:**
1. **Electron-involving states** (e-n1 Bell, GHZ): the coherence of the state against the
   measured value. The only electron-dephasing input is the same centre's T2* (quasi-static,
   21-point Gauss-Hermite).
2. **Nuclear states with the electron in -1** (n1-n2 Bell, the stored Bell state): the
   lifetime against T1 in [146, 188] us and the unmeasured r = gamma/Omega in [0, 2]. The
   result is the r interval that reproduces each measurement within the tolerance.
3. **The discriminating prediction:** parking the electron in m_s = 0 instead of -1 gives
   1.5 T1, independent of r. Measured against the -1 lifetime, it gives r directly.

A reproduced number with a fitted r is a consistency check, not an independent validation.

Output: docs/phase2/data/sic_benchmark.json.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from alphaqchip.phase2.sic import PL6Register, coherence_lifetime

CONFIG = Path("configs/phase2/sic_pl6_register.yaml")
OUT = Path("docs/phase2/data")
R_GRID = (0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0)


def load() -> dict[str, Any]:
    return yaml.safe_load(CONFIG.read_text())


def register(cfg: dict[str, Any], t1_us: float, r: float) -> PL6Register:
    reg = cfg["register"]
    e = reg["electron"]
    return PL6Register(d_hz=e["zfs_D_MHz"] * 1e6, b_t=reg["field_T"],
                       a_zz=tuple(n["A_zz_MHz"] * 1e6 for n in reg["nuclei"]),  # type: ignore[arg-type]
                       t1=t1_us * 1e-6, r_dq=r, t2_star_e=e["T2_star_us"]["value"] * 1e-6)


def r_interval(t1_us: float, value_us: float, sd_us: float, k: float) -> list[float]:
    """r such that 3 T1 / (1 + r) lies within value +- k sd (analytical slow-jump limit)."""
    hi_t, lo_t = value_us + k * sd_us, max(1e-9, value_us - k * sd_us)
    return [max(0.0, 3 * t1_us / hi_t - 1), max(0.0, 3 * t1_us / lo_t - 1)]


def main() -> None:
    t0 = time.time()
    cfg = load()
    k = cfg["tolerance_sigma"]
    t1s = sorted({cfg["register"]["electron"]["T1_us"]["value"],
                  *cfg["register"]["electron"]["T1_us"]["range"]})
    out: dict[str, Any] = {"config": str(CONFIG), "tolerance_sigma": k, "targets": []}
    for tg in cfg["targets"]:
        val, sd = tg["coherence_us"]
        row: dict[str, Any] = {"state": tg["state"], "measured_us": [val, sd],
                               "record": tg["record"]}
        if tg["electron_coherence"]:
            reg = register(cfg, cfg["register"]["electron"]["T1_us"]["value"], 1.0)
            times = np.linspace(0.0, 6e-6, 241)
            res = coherence_lifetime(reg, tuple(tg["a"]), tuple(tg["b"]), times, True)
            model = res["t_1e_s"] * 1e6
            row.update({"model_us": model, "ratio_measured_to_model": val / model,
                        "reproduced": abs(model - val) <= k * sd,
                        "note": "the model's only electron dephasing is the centre's T2*"})
        else:
            times = np.logspace(-6, math.log10(3e-3), 200)
            grid = []
            for t1 in t1s:
                for r in R_GRID:
                    reg = register(cfg, t1, r)
                    res = coherence_lifetime(reg, tuple(tg["a"]), tuple(tg["b"]), times, False)
                    grid.append({"T1_us": t1, "r": r, "model_us": res["t_1e_s"] * 1e6,
                                 "analytic_3T1_over_1pr_us": 3 * t1 / (1 + r)})
            row["grid"] = grid
            row["r_interval_within_tolerance"] = {str(t1): r_interval(t1, val, sd, k)
                                                  for t1 in t1s}
            row["reproduced"] = any(abs(g["model_us"] - val) <= k * sd for g in grid)
            row["note"] = "consistency check with r fitted, not an independent validation"
        out["targets"].append(row)
        print(row["state"], "reproduced" if row["reproduced"] else "NOT reproduced",
              {kk: v for kk, v in row.items() if kk in ("model_us", "r_interval_within_tolerance")},
              flush=True)
    # discriminating prediction: park in m_s = 0
    pred = []
    for t1 in t1s:
        reg = register(cfg, t1, 1.0)
        times = np.logspace(-6, math.log10(3e-3), 200)
        res = coherence_lifetime(reg, (0, 0, 1), (0, 1, 0), times, False)
        pred.append({"T1_us": t1, "model_us_ms0": res["t_1e_s"] * 1e6,
                     "analytic_1p5_T1_us": 1.5 * t1})
    out["prediction_park_in_ms0"] = {
        "rows": pred,
        "test": "store the n1-n2 Bell state with the electron in m_s = 0: the slow-jump model "
                "predicts 1.5 T1 for any r; the ratio tau(-1)/tau(0) = 2/(1 + r) gives r",
    }
    out["runtime_s"] = time.time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "sic_benchmark.json").write_text(json.dumps(out, indent=1, default=float))
    print(f"done in {out['runtime_s']:.0f} s")


if __name__ == "__main__":
    main()
