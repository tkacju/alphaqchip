"""Architecture program, Phase 1: reproduce the fullerene-derivative results and audit the
assumptions behind them.

**Reproduce:**
- R4 (strict bound 1.43);
- R4 with the N@C60-C9H8O ZFS (R4-C1);
- R4 with the derivative's coherence (R4-C2, 0.61);
- the Hahn-T2 crossing of the bound (about 15-20 us at the 295 K reference).

**Audit:**
1. **Temperature law.** The pipeline moves the 295 K values to R4's 250 K with an Orbach law
   (gap 32 meV, pristine N@C60). The derivative's measured law above 20 K is a Raman T^2.2 power
   law. Both are evaluated, with T2 tracking T1 as the paper reports above 20 K.
2. **Operating temperature.** R4 runs at 250 K. The derivative is also evaluated at 295 K and
   300 K.
3. **Isotope.** R4 uses 15N (I = 1/2, A = 22 MHz); the measurement is 14N (I = 1, A = 15.86 MHz).
   The 14N molecule is evaluated directly, and what changes is listed.
4. **Hahn vs decoupled coherence.** The pipeline's idle error uses the Hahn T2. A what-if uses
   the CPMG T2 (38.2 us), valid only if every idle period is decoupled and the decoupling is
   compatible with the gates. That is not modelled, so it is labelled.

Output: docs/arch_program/data/phase1_audit.json.

    PYTHONPATH=src:scripts python scripts/arch_phase1_audit.py
"""

from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "arch_program" / "data"
K_B = 8.617333262e-2  # meV/K


def orbach_factor(t_from: float, t_to: float, gap_mev: float = 32.0) -> float:
    """T1(t_to)/T1(t_from) for 1/T1 ~ 1/(exp(gap/kT) - 1)."""
    return math.expm1(gap_mev / (K_B * t_to)) / math.expm1(gap_mev / (K_B * t_from))


def raman_factor(t_from: float, t_to: float, exponent: float = 2.2) -> float:
    """T1(t_to)/T1(t_from) for 1/T1 ~ T^exponent (the derivative's measured law above 20 K)."""
    return (t_from / t_to) ** exponent


def evaluate(spec: dict[str, Any], temperature: float = 250.0, screens: bool = False,
             isotope: int = 15) -> dict[str, Any]:
    from rt_c9h8o_update import _variant
    from verify_best_results import CASES, library_and_combo

    from alphaqchip.core.estimate import Estimate
    from alphaqchip.core.provenance import Provenance
    from alphaqchip.strict.device_screens import ScreenSettings, nc60_hook
    from alphaqchip.strict.evaluate import evaluate_strict
    from alphaqchip.strict.nc60 import build
    from alphaqchip.strict.search import SearchSettings

    lib, combo = library_and_combo(CASES["R4"])
    combo = combo.model_copy(update={"temperature_K": temperature})
    lib = _variant(lib, combo, spec)
    if isotope == 14:
        mol = lib.molecule
        prov = Provenance.design("14N@C60-C9H8O: measured isotope (Chen et al. 2026)")
        mol = mol.model_copy(update={
            "endohedral": mol.endohedral.model_copy(update={"mass_number": 14}),
            "hyperfine": Estimate.exact(15.86, "MHz", prov),
        })
        lib = lib.model_copy(update={"molecule": mol})
    strict = SearchSettings(target_errors=500).strict()
    hook = None
    if screens:
        hook = nc60_hook(combo, lib, ScreenSettings(detail="fast", qec="always"), strict.physics)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = evaluate_strict(build(combo, lib), strict, device=hook)
    out: dict[str, Any] = {"bound": res.bound, "requirement": res.requirement,
                           "t_round_s": res.t_round_s, "walltime_s": time.time() - t0}
    if res.device is not None:
        dev = res.device.to_dict()
        out["screens"] = {r["name"]: r["status"] for r in dev["results"]}
        out["candidate_status"] = res.candidate_status
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    res: dict[str, Any] = {}
    zfs = {"static_zfs_MHz": 17.17}
    coh = {"T1_us": 174.0, "T2_us": 7.63, "ref_K": 295.0, "inner_T2_over_T1": 7.63 / 174.0}
    # 1. reproduce
    res["reproduce"] = {
        "R4": evaluate({"title": "R4"}, screens=True),
        "R4-C1": evaluate({"title": "R4-C1", **zfs}, screens=True),
        "R4-C2": evaluate({"title": "R4-C2", **zfs, **coh}, screens=True),
    }
    print("reproduce:", {k: round(v["bound"], 3) for k, v in res["reproduce"].items()}, flush=True)
    # 2. temperature law (250 K operating point)
    f_orb, f_ram = orbach_factor(295.0, 250.0), raman_factor(295.0, 250.0)
    raman_coh = {"T1_us": 174.0 * f_ram, "T2_us": 7.63 * f_ram, "ref_K": 250.0,
                 "inner_T2_over_T1": 7.63 / 174.0}
    res["temperature_law"] = {
        "T1_factor_295_to_250K": {"orbach_32meV": f_orb, "raman_T^2.2_measured": f_ram},
        "T1_factor_295_to_300K": {"orbach_32meV": orbach_factor(295.0, 300.0),
                                  "raman_T^2.2_measured": raman_factor(295.0, 300.0)},
        "R4-C2_orbach": res["reproduce"]["R4-C2"]["bound"],
        "R4-C2_raman": evaluate({"title": "R4-C2 Raman", **zfs, **raman_coh})["bound"],
    }
    print("temperature law:", res["temperature_law"], flush=True)
    # 3. operating temperature
    res["operating_temperature"] = {
        f"{t:g}K": evaluate({"title": f"R4-C2 at {t} K", **zfs, **coh}, temperature=t)["bound"]
        for t in (250.0, 295.0, 300.0)
    }
    print("operating T:", res["operating_temperature"], flush=True)
    # 4. isotope
    try:
        res["isotope_14N"] = evaluate({"title": "14N R4-C2", **zfs, **coh}, screens=True,
                                      isotope=14)
    except Exception as exc:
        res["isotope_14N"] = {"error": f"{type(exc).__name__}: {exc}"[:400]}
    print("14N:", res["isotope_14N"], flush=True)
    # 5. Hahn vs decoupled idle coherence (what-if)
    dd = dict(coh, T2_us=38.2, inner_T2_over_T1=38.2 / 174.0)
    res["idle_coherence"] = {
        "hahn_7.63us": res["reproduce"]["R4-C2"]["bound"],
        "cpmg_38.2us_whatif": evaluate({"title": "R4-C2 CPMG idle", **zfs, **dd})["bound"],
    }
    print("idle coherence:", res["idle_coherence"], flush=True)
    # 6. T2 requirement restated at the operating temperatures
    req: dict[str, Any] = {}
    for t in (250.0, 295.0):
        for t1 in (174.0, 273.0):
            rows = []
            for t2 in (7.63, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0):
                c = {"T1_us": t1, "T2_us": t2, "ref_K": 295.0,
                     "inner_T2_over_T1": min(t2 / t1, 0.6667)}
                rows.append((t2, evaluate({"title": "scan", **zfs, **c}, temperature=t)["bound"]))
            cross = next((a for a, b in rows if b is not None and b >= 1.0), None)
            req[f"{t:g}K_T1_{t1:g}us"] = {"scan": rows, "first_T2_reaching_bound_1_us": cross}
            print(f"T {t:g} K, T1 {t1:g} us:", rows, flush=True)
    res["t2_requirement_by_operating_temperature"] = req
    (OUT / "phase1_audit.json").write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
