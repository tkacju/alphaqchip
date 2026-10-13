"""Phase IV, Task 1: the complete target-flag-environment channel of the leakage repair.

**Steps:**
1. **Reproduction.** Without an echo and with per-realisation phase calibration, the new
   channel must reproduce the Phase III `characterise()` row.
2. **Transfer tables.** P(target leaked after, flag class after | target class, flag level
   before) for:
   - the NV flag (reference -1 and 0) and the molecular flag;
   - with and without the echo;
   - no spectator, a parked same-class spectator at 25 nm, and an active one.
   The qubit process fidelity is computed against the noise-free deterministic phase.
3. **Resets:**
   - NV optical reset (Robledo 2011: 0.3 % preparation error);
   - NV-mediated reset of a molecular flag (exact few-body, with variations);
   - measurement-based reset (Protocol B).
4. **Repeated cycles:** hundreds of leak-in / repair / reset cycles on the exact density
   matrix. They give the stationary residual flag, the leaked fraction and the coherence
   decay per cycle.

Output: docs/phase4/data/flag_channel.json.
"""

from __future__ import annotations

import json
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

from alphaqchip.phase3.nc60_lru import LRUConfig, characterise
from alphaqchip.phase4.flag_channel import (
    ChannelSpec,
    MolResetConfig,
    measurement_reset,
    molecule_reset_channel,
    nv_reset,
    repeated_cycles,
    transfer_table,
)

OUT = Path("docs/phase4/data")


def base_cfgs() -> dict[str, LRUConfig]:
    nv = LRUConfig(flag="nv", nv_reference=-1.0, sigma_flag_hz=50e3, flag_widths=2.0,
                   repair_widths=2.0)
    return {"nv_ref-1": nv, "nv_ref0": replace(nv, nv_reference=0.0),
            "molecule": replace(nv, flag="molecule", nv_reference=0.0, sigma_flag_hz=12.6e3)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    out: dict[str, Any] = {}
    quick = "--quick" in sys.argv
    gh = 3 if quick else 5
    # 1. reproduction of the Phase III row (NV ref 0, isolated, 50 kHz)
    ref_cfg = replace(base_cfgs()["nv_ref0"], spectator="none")
    ph3 = characterise(ref_cfg, gh=5)
    tt = transfer_table(ChannelSpec(ref_cfg, echo=False, gh=5))
    key = next(k for k in tt["table"] if k.startswith("comp|ref"))
    lkey = next(k for k in tt["table"] if k.startswith("leak|ref"))
    out["reproduction_phase3"] = {
        "phase3": {k: float(ph3[k]) for k in ("p_repaired", "p_leak_induced",
                                              "qubit_fidelity", "p_flag_given_leak")},
        "phase4": {
            "p_repaired": sum(v for k, v in tt["table"][lkey].items() if k.startswith("ok|")),
            "p_leak_induced": sum(v for k, v in tt["table"][key].items()
                                  if k.startswith("leaked|")),
            "qubit_fidelity_per_realisation_calibrated":
                tt["process_fidelity_per_realisation_calibrated"][key.split("|")[1]],
            "qubit_fidelity_noise_free_reference": tt["process_fidelity"][key.split("|")[1]],
            "p_flag_given_leak": sum(v for k, v in tt["table"][lkey].items()
                                     if k.endswith("|flagged"))}}
    print("reproduction", out["reproduction_phase3"], f"({time.time() - t0:.0f} s)", flush=True)
    # 2. transfer tables
    tables = {}
    for name, cfg in base_cfgs().items():
        for spect in ("none", "parked", "active"):
            for echo in (False, True):
                c = replace(cfg, spectator=spect, r_ts_nm=25.0, r_sf_nm=25.0)
                tt = transfer_table(ChannelSpec(c, echo=echo, gh=gh))
                k = f"{name}|{spect}|echo={echo}"
                tables[k] = tt
                ref = next(x for x in tt["table"] if x.startswith("comp|ref"))
                print(k, "F_pro(ref)", round(tt["process_fidelity"][ref.split("|")[1]], 6),
                      "induced", round(sum(v for kk, v in tt["table"][ref].items()
                                            if kk.startswith("leaked|")), 6),
                      f"({time.time() - t0:.0f} s)", flush=True)
    out["transfer_tables"] = tables
    # 3. resets
    out["nv_reset"] = {"ref-1": nv_reset(3e-3, 1e-3, -1.0), "ref0": nv_reset(3e-3, 1e-3, 0.0),
                       "ref-1, 1 % init error": nv_reset(1e-2, 1e-3, -1.0),
                       "ref-1, 0.1 % init error": nv_reset(1e-3, 1e-3, -1.0)}
    mol = {}
    for label, rc in (("base", MolResetConfig()),
                      ("NV noise 20 kHz", MolResetConfig(sigma_nv_hz=20e3)),
                      ("NV noise 80 kHz", MolResetConfig(sigma_nv_hz=80e3)),
                      ("3/J pulses", MolResetConfig(widths=3.0)),
                      ("NV init 0.1 %", MolResetConfig(eps_nv_init=1e-3)),
                      ("NV init 1 %", MolResetConfig(eps_nv_init=1e-2))):
        mol[label] = molecule_reset_channel(rc, gh=gh)
        tr = mol[label]["transition"]
        print("mol reset", label, "flagged->ref", round(tr["-0.5"]["+0.5"], 5), "ref->flagged",
              round(tr["+0.5"]["-0.5"], 5), flush=True)
    out["molecule_reset"] = mol
    out["measurement_reset"] = {"NV majority readout (0.49 %)": measurement_reset(0.0049),
                                "single-shot NV readout (6.8 %, Robledo 2011)":
                                    measurement_reset(0.068)}
    # 4. repeated cycles (no spectator; quasi-static noise frozen per realisation)
    cyc = {}
    n_cyc = 120 if quick else 400
    for name, reset, echo in (("nv_ref-1", "nv", True), ("nv_ref-1", "perfect", True),
                              ("nv_ref-1", "nv", False), ("molecule", "molecule", True),
                              ("molecule", "perfect", True)):
        for p_in in (5e-4, 5e-3):
            spec = ChannelSpec(base_cfgs()[name], echo=echo, gh=3)
            r = repeated_cycles(spec, n_cyc, p_in, reset=reset,
                                mol_reset=mol["base"] if reset == "molecule" else None, gh=3,
                                every=20)
            k = f"{name}|reset={reset}|echo={echo}|p_in={p_in:g}"
            cyc[k] = r
            h = r["history"]
            print(k, "leaked", f"{h['leaked'][-1]:.2e}", "flag residual",
                  f"{h['flag_residual'][-1]:.2e}", "<X>", f"{h['coherence'][-1]:.4f}",
                  f"({time.time() - t0:.0f} s)", flush=True)
    out["repeated_cycles"] = cyc
    out["runtime_s"] = time.time() - t0
    (OUT / "flag_channel.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
