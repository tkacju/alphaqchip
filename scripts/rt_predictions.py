"""Model predictions for the experimental characterisation plan (deliverables 8-9).

Each experiment measures one thing the room-temperature NV verdict rests on:
- M1: the mS = +1 population after optical pumping;
- M2: a data 13C's coherence per cycle of (optical reset + dark DD block of length t);
- M3: a data 13C's dephasing per repetition of a symmetrised nuclear readout;
- M5: the data error per round of a repeated weight-2 parity (Z Z) measurement.

Output: results/rt_program/predictions.json.

    PYTHONPATH=src python scripts/rt_predictions.py
"""

from __future__ import annotations

import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np

from alphaqchip.qec.nv_rt_register import (
    READOUT_DREAU,
    NoiseSampler,
    NVRTParams,
    Readout,
    ideal_register,
    init_populations,
    readout_phase_sd,
)

OUT = Path("results/rt_program")
SEED = 20261011


def main() -> None:
    rng = np.random.default_rng(SEED)
    pred: dict[str, object] = {"seed": SEED}
    pops = {f"{e / 1e6:g}/us": init_populations(e) for e in (5e6, 10e6, 50e6, 200e6)}
    pred["M1_populations_after_pumping"] = {
        k: {"p0": v[0], "p-1": v[1], "p+1": v[2]} for k, v in pops.items()
    }
    _, pm, pp = init_populations(50e6)
    m2 = {}
    for a in (10e3, 30e3):
        for p_plus in (pp, 0.05, 0.0):
            for t in (0.1e-3, 0.5e-3, 2e-3):
                reg = replace(ideal_register(1, a), gate_time=(t,))
                prm = NVRTParams(reg, READOUT_DREAU, p_plus=p_plus, p_minus=p_plus, t_map=0.0)
                _, z = NoiseSampler(prm, rng).dark([0], 400_000)
                m2[f"A{a / 1e3:g}kHz_p+{p_plus:.3f}_t{t * 1e3:g}ms"] = float(z.mean())
    pred["M2_data_Z_per_dark_cycle"] = m2
    m3 = {}
    for n in (100, 1000, 10_000):
        sd = readout_phase_sd(Readout("r", 0.0, n, 6e-6), 50e6)
        for a in (10e3, 30e3):
            var = (2 * math.pi * a * sd) ** 2
            m3[f"N{n}_A{a / 1e3:g}kHz"] = {
                "dwell_sd_s": sd,
                "data_Z_model": 0.5 * (1 - math.exp(-var / 2)),
                "data_Z_if_variance_x10.7_unden": 0.5 * (1 - math.exp(-10.7 * var / 2)),
            }
    pred["M3_data_Z_per_readout"] = m3
    m5 = {}
    for label, ro, ppl in (
        ("dreau_computed_init", READOUT_DREAU, pp),
        ("bound_readout_perfect_init", Readout("b", 0.0, 300, 6e-6), 0.0),
    ):
        prm = NVRTParams(ideal_register(2, 20e3), ro, p_plus=ppl, p_minus=pm if ppl else 0.0)
        m5[label] = NoiseSampler(prm, rng).marginals([0, 1], 400_000)
    pred["M5_parity_round_A20kHz"] = m5
    (OUT / "predictions.json").write_text(json.dumps(pred, indent=1))
    print(json.dumps(pred, indent=1)[:4000])


if __name__ == "__main__":
    main()
