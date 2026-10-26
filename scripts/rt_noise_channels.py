"""Machine-readable physical noise channels of the room-temperature NV register (deliverable 4).

For each parameter set and each stabilizer support, this writes:
- the probability that the syndrome bit flips;
- per-data-qubit Z marginals: dark period (+1 bursts) and readout back-action;
- the distribution of the number of data qubits hit together, with the binomial an
  independent-error model with the same marginals would predict;
- the joint (syndrome flip, data Z-string) distribution, exhaustive for n <= 5;
- durations, the readout dwell-time standard deviation, and the provenance of every input.

Output: results/rt_program/noise_channels.json; Stim circuits of the independent-marginal
approximation in results/rt_program/circuits/.

    PYTHONPATH=src python scripts/rt_noise_channels.py
"""

from __future__ import annotations

import itertools
import json
from dataclasses import asdict
from math import comb
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.qec.nv_rt_register import (
    FIVE_QUBIT,
    READOUT_DREAU,
    NoiseSampler,
    NVRTParams,
    Readout,
    build_css,
    ideal_register,
    init_populations,
    rotated_surface_code,
)

OUT = Path("results/rt_program")
SEED = 20261011
N_SAMPLES = 400_000


def channel(prm: NVRTParams, support: list[int], rng: np.random.Generator) -> dict[str, Any]:
    smp = NoiseSampler(prm, rng)
    flip, zd = smp.dark(support, N_SAMPLES)
    zr = smp.readout(N_SAMPLES)
    n = zd.shape[1]
    z_all = zd ^ zr
    hits = np.bincount(z_all.sum(axis=1), minlength=n + 1) / N_SAMPLES
    marg = z_all.mean(axis=0)
    p_mean = float(marg.mean())
    indep = [comb(n, k) * p_mean**k * (1 - p_mean) ** (n - k) for k in range(n + 1)]
    joint: dict[str, float] = {}
    if n <= 5:
        keys = flip.astype(int) * (1 << n) + (z_all.astype(int) * (1 << np.arange(n))).sum(axis=1)
        counts = np.bincount(keys, minlength=1 << (n + 1)) / N_SAMPLES
        for f, bits in itertools.product((0, 1), range(1 << n)):
            p = float(counts[f * (1 << n) + bits])
            if p > 0:
                zs = "".join("Z" if (bits >> q) & 1 else "I" for q in range(n))
                joint[f"{'X' if f else 'I'}e|{zs}"] = p
    return {
        "support": support,
        "syndrome_flip": float(flip.mean()),
        "data_z_dark": zd.mean(axis=0).tolist(),
        "data_z_readout": zr.mean(axis=0).tolist(),
        "hit_count_distribution": hits.tolist(),
        "hit_count_independent_model": indep,
        "joint_syndrome_flip_and_data_z": joint,
        "samples": N_SAMPLES,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "circuits").mkdir(exist_ok=True)
    _, pm, pp = init_populations(50e6)
    sets = {
        "realistic_ideal_gates_30kHz": NVRTParams(
            ideal_register(5, 30e3), READOUT_DREAU, p_plus=pp, p_minus=pm
        ),
        "bound_30kHz": NVRTParams(
            ideal_register(5, 30e3),
            Readout("bound_300_whatif", 0.0, 300, 6e-6),
            p_plus=0.0,
            p_minus=0.0,
        ),
    }
    out: dict[str, Any] = {
        "seed": SEED,
        "model": "alphaqchip.qec.nv_rt_register.NoiseSampler",
        "pauli_twirl_check": "statevector coherent vs twirled agree within statistics "
        "(results/rt_program/nv_slice.json, tests/unit/test_rt_nv.py)",
        "sets": {},
    }
    rng = np.random.default_rng(SEED)
    for name, prm in sets.items():
        smp = NoiseSampler(prm, rng)
        out["sets"][name] = {
            "params": {k: v for k, v in asdict(prm).items() if k != "register"},
            "register": asdict(prm.register),
            "readout_dwell_sd_s": smp.sd_x,
            "stabilizers": {
                s: channel(prm, [i for i, op in enumerate(s) if op != "I"], rng)
                for s in FIVE_QUBIT.stabilizers
            },
        }
        code = rotated_surface_code(3)
        css_prm = NVRTParams(
            ideal_register(9, 30e3), prm.readout, p_plus=prm.p_plus, p_minus=prm.p_minus
        )
        _, indep = build_css(code, css_prm, 3, "x", NoiseSampler(css_prm, rng))
        (OUT / "circuits" / f"surface_d3_x_3rounds_{name}_independent.stim").write_text(str(indep))
    (OUT / "noise_channels.json").write_text(json.dumps(out, indent=1))
    for name, s in out["sets"].items():
        ch = next(iter(s["stabilizers"].values()))
        print(
            name,
            "flip",
            round(ch["syndrome_flip"], 4),
            "hits",
            np.round(ch["hit_count_distribution"], 5),
            "independent",
            np.round(ch["hit_count_independent_model"], 5),
        )


if __name__ == "__main__":
    main()
