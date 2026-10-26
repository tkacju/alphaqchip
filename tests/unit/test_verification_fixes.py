"""Model corrections found by verifying the best strict N@C60 results (2026-10-10).

* idle noise keeps its Pauli split (dephasing-dominated) in the Stim circuit;
* strict evaluations calibrate X- and Z-basis memories and keep the lower threshold;
* flips of the partner spins of neighbouring cells dephase the data spin.
"""

from __future__ import annotations

import math

import pytest

from alphaqchip.qec.noise_model import CircuitNoiseModel
from alphaqchip.qec.stim_adapter import build_memory_circuit
from alphaqchip.strict.evaluate import strict_physics
from alphaqchip.strict.nc60 import (
    Combination,
    build,
    coupling_summary,
    default_library,
    partner_distance_nm,
)

stim = pytest.importorskip("stim")


def _noise(**kw):
    base = {
        "p_1q": 0.0,
        "p_2q": 0.0,
        "p_meas": 0.0,
        "p_reset": 0.0,
        "p_idle": 0.03,
        "t_round_s": 1e-6,
    }
    return CircuitNoiseModel(**{**base, **kw})


def test_biased_idle_noise_replaces_the_depolarising_channel():
    plain = str(build_memory_circuit(_noise(), 3))
    assert "DEPOLARIZE1(0.03)" in plain
    biased = str(build_memory_circuit(_noise(idle_pauli=(0.1, 0.1, 0.8)), 3, basis="x"))
    assert "DEPOLARIZE1" not in biased
    assert "PAULI_CHANNEL_1(0.003, 0.003, 0.024)" in biased


def test_pure_dephasing_harms_only_the_x_basis_memory():
    from alphaqchip.qec.pymatching_adapter import sample_logical_errors

    noise = _noise(p_idle=0.04, idle_pauli=(0.0, 0.0, 1.0))
    z_err, _ = sample_logical_errors(
        build_memory_circuit(noise, 3, basis="z"), max_shots=4000, seed=1
    )
    x_err, _ = sample_logical_errors(
        build_memory_circuit(noise, 3, basis="x"), max_shots=4000, seed=1
    )
    assert z_err == 0  # Z errors commute with the Z-basis logical observable
    assert x_err > 50


def test_strict_runs_calibrate_both_memory_bases():
    assert strict_physics().circuit_qec.bases == ("z", "x")


def test_partner_flips_of_neighbouring_cells_enter_the_idle_error():
    from alphaqchip.evaluation.pipeline import Pipeline
    from alphaqchip.evaluation.toy_stages import (
        ToyCellNoiseStage,
        ToyCouplingStage,
        ToyGateStage,
        ToyPrefilterStage,
        ToySpinPhysicsStage,
    )
    from alphaqchip.strict.inputs import prepare, substitute

    combo = Combination(
        design="mol_proc",
        data="electron",
        partner="v_b_hbn",
        init="native",
        readout="direct",
        pitch_nm=3.0,
        partner_distance=1.0,
        field_T=0.35,
        temperature_K=250.0,
    )
    cand = substitute(prepare(build(combo)), "bound")
    physics = strict_physics()
    stages = [
        ToyPrefilterStage(),
        ToySpinPhysicsStage(physics),
        ToyCouplingStage(),
        ToyGateStage(physics),
        ToyCellNoiseStage(physics),
    ]
    ev = Pipeline(stages).evaluate(cand, n_samples=1, nominal=True)
    out = {k: float(v.value) for k, v in ev.outputs.items() if k.startswith("noise.")}
    # independent sum over the lattice (6 shells) of <sin^2(pi J_x t u / 2)>
    j_pe = coupling_summary(combo)["J_pe_hz"]
    assert j_pe is not None
    r = partner_distance_nm(combo, default_library())
    t = out["noise.t_round"]
    q = -math.expm1(-t / (2.0 * 18e-6))  # V_B- T1 = 18 us
    total = 0.0
    for m in range(-6, 7):
        for n in range(-6, 7):
            if m or n:
                d2 = (m * m + n * n) * 9.0 + r * r
                j_x = j_pe * (r**3 / 2.0) * abs(1.0 - 3.0 * r * r / d2) / d2**1.5
                x = math.pi * j_x * t
                total += 0.5 * (1.0 - math.sin(x) / x)
    assert out["noise.p_idle_partner_flips"] == pytest.approx(q * total, rel=1e-9)
    # the Pauli split adds up to the idle error and is dephasing-dominated
    split = [out[f"noise.p_idle_{a}"] for a in "xyz"]
    assert sum(split) == pytest.approx(out["noise.p_idle"], rel=1e-12)
    assert split[2] > 3.0 * split[0]
