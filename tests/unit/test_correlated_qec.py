"""Surface-code memories with correlated spin-flip errors (alphaqchip.qec.correlated)."""

from __future__ import annotations

import math

import pytest

pytest.importorskip("stim")
pytest.importorskip("pymatching")

from alphaqchip.qec.correlated import (
    FlipModel,
    MemoryChannels,
    build_memory,
    fit_lambda,
    sample_memory,
)
from alphaqchip.spin import flip_statistics as fs

CH = MemoryChannels(1.7e-3, 1.2e-3, 0.027, 0.0, 0.0099, (0.043, 0.043, 0.914))


def _model(q: float = 0.0023) -> FlipModel:
    stats = fs.FlipStats("test", ((1, "flip", q),), (q / 2, q / 2, 0.002), 0.0)
    partner = fs.FlipStats("partner", ((1, "flip", 0.0026),), (0.0, 0.0, 0.0), 0.0)
    return FlipModel(2.0, 6.5e6, 0.773e-6, stats, 0.002, partner, 22.9e6, 1.655)


def _close(a: dict, b: dict, sigmas: float = 4.0) -> bool:
    pa, pb = a["errors"] / a["shots"], b["errors"] / b["shots"]
    sigma = math.sqrt(pa * (1 - pa) / a["shots"] + pb * (1 - pb) / b["shots"])
    return abs(pa - pb) <= sigmas * sigma


@pytest.mark.parametrize("tailored", [False, True])
def test_chunked_simulation_reproduces_stims_sampler(tailored: bool) -> None:
    kw = {"shots": 20_000, "seed": 3, "tailored": tailored}
    ind = sample_memory(CH, _model(), 3, "x", mode="independent", **kw)
    chk = sample_memory(CH, _model(), 3, "x", mode="check", **kw)
    assert ind["errors"] > 50
    assert _close(ind, chk)


def test_correlated_flips_cost_more_than_their_marginals() -> None:
    kw = {"shots": 20_000, "seed": 5}
    ind = sample_memory(CH, _model(), 5, "x", mode="independent", **kw)
    cor = sample_memory(CH, _model(), 5, "x", mode="correlated", **kw)
    # the same per-qubit Z rate as the independent channel (within 10 %)...
    z_ind = CH.idle * (CH.split[2] + CH.split[1])
    assert cor["z_from_events"] + 0.002 == pytest.approx(z_ind, rel=0.1)
    # ...but more logical errors
    assert cor["errors"] > 1.2 * ind["errors"]


def test_tailored_circuit_swaps_x_and_z_on_one_colour() -> None:
    px, py, pz = (CH.idle * f for f in CH.split)
    channels = [
        (tuple(round(a, 12) for a in inst.gate_args_copy()), len(inst.targets_copy()))
        for inst in build_memory(CH, 3, "z", tailored=True).flattened()
        if inst.name == "PAULI_CHANNEL_1"
    ]
    plain = (round(px, 12), round(py, 12), round(pz, 12))
    swapped = (round(pz, 12), round(py, 12), round(px, 12))
    assert {args for args, _ in channels} == {plain, swapped}
    # 9 data qubits of d = 3: 5 of one colour, 4 of the other, every round
    assert sorted({n for _, n in channels}) == [4, 5]
    untailored = {
        tuple(round(a, 12) for a in inst.gate_args_copy())
        for inst in build_memory(CH, 3, "z").flattened()
        if inst.name == "PAULI_CHANNEL_1"
    }
    assert untailored == {plain}


def test_fit_lambda_recovers_a_known_suppression() -> None:
    rows = [{"d": d, "p_round": 0.1 * 2.0 ** (-(d + 1) / 2), "errors": 1000} for d in (3, 5, 7)]
    fit = fit_lambda(rows)
    assert fit["lambda"] == pytest.approx(2.0, rel=1e-9)
    assert fit["targets"]["1e-06"]["cells"] == 2 * fit["targets"]["1e-06"]["d"] ** 2 - 1
