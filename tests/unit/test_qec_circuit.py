"""Circuit-level QEC: noise insertion, known threshold, calibration, pipeline stage."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from alphaqchip.qec.noise_model import CircuitNoiseModel

stim = pytest.importorskip("stim")
pytest.importorskip("pymatching")

from alphaqchip.qec.calibration import CalibrationSettings, calibrate  # noqa: E402
from alphaqchip.qec.stim_adapter import build_memory_circuit  # noqa: E402
from alphaqchip.workflows.evaluate_candidate import build_pipeline  # noqa: E402
from tests.conftest import candidate_for  # noqa: E402

FAST = CalibrationSettings(max_shots=40_000, target_errors=150)


def uniform(p: float) -> CircuitNoiseModel:
    return CircuitNoiseModel(p_1q=p, p_2q=p, p_meas=p, p_reset=p, p_idle=p, t_round_s=1e-6)


def _count(circuit: Any) -> dict[str, int]:
    counts: dict[str, int] = {}
    for inst in circuit.flattened():
        width = 2 if inst.name in ("CX", "DEPOLARIZE2") else 1
        counts[inst.name] = counts.get(inst.name, 0) + len(inst.targets_copy()) // width
    return counts


def test_every_gate_gets_its_own_channel() -> None:
    noise = CircuitNoiseModel(
        p_1q=1e-3, p_2q=4e-3, p_meas=2e-3, p_reset=2e-3, p_idle=3e-3, t_round_s=1e-6
    )
    d, rounds = 3, 3
    counts = _count(build_memory_circuit(noise, d, rounds))
    assert counts["DEPOLARIZE2"] == counts["CX"]
    assert counts["DEPOLARIZE1"] == counts["H"] + d * d * rounds  # gates + data idle per round
    ch = noise.stim_channels()
    assert ch["depolarize1"] == pytest.approx(1.5e-3)  # 3 r / 2
    assert ch["depolarize2"] == pytest.approx(5e-3)  # 5 r / 4
    assert noise.scaled(2.0).p_2q == pytest.approx(8e-3)


def test_uniform_circuit_noise_reproduces_the_known_threshold() -> None:
    """Rotated surface code, MWPM, uniform circuit noise: threshold just below 1 %."""
    cal = calibrate(uniform(0.004), 0.004, FAST)
    assert cal.model is not None and cal.threshold_scale is not None
    assert 0.006 < cal.model.threshold < 0.013
    assert cal.crossing is not None and cal.crossing[0] < cal.crossing[2]
    d3, d5, d7 = (p.per_round for p in cal.design_point)
    assert d3 > d5 > d7  # below threshold: larger codes are better
    strong = calibrate(uniform(0.05), 0.05, FAST)  # far above threshold: scrambled
    assert all(p.scrambled and p.per_round == 0.5 for p in strong.design_point)
    assert strong.threshold_scale is not None and strong.threshold_scale < 0.3


def test_calibrations_are_cached_by_noise_mix() -> None:
    first = calibrate(uniform(0.004), 0.004, FAST)
    assert calibrate(uniform(0.004 * (1 + 1e-6)), 0.004, FAST) is first


def test_circuit_stage_replaces_the_toy_law(app_config: Any) -> None:
    from alphaqchip.config import load_config

    cfg, _ = load_config(["physics=circuit"])
    cand = candidate_for("reference/superconducting_transmon")
    ev = build_pipeline(cfg.physics, cfg.cost, cfg.scaling).evaluate(cand, n_samples=64)
    scale = ev.outputs["qec.circuit.threshold_scale"].value
    threshold = ev.outputs["qec.circuit.threshold"].value
    assert scale > 1  # the cryogenic reference is below threshold at circuit level
    assert threshold == pytest.approx(scale * ev.outputs["noise.p_eff"].value, rel=0.05)
    law = next(r for r in ev.results if r.evaluator == "toy.surface_code")
    assert "circuit-level law" in law.outputs["qec.logical_error_per_round"].provenance.notes
    below = ev.outputs["qec.below_threshold_probability"].value  # against the calibrated law
    assert below > 0.5
    assert np.isfinite(ev.outputs["qec.circuit.logical_error_d5"].value)
    assert ev.contains_toy  # toy inputs stay toy after a genuine simulation
    toy = build_pipeline(app_config.physics, app_config.cost, app_config.scaling)
    assert "qec.circuit.threshold" not in toy.evaluate(cand, n_samples=64).outputs


def test_stage_skips_cleanly_without_stim(monkeypatch: pytest.MonkeyPatch) -> None:
    import alphaqchip.qec.pymatching_adapter as adapter
    from alphaqchip.config import load_config

    monkeypatch.setattr(adapter, "is_available", lambda: False)
    cfg, _ = load_config(["physics=circuit"])
    ev = build_pipeline(cfg.physics, cfg.cost, cfg.scaling).evaluate(
        candidate_for("sic/sic_vsi"), n_samples=32
    )
    assert "qec.circuit.threshold" not in ev.outputs
    assert any("circuit-level QEC skipped" in f for f in ev.flags)
