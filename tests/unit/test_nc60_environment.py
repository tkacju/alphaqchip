"""15N@C60 environment study (docs/nc60_environment.md): the NV-partner reset scenario."""

from __future__ import annotations

import pytest

from alphaqchip.architectures import build_candidate
from alphaqchip.config import load_architecture, load_config
from alphaqchip.core.enums import DemonstrationStatus, InitializationMechanism, SourceType
from alphaqchip.workflows.evaluate_candidate import build_pipeline


@pytest.fixture(scope="module")
def pipeline():
    cfg, _ = load_config([])
    return build_pipeline(cfg.physics, cfg.cost, cfg.scaling)


def test_nv_partner_reset_is_labelled_hypothetical():
    init = build_candidate(load_architecture("fullerene/n15_c60_nv_reset")).operation("init_e")
    assert init.initialization is InitializationMechanism.SPIN_TRANSFER
    assert init.demonstration is DemonstrationStatus.HYPOTHETICAL
    # derived from sourced inputs, but the transfer is not demonstrated at room
    # temperature: a heuristic, never an experiment
    assert init.error is not None and init.error.provenance.source_type is SourceType.HEURISTIC
    assert init.error.value == pytest.approx(0.12)
    assert init.duration is not None and init.duration.value == pytest.approx(3.0)  # us


def test_partner_reset_removes_the_thermal_reset_bottleneck(pipeline):
    def noise(option):
        ev = pipeline.evaluate(build_candidate(load_architecture(option)), n_samples=64, seed=1)
        return ev.outputs["noise.p_reset"].value, ev.outputs["noise.t_round"].value

    p_thermal, t_thermal = noise("fullerene/n15_c60_literature")
    p_partner, t_partner = noise("fullerene/n15_c60_nv_reset")
    # thermal polarisation at 9.8 GHz and 300 K is 0.16 %: the reset is a coin flip and
    # the 500 us wait for relaxation dominates the round
    assert p_thermal > 0.45 and t_thermal > 300e-6
    assert p_partner < 0.3 and t_partner < 60e-6
