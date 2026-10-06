"""Optimisations must not change results: each fast path equals its reference form."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import poisson

from alphaqchip.architectures.base import Override, apply_overrides, validate_params
from alphaqchip.core.enums import FidelityLevel
from alphaqchip.device.readout import optimal_threshold, poisson_threshold_error
from alphaqchip.evaluation.context import (
    EvaluationContext,
    ProducerInfo,
    Quantity,
    to_estimate,
    to_estimates,
)
from alphaqchip.evaluation.scaling_stage import _median, _row_medians
from tests.conftest import _architecture, candidate_for


def _grid_error(lam_b: float, lam_d: float) -> float:
    """Reference: scan every integer threshold."""
    k = np.arange(1, int(lam_b + 10 * np.sqrt(lam_b) + 12))
    return float(np.min(0.5 * (poisson.cdf(k - 1, lam_b) + poisson.sf(k - 1, lam_d))))


def test_closed_form_threshold_matches_a_full_threshold_scan() -> None:
    rng = np.random.default_rng(1)
    lam_d = rng.uniform(0.0, 300.0, 400)
    lam_b = lam_d * rng.uniform(1.0001, 4.0, 400)
    lam_d[:5] = 0.0  # dark state without counts
    fast = poisson_threshold_error(lam_b, lam_d)
    for i in range(len(lam_b)):
        assert fast[i] == pytest.approx(_grid_error(lam_b[i], lam_d[i]), rel=1e-12, abs=1e-300)
    assert poisson_threshold_error(2.0, 3.0) == 0.5  # no contrast
    assert optimal_threshold(5.0, 0.0) == 1.0


def test_batched_summaries_equal_per_output_summaries() -> None:
    rng = np.random.default_rng(2)
    prov = candidate_for("sic/sic_vsi").conditions.temperature.provenance
    arrays = [rng.lognormal(0, 1, 256) for _ in range(20)]
    arrays += [np.full(256, 3.0), np.where(rng.random(256) < 0.1, np.nan, 1.0 + rng.random(256))]
    arrays += [np.full(256, np.inf)]
    quantities = [Quantity(a, "s", prov) for a in arrays]
    assert to_estimates(quantities) == [to_estimate(q) for q in quantities]


def test_row_medians_equal_per_row_medians() -> None:
    rng = np.random.default_rng(3)
    rows = [rng.normal(size=256) for _ in range(10)]
    rows += [np.r_[rng.normal(size=255), np.nan], np.r_[rng.normal(size=254), np.inf, -np.inf]]
    rows += [np.full(256, np.nan), 4.5, np.r_[1.0, np.full(255, np.nan)]]
    fast = _row_medians(rows, 256)
    for row, value in zip(rows, fast, strict=True):
        ref = _median(np.broadcast_to(np.asarray(row, dtype=float), (256,)))
        assert value == ref or (np.isnan(value) and np.isnan(ref))


def test_overrides_share_unchanged_branches_and_revalidate_changed_ones() -> None:
    config = _architecture("heterogeneous/role_library")
    params = validate_params(config)
    changed = apply_overrides(
        params,
        {"platforms.sic.link.distance": Override(12.0, unit="nm"), "roles.readout": "molecule"},
        config.default_provenance(),
    )
    assert changed.platforms["fullerene"] is params.platforms["fullerene"]  # shared
    assert changed.platforms["sic"].electron is params.platforms["sic"].electron
    assert changed.platforms["sic"].link.distance.magnitude("nm") == 12.0
    assert changed.roles.readout == "molecule"
    assert params.roles.readout == "sic"  # the original is untouched
    with pytest.raises(ValueError, match="unknown platform"):  # top-level checks still run
        apply_overrides(params, {"roles.readout": "x"}, config.default_provenance())


def test_derived_provenance_is_reused_until_an_input_changes() -> None:
    cand = candidate_for("sic/sic_vsi")
    ctx = EvaluationContext(cand, 4, np.random.default_rng(0))
    producer = ProducerInfo("t", "1", FidelityLevel.F0_EMPIRICAL, True)
    ctx.put("a", 1.0, "", sources=[], producer=producer)
    ctx.put("x", 2.0, "", sources=["a"], producer=producer)
    ctx.put("y", 3.0, "", sources=["a"], producer=producer)
    assert ctx.provenance("x") is ctx.provenance("y")
    ctx.put("a", 5.0, "", sources=[], producer=producer, notes="new input")
    ctx.put("z", 3.0, "", sources=["a"], producer=producer)
    assert ctx.provenance("z") is not ctx.provenance("x")
