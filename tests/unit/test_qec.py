import numpy as np
import pytest
from pydantic import ValidationError

from alphaqchip.qec.interfaces import per_round_from_per_shot, wilson_interval
from alphaqchip.qec.logical_qubit import (
    AnalyticSurfaceCodeEstimator,
    ToySurfaceCodeModel,
    calibrate_toy_model,
    rotated_surface_code_cells,
)
from alphaqchip.qec.noise_model import CircuitNoiseModel, ToyNoiseWeights, effective_error_rate


def test_toy_scaling_below_and_above_threshold() -> None:
    model = ToySurfaceCodeModel(threshold=0.01, prefactor=0.1)
    below = [float(model.logical_error_per_round(1e-3, d)) for d in (3, 5, 7)]
    assert below == pytest.approx([1e-3, 1e-4, 1e-5])
    above = [float(model.logical_error_per_round(2e-2, d)) for d in (3, 5, 7)]
    assert above[0] < above[1] <= above[2] <= 0.5  # worse with distance above threshold


def test_required_distance() -> None:
    model = ToySurfaceCodeModel()
    assert model.required_distance(1e-3, 2e-6, 51) == 9
    assert model.required_distance(2e-2, 1e-6, 51) is None
    assert model.required_distance(1e-3, 1e-30, 9) is None
    assert rotated_surface_code_cells(5) == 49
    with pytest.raises(ValueError, match="odd"):
        rotated_surface_code_cells(4)


def test_effective_rate_is_a_convex_combination() -> None:
    w = ToyNoiseWeights()
    p = 3e-3
    assert float(
        effective_error_rate(p_1q=p, p_2q=p, p_meas=p, p_reset=p, p_idle=p, weights=w)
    ) == pytest.approx(p)
    erasure = float(
        effective_error_rate(
            p_1q=0, p_2q=p, p_meas=0, p_reset=0, p_idle=0, erasure_fraction_2q=1.0, weights=w
        )
    )
    assert erasure == pytest.approx(w.w_2q * w.erasure_weight * p)
    with pytest.raises(ValidationError):
        ToyNoiseWeights(w_1q=0.5)


def test_calibration_recovers_parameters() -> None:
    truth = ToySurfaceCodeModel(threshold=0.008, prefactor=0.05)
    points = [
        (p, d, float(truth.logical_error_per_round(p, d))) for p in (1e-3, 3e-3) for d in (3, 5, 7)
    ]
    fitted = calibrate_toy_model(points)
    assert fitted.threshold == pytest.approx(0.008, rel=1e-6)
    assert fitted.prefactor == pytest.approx(0.05, rel=1e-6)


def test_per_round_conversion_and_wilson() -> None:
    eps = 1e-3
    p_shot = 0.5 * (1 - (1 - 2 * eps) ** 10)
    assert per_round_from_per_shot(p_shot, 10) == pytest.approx(eps)
    lo, hi = wilson_interval(5, 1000)
    assert lo < 0.005 < hi


def _noise(p: float) -> CircuitNoiseModel:
    return CircuitNoiseModel(p_1q=p, p_2q=p, p_meas=p, p_reset=p, p_idle=p, t_round_s=1e-6)


def test_stim_parameters_mapping() -> None:
    params = _noise(1e-3).stim_parameters()
    assert params["after_clifford_depolarization"] == pytest.approx(1.25e-3)
    assert params["before_measure_flip_probability"] == pytest.approx(1e-3)
    est = AnalyticSurfaceCodeEstimator(ToySurfaceCodeModel(), ToyNoiseWeights()).estimate(
        _noise(1e-3), 5
    )
    assert est.logical_error_per_round == pytest.approx(1e-4)
    assert est.provenance.contains_toy


@pytest.mark.optional
def test_stim_pymatching_estimator() -> None:
    pytest.importorskip("stim")
    pytest.importorskip("pymatching")
    from alphaqchip.qec.pymatching_adapter import StimMatchingEstimator

    low = StimMatchingEstimator(shots=4000, seed=1).estimate(_noise(1e-3), 3)
    high = StimMatchingEstimator(shots=4000, seed=1).estimate(_noise(1e-2), 3)
    assert low.logical_error_per_round < high.logical_error_per_round
    assert 0 <= low.ci_low_per_round <= low.logical_error_per_round <= low.ci_high_per_round  # type: ignore[operator]
    assert np.isfinite(high.logical_error_per_round)
