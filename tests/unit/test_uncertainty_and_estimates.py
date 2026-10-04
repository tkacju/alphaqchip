import math

import numpy as np
import pytest
from pydantic import TypeAdapter, ValidationError

from alphaqchip.core import uncertainty as unc
from alphaqchip.core.enums import SourceType
from alphaqchip.core.estimate import Estimate, ProbabilityEstimate, TimeEstimate, estimate_context
from alphaqchip.core.provenance import Provenance

CTX = estimate_context(Provenance.toy("test default"))


def parse(data: object) -> Estimate:
    return Estimate.model_validate(data, context=CTX)


def test_lognormal_sampling_statistics() -> None:
    rng = np.random.default_rng(0)
    draws = unc.sample(50.0, unc.LogNormalUncertainty(gsd=3.0), 200_000, rng)
    assert np.median(draws) == pytest.approx(50.0, rel=0.02)
    # geometric standard deviation recovered
    assert math.exp(np.std(np.log(draws))) == pytest.approx(3.0, rel=0.02)
    assert unc.quantile(50.0, unc.LogNormalUncertainty(gsd=3.0), 0.8413) == pytest.approx(
        150.0, rel=1e-3
    )


def test_normal_bounds_and_uniform() -> None:
    rng = np.random.default_rng(1)
    d = unc.sample(0.95, unc.NormalUncertainty(std=0.2, lower=0.0, upper=1.0), 10_000, rng)
    assert d.min() >= 0.0 and d.max() <= 1.0
    u = unc.UniformUncertainty(low=1.0, high=3.0)
    assert unc.mean(2.0, u) == pytest.approx(2.0)
    assert unc.std(2.0, u) == pytest.approx(2.0 / math.sqrt(12))
    with pytest.raises(ValidationError):
        unc.UniformUncertainty(low=3.0, high=1.0)


def test_unknown_uncertainty_requires_policy() -> None:
    rng = np.random.default_rng(2)
    with pytest.raises(unc.UnknownUncertaintyError):
        unc.sample(1.0, unc.UnknownUncertainty(), 10, rng)
    draws = unc.sample(1.0, unc.UnknownUncertainty(), 1000, rng, unknown_gsd=10.0)
    assert draws.std() > 0


def test_summarize_samples_counts_nonfinite() -> None:
    samples = np.array([1.0, 2.0, 3.0, np.nan, np.inf])
    median, summary = unc.summarize_samples(samples)
    assert median == pytest.approx(2.0)
    assert summary.fraction_nonfinite == pytest.approx(0.4)
    assert summary.n_samples == 5


@pytest.mark.parametrize(
    ("text", "kind"),
    [
        ("50 us x/ 3", "lognormal"),
        ("2.0036 +- 0.0005", "normal"),
        ("1.5 nm [1.2, 1.8]", "uniform"),
        ("1e-3 log[1e-4, 1e-2]", "uniform"),
        ("0.35 T exact", "exact"),
        ("300 K", "unknown"),
    ],
)
def test_shorthand(text: str, kind: str) -> None:
    est = parse(text)
    assert est.uncertainty.kind == kind
    assert est.contains_toy


def test_estimate_conversion_preserves_distribution() -> None:
    est = parse("50 us +- 5")
    sec = est.to("s")
    assert sec.value == pytest.approx(5e-5)
    assert sec.std() == pytest.approx(5e-6)
    assert est.statistic("p84", "s") == pytest.approx(sec.statistic("p84"))


def test_estimate_requires_provenance() -> None:
    with pytest.raises(ValidationError):
        Estimate.model_validate("5 us")


def test_explicit_source_overrides_toy_default() -> None:
    est = parse(
        {"value": 22, "unit": "MHz", "std": 1, "source": "literature", "reference": "Ref A"}
    )
    assert est.provenance.source_type is SourceType.LITERATURE
    assert not est.contains_toy
    assert est.provenance.notes is None  # toy notes not inherited


def test_typed_estimates_check_dimension_and_range() -> None:
    with pytest.raises(ValidationError):
        TypeAdapter(TimeEstimate).validate_python("5 MHz", context=CTX)
    with pytest.raises(ValidationError):
        TypeAdapter(ProbabilityEstimate).validate_python("1.5", context=CTX)
    p = TypeAdapter(ProbabilityEstimate).validate_python("0.9 +- 0.3", context=CTX)
    assert p.uncertainty.lower == 0.0 and p.uncertainty.upper == 1.0  # type: ignore[union-attr]


def test_estimate_json_round_trip() -> None:
    est = parse("50 us x/ 3")
    assert Estimate.model_validate_json(est.model_dump_json()) == est
