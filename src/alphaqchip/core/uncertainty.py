"""First-class uncertainty: distributions attached to every estimate.

Each uncertainty type defines what the *nominal value* of an
:class:`~alphaqchip.core.estimate.Estimate` means:

========== ===============================================================
kind       nominal value / parameters
========== ===============================================================
exact      the value itself (definitions, design choices)
normal     mean; ``std`` in the estimate's unit; optional physical bounds
lognormal  median; ``gsd`` = geometric standard deviation (x/÷ factor)
uniform    nominal point inside ``[low, high]`` (optionally log-uniform)
empirical  median of Monte Carlo samples; summary quantiles stored
unknown    explicit "nobody knows"; sampling it needs an explicit policy
========== ===============================================================

Multiplicative quantities spanning orders of magnitude (T2, costs, error
rates) should use ``lognormal``.
"""

from __future__ import annotations

import math
from statistics import NormalDist
from typing import Annotated, Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, model_validator

FloatArray = npt.NDArray[np.float64]

#: Quantile levels stored by empirical summaries.
SUMMARY_QUANTILES: dict[str, float] = {
    "p02.5": 0.025,
    "p16": 0.16,
    "p50": 0.5,
    "p84": 0.84,
    "p97.5": 0.975,
}


class UnknownUncertaintyError(ValueError):
    """Raised when sampling an estimate whose uncertainty is explicitly unknown."""


class _UncertaintyBase(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    source: str | None = Field(
        default=None, description="Origin of the uncertainty, e.g. 'toy-assigned', 'fit (n=12)'."
    )


class ExactUncertainty(_UncertaintyBase):
    kind: Literal["exact"] = "exact"


class NormalUncertainty(_UncertaintyBase):
    kind: Literal["normal"] = "normal"
    std: float = Field(ge=0.0)
    lower: float | None = Field(
        default=None, description="Physical lower bound; samples are clipped."
    )
    upper: float | None = Field(
        default=None, description="Physical upper bound; samples are clipped."
    )


class LogNormalUncertainty(_UncertaintyBase):
    kind: Literal["lognormal"] = "lognormal"
    gsd: float = Field(ge=1.0, description="Geometric standard deviation (multiplicative 1-sigma).")


class UniformUncertainty(_UncertaintyBase):
    kind: Literal["uniform"] = "uniform"
    low: float
    high: float
    log: bool = False

    @model_validator(mode="after")
    def _check_bounds(self) -> UniformUncertainty:
        if not self.low <= self.high:
            raise ValueError(
                f"uniform bounds must satisfy low <= high, got [{self.low}, {self.high}]"
            )
        if self.log and self.low <= 0:
            raise ValueError("log-uniform bounds must be positive")
        return self


class EmpiricalUncertainty(_UncertaintyBase):
    kind: Literal["empirical"] = "empirical"
    mean: float
    std: float
    quantiles: dict[str, float]
    n_samples: int = Field(ge=0)
    fraction_nonfinite: float = Field(default=0.0, ge=0.0, le=1.0)


class UnknownUncertainty(_UncertaintyBase):
    kind: Literal["unknown"] = "unknown"


Uncertainty = Annotated[
    ExactUncertainty
    | NormalUncertainty
    | LogNormalUncertainty
    | UniformUncertainty
    | EmpiricalUncertainty
    | UnknownUncertainty,
    Field(discriminator="kind"),
]


def check_compatible(value: float, unc: Uncertainty) -> None:
    """Validate that a nominal value is consistent with its uncertainty model."""
    if isinstance(unc, LogNormalUncertainty) and value <= 0:
        raise ValueError(f"lognormal uncertainty requires a positive median, got {value}")
    if isinstance(unc, UniformUncertainty) and not unc.low <= value <= unc.high:
        raise ValueError(
            f"nominal value {value} lies outside uniform bounds [{unc.low}, {unc.high}]"
        )


def sample(
    value: float,
    unc: Uncertainty,
    n: int,
    rng: np.random.Generator,
    *,
    unknown_gsd: float | None = None,
) -> FloatArray:
    """Draw ``n`` Monte Carlo samples of a quantity.

    ``unknown_gsd`` is the policy for :class:`UnknownUncertainty`: ``None`` raises
    :class:`UnknownUncertaintyError`; a number samples a lognormal with that
    geometric standard deviation (callers should flag that this happened).
    """
    if isinstance(unc, ExactUncertainty):
        return np.full(n, value, dtype=float)
    if isinstance(unc, NormalUncertainty):
        draws = rng.normal(value, unc.std, n)
        if unc.lower is not None or unc.upper is not None:
            draws = np.clip(draws, unc.lower, unc.upper)
        return draws
    if isinstance(unc, LogNormalUncertainty):
        return value * np.exp(rng.normal(0.0, math.log(unc.gsd), n))
    if isinstance(unc, UniformUncertainty):
        if unc.log:
            return np.exp(rng.uniform(math.log(unc.low), math.log(unc.high), n))
        return rng.uniform(unc.low, unc.high, n)
    if isinstance(unc, EmpiricalUncertainty):
        return _sample_from_quantiles(value, unc, n, rng)
    if isinstance(unc, UnknownUncertainty):
        if unknown_gsd is None:
            raise UnknownUncertaintyError(
                "Estimate has explicitly unknown uncertainty and no sampling policy was given "
                "(set sampling.unknown_uncertainty_gsd to allow a wide lognormal)."
            )
        if value > 0:
            return value * np.exp(rng.normal(0.0, math.log(unknown_gsd), n))
        return rng.normal(value, abs(value) if value != 0 else 1.0, n)
    raise TypeError(f"unsupported uncertainty type {type(unc).__name__}")


def _sample_from_quantiles(
    value: float, unc: EmpiricalUncertainty, n: int, rng: np.random.Generator
) -> FloatArray:
    levels = np.array([SUMMARY_QUANTILES[k] for k in SUMMARY_QUANTILES if k in unc.quantiles])
    points = np.array([unc.quantiles[k] for k in SUMMARY_QUANTILES if k in unc.quantiles])
    if levels.size < 2 or not np.all(np.isfinite(points)):
        return np.full(n, value, dtype=float)
    # Piecewise-linear inverse CDF, clamped to the outermost stored quantiles.
    return np.interp(rng.uniform(0.0, 1.0, n), levels, points)


def mean(value: float, unc: Uncertainty) -> float:
    if isinstance(unc, LogNormalUncertainty):
        return value * math.exp(0.5 * math.log(unc.gsd) ** 2)
    if isinstance(unc, UniformUncertainty):
        if unc.log:
            if unc.high == unc.low:
                return unc.low
            return (unc.high - unc.low) / math.log(unc.high / unc.low)
        return 0.5 * (unc.low + unc.high)
    if isinstance(unc, EmpiricalUncertainty):
        return unc.mean
    return value


def std(value: float, unc: Uncertainty) -> float:
    """Standard deviation; ``nan`` for unknown uncertainty."""
    if isinstance(unc, ExactUncertainty):
        return 0.0
    if isinstance(unc, NormalUncertainty):
        return unc.std
    if isinstance(unc, LogNormalUncertainty):
        s2 = math.log(unc.gsd) ** 2
        return value * math.sqrt((math.exp(s2) - 1.0) * math.exp(s2))
    if isinstance(unc, UniformUncertainty):
        if unc.log:
            draws = np.exp(np.linspace(math.log(unc.low), math.log(unc.high), 2001))
            return float(np.std(draws))
        return (unc.high - unc.low) / math.sqrt(12.0)
    if isinstance(unc, EmpiricalUncertainty):
        return unc.std
    return math.nan


def quantile(value: float, unc: Uncertainty, q: float) -> float:
    """Quantile ``q`` in (0, 1) of the distribution; ``nan`` if unknown."""
    if not 0.0 < q < 1.0:
        raise ValueError("quantile level must be in (0, 1)")
    if isinstance(unc, ExactUncertainty):
        return value
    z = NormalDist().inv_cdf(q)
    if isinstance(unc, NormalUncertainty):
        result = value + z * unc.std
        if unc.lower is not None:
            result = max(result, unc.lower)
        if unc.upper is not None:
            result = min(result, unc.upper)
        return result
    if isinstance(unc, LogNormalUncertainty):
        return value * unc.gsd**z
    if isinstance(unc, UniformUncertainty):
        if unc.log:
            return math.exp(math.log(unc.low) + q * (math.log(unc.high) - math.log(unc.low)))
        return unc.low + q * (unc.high - unc.low)
    if isinstance(unc, EmpiricalUncertainty):
        levels = [SUMMARY_QUANTILES[k] for k in SUMMARY_QUANTILES if k in unc.quantiles]
        points = [unc.quantiles[k] for k in SUMMARY_QUANTILES if k in unc.quantiles]
        return float(np.interp(q, levels, points))
    return math.nan


def interval(value: float, unc: Uncertainty, level: float = 0.68) -> tuple[float, float]:
    """Central credible interval containing probability ``level``."""
    tail = 0.5 * (1.0 - level)
    return quantile(value, unc, tail), quantile(value, unc, 1.0 - tail)


def summarize_samples(
    samples: FloatArray, source: str = "Monte Carlo propagation"
) -> tuple[float, EmpiricalUncertainty]:
    """Summarise samples as (median, empirical uncertainty). Non-finite draws are counted."""
    samples = np.asarray(samples, dtype=float)
    finite = samples[np.isfinite(samples)]
    n_total = int(samples.size)
    frac_bad = 0.0 if n_total == 0 else 1.0 - finite.size / n_total
    if finite.size == 0:
        nan = math.nan
        return nan, EmpiricalUncertainty(
            mean=nan,
            std=nan,
            quantiles=dict.fromkeys(SUMMARY_QUANTILES, nan),
            n_samples=n_total,
            fraction_nonfinite=frac_bad,
            source=source,
        )
    qs = np.quantile(finite, list(SUMMARY_QUANTILES.values()))
    summary = EmpiricalUncertainty(
        mean=float(np.mean(finite)),
        std=float(np.std(finite)),
        quantiles={k: float(v) for k, v in zip(SUMMARY_QUANTILES, qs, strict=True)},
        n_samples=n_total,
        fraction_nonfinite=frac_bad,
        source=source,
    )
    return float(qs[2]), summary


def rescale(unc: Uncertainty, factor: float, convert_point: object = None) -> Uncertainty:
    """Express an uncertainty in a new unit related by ``new = factor * old``.

    ``convert_point`` (a callable) is used for absolute positions (bounds and
    quantiles) when the unit conversion has an offset; otherwise ``factor`` is used.
    """

    def point(x: float) -> float:
        if callable(convert_point):
            return float(convert_point(x))
        return factor * x

    if isinstance(unc, NormalUncertainty):
        return unc.model_copy(
            update={
                "std": abs(factor) * unc.std,
                "lower": None if unc.lower is None else point(unc.lower),
                "upper": None if unc.upper is None else point(unc.upper),
            }
        )
    if isinstance(unc, UniformUncertainty):
        return unc.model_copy(update={"low": point(unc.low), "high": point(unc.high)})
    if isinstance(unc, EmpiricalUncertainty):
        return unc.model_copy(
            update={
                "mean": point(unc.mean),
                "std": abs(factor) * unc.std,
                "quantiles": {k: point(v) for k, v in unc.quantiles.items()},
            }
        )
    return unc  # exact, lognormal (multiplicative) and unknown are unit-free
