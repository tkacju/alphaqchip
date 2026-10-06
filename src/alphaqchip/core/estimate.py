"""Estimate: the unit of numerical information in AlphaQChip.

An :class:`Estimate` is ``value + unit + uncertainty + provenance``. Plain floats
are never used for physical properties in data models.

Data files may use a compact shorthand that is expanded on validation::

    "50 us x/ 3"          lognormal, median 50 us, geometric sd 3
    "2.0036 +- 0.0002"    normal, dimensionless
    "1.5 nm [1.2, 1.8]"   uniform between bounds (same unit)
    "1e-3 log[1e-4, 1e-2]" log-uniform
    "0.35 T exact"        exact (definitions, design choices)
    "300 K"               value with *explicitly unknown* uncertainty

or the explicit mapping form ``{value: 50, unit: us, gsd: 3, notes: ...}``.
Provenance is required. Data files supply a file-level default through the
pydantic validation context key ``"default_provenance"``.
"""

from __future__ import annotations

import math
import re
from collections.abc import Callable, Mapping
from typing import Annotated, Any, Literal

import numpy as np
from pydantic import (
    AfterValidator,
    BaseModel,
    ConfigDict,
    Field,
    ValidationInfo,
    field_validator,
    model_validator,
)

from alphaqchip.core import uncertainty as unc_mod
from alphaqchip.core.enums import FidelityLevel, MeasurementBasis, SourceType
from alphaqchip.core.provenance import Provenance
from alphaqchip.core.uncertainty import (
    EmpiricalUncertainty,
    ExactUncertainty,
    FloatArray,
    LogNormalUncertainty,
    NormalUncertainty,
    Uncertainty,
    UniformUncertainty,
    UnknownUncertainty,
)
from alphaqchip.core.units import (
    UnitError,
    convert,
    convert_scalar,
    require_dimension,
    validate_unit,
)

DEFAULT_PROVENANCE_KEY = "default_provenance"

Statistic = Literal["value", "median", "mean", "p02.5", "p16", "p50", "p84", "p97.5"]

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_SHORTHAND = re.compile(
    rf"""^\s*(?P<value>{_NUM})\s*(?P<unit>[^\[±]*?)\s*
    (?:(?P<exact>exact)
      |(?:\+-|±)\s*(?P<std>{_NUM})
      |(?:x/|×/)\s*(?P<gsd>{_NUM})
      |(?P<log>log)?\[\s*(?P<low>{_NUM})\s*,\s*(?P<high>{_NUM})\s*\]
    )?\s*$""",
    re.VERBOSE,
)


_FIELD_NAMES = frozenset({"value", "unit", "uncertainty", "provenance"})


class Estimate(BaseModel):
    """A physical or derived quantity with unit, uncertainty and provenance."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    value: float
    unit: str = ""
    uncertainty: Uncertainty = Field(default_factory=UnknownUncertainty)
    provenance: Provenance

    # ------------------------------------------------------------ validation
    @model_validator(mode="before")
    @classmethod
    def _expand_shorthand(cls, data: Any, info: ValidationInfo) -> Any:
        if (  # already-typed fields (constructed in code): nothing to expand
            type(data) is dict
            and isinstance(data.get("provenance"), Provenance)
            and isinstance(data.get("uncertainty"), BaseModel)
            and data.keys() <= _FIELD_NAMES
        ):
            return data
        default = None
        if info.context and DEFAULT_PROVENANCE_KEY in info.context:
            default = info.context[DEFAULT_PROVENANCE_KEY]
        return parse_shorthand(data, default)

    @field_validator("unit")
    @classmethod
    def _valid_unit(cls, unit: str) -> str:
        return validate_unit(unit)

    @model_validator(mode="after")
    def _check_value(self) -> Estimate:
        if not math.isfinite(self.value) and not isinstance(self.uncertainty, EmpiricalUncertainty):
            raise ValueError(f"Estimate value must be finite, got {self.value}")
        if math.isfinite(self.value):
            unc_mod.check_compatible(self.value, self.uncertainty)
        return self

    # ------------------------------------------------------------ factories
    @classmethod
    def exact(cls, value: float, unit: str = "", provenance: Provenance | None = None) -> Estimate:
        return cls(
            value=value,
            unit=unit,
            uncertainty=ExactUncertainty(),
            provenance=provenance or Provenance.design(),
        )

    @classmethod
    def toy(
        cls,
        value: float,
        unit: str = "",
        *,
        gsd: float | None = None,
        std: float | None = None,
        notes: str = "synthetic placeholder value",
    ) -> Estimate:
        unc: Uncertainty
        if gsd is not None:
            unc = LogNormalUncertainty(gsd=gsd, source="toy-assigned")
        elif std is not None:
            unc = NormalUncertainty(std=std, source="toy-assigned")
        else:
            unc = UnknownUncertainty(source="toy-assigned")
        return cls(value=value, unit=unit, uncertainty=unc, provenance=Provenance.toy(notes))

    @classmethod
    def from_samples(cls, samples: FloatArray, unit: str, provenance: Provenance) -> Estimate:
        median, summary = unc_mod.summarize_samples(samples)
        return cls(value=median, unit=unit, uncertainty=summary, provenance=provenance)

    # ------------------------------------------------------------ accessors
    @property
    def contains_toy(self) -> bool:
        return self.provenance.contains_toy

    @property
    def fidelity(self) -> FidelityLevel:
        return self.provenance.fidelity

    def to(self, unit: str) -> Estimate:
        """Return the same estimate expressed in ``unit``."""
        unit = validate_unit(unit)
        if unit == self.unit:
            return self
        require_dimension(self.unit, unit, "estimate")
        factor = convert_scalar(1.0, self.unit, unit) - convert_scalar(0.0, self.unit, unit)
        new_unc = unc_mod.rescale(
            self.uncertainty, factor, lambda x: convert_scalar(x, self.unit, unit)
        )
        value = (
            convert_scalar(self.value, self.unit, unit) if math.isfinite(self.value) else self.value
        )
        return self.model_copy(update={"value": value, "unit": unit, "uncertainty": new_unc})

    def magnitude(self, unit: str | None = None) -> float:
        return self.value if unit is None else convert_scalar(self.value, self.unit, unit)

    def statistic(self, name: Statistic = "value", unit: str | None = None) -> float:
        """Nominal value, mean or a quantile, optionally converted to ``unit``.

        For explicitly unknown uncertainty, central statistics fall back to the
        nominal value and tail quantiles are ``nan``.
        """
        if isinstance(self.uncertainty, UnknownUncertainty) and name in {
            "value",
            "median",
            "p50",
            "mean",
        }:
            raw = self.value
        elif name in {"value", "median", "p50"}:
            raw = (
                self.value
                if name == "value"
                else unc_mod.quantile(self.value, self.uncertainty, 0.5)
            )
        elif name == "mean":
            raw = unc_mod.mean(self.value, self.uncertainty)
        else:
            level = unc_mod.SUMMARY_QUANTILES[name]
            raw = unc_mod.quantile(self.value, self.uncertainty, level)
        return (
            raw if unit is None or not math.isfinite(raw) else convert_scalar(raw, self.unit, unit)
        )

    def std(self, unit: str | None = None) -> float:
        est = self if unit is None else self.to(unit)
        return unc_mod.std(est.value, est.uncertainty)

    def interval(self, level: float = 0.68, unit: str | None = None) -> tuple[float, float]:
        est = self if unit is None else self.to(unit)
        return unc_mod.interval(est.value, est.uncertainty, level)

    def sample(
        self,
        n: int,
        rng: np.random.Generator,
        unit: str | None = None,
        *,
        unknown_gsd: float | None = None,
    ) -> FloatArray:
        draws = unc_mod.sample(self.value, self.uncertainty, n, rng, unknown_gsd=unknown_gsd)
        if unit is None:
            return draws
        return np.asarray(convert(draws, self.unit, unit), dtype=float)

    def __str__(self) -> str:
        unit = f" {self.unit}" if self.unit else ""
        u = self.uncertainty
        if isinstance(u, NormalUncertainty):
            spread = f" ± {u.std:.3g}"
        elif isinstance(u, LogNormalUncertainty):
            spread = f" ×/÷ {u.gsd:.3g}"
        elif isinstance(u, UniformUncertainty):
            spread = f" [{u.low:.3g}, {u.high:.3g}]"
        elif isinstance(u, EmpiricalUncertainty):
            lo, hi = u.quantiles.get("p16", math.nan), u.quantiles.get("p84", math.nan)
            spread = f" [{lo:.3g}, {hi:.3g}]"
        elif isinstance(u, UnknownUncertainty):
            spread = " (uncertainty unknown)"
        else:
            spread = ""
        toy = " [TOY]" if self.contains_toy else ""
        return f"{self.value:.4g}{unit}{spread}{toy}"


# ---------------------------------------------------------------- shorthand
def _uncertainty_from_mapping(data: Mapping[str, Any]) -> Uncertainty | None:
    source = data.get("uncertainty_source")
    if "uncertainty" in data and data["uncertainty"] is not None:
        return None  # explicit uncertainty mapping, validated by pydantic
    if data.get("exact"):
        return ExactUncertainty(source=source)
    if "gsd" in data:
        return LogNormalUncertainty(gsd=float(data["gsd"]), source=source)
    if "std" in data:
        return NormalUncertainty(
            std=float(data["std"]), lower=data.get("lower"), upper=data.get("upper"), source=source
        )
    if "low" in data and "high" in data:
        return UniformUncertainty(
            low=float(data["low"]),
            high=float(data["high"]),
            log=bool(data.get("log", False)),
            source=source,
        )
    return UnknownUncertainty(source=source)


_PROVENANCE_SHORTCUTS = {
    "source": "source_type",
    "notes": "notes",
    "reference": "reference",
    "basis": "measurement_basis",
    "fidelity": "fidelity",
    "conditions": "conditions",
}


def _resolve_provenance(data: Mapping[str, Any], default: Provenance | None) -> Any:
    """Explicit provenance > shortcut keys layered on the file default > file default.

    Overriding ``source`` with a different source type starts from a clean record,
    so a toy default's notes are never attached to e.g. a literature value.
    """
    explicit = data.get("provenance")
    shortcuts = {dst: data[src] for src, dst in _PROVENANCE_SHORTCUTS.items() if src in data}
    base: dict[str, Any]
    if isinstance(explicit, Provenance):
        if not shortcuts:
            return explicit
        base = explicit.model_dump()
    elif isinstance(explicit, Mapping):
        base = dict(explicit)
    elif default is not None and (
        "source_type" not in shortcuts
        or SourceType(shortcuts["source_type"]) is default.source_type
    ):
        base = default.model_dump()
    else:
        base = {}
    base.update(shortcuts)
    if "source_type" not in base:
        raise ValueError(
            "Estimate requires provenance: give 'provenance'/'source' or validate with a "
            f"'{DEFAULT_PROVENANCE_KEY}' context"
        )
    return base


def parse_shorthand(data: Any, default: Provenance | None = None) -> Any:
    """Expand the string / number / compact-mapping forms into Estimate fields."""
    if isinstance(data, Estimate):
        return data
    if isinstance(data, bool):
        raise ValueError("booleans are not valid estimates")
    if isinstance(data, int | float):
        data = {"value": float(data)}
    if isinstance(data, str):
        data = _parse_string(data)
    if not isinstance(data, Mapping):
        return data
    allowed = {
        "value",
        "unit",
        "uncertainty",
        "provenance",
        "exact",
        "gsd",
        "std",
        "low",
        "high",
        "log",
        "lower",
        "upper",
        "uncertainty_source",
        *_PROVENANCE_SHORTCUTS,
    }
    unknown_keys = set(data) - allowed
    if unknown_keys:
        raise ValueError(f"unknown estimate keys: {sorted(unknown_keys)}")
    out: dict[str, Any] = {"value": data.get("value"), "unit": str(data.get("unit", "") or "")}
    unc = _uncertainty_from_mapping(data)
    out["uncertainty"] = data["uncertainty"] if unc is None else unc
    out["provenance"] = _resolve_provenance(data, default)
    return out


def _parse_string(text: str) -> dict[str, Any]:
    match = _SHORTHAND.match(text)
    if match is None:
        raise ValueError(f"cannot parse estimate shorthand {text!r}")
    groups = match.groupdict()
    out: dict[str, Any] = {"value": float(groups["value"]), "unit": (groups["unit"] or "").strip()}
    if groups["exact"]:
        out["exact"] = True
    elif groups["std"] is not None:
        out["std"] = float(groups["std"])
    elif groups["gsd"] is not None:
        out["gsd"] = float(groups["gsd"])
    elif groups["low"] is not None:
        out["low"], out["high"] = float(groups["low"]), float(groups["high"])
        out["log"] = groups["log"] is not None
    return out


def estimate_context(default_provenance: Provenance) -> dict[str, Any]:
    """Validation context supplying a default provenance to shorthand estimates."""
    return {DEFAULT_PROVENANCE_KEY: default_provenance}


# ------------------------------------------------------- dimension-typed aliases
def requires_unit(expected: str) -> Callable[[Estimate], Estimate]:
    def _check(est: Estimate) -> Estimate:
        try:
            require_dimension(est.unit, expected, "estimate")
        except UnitError as exc:
            raise ValueError(str(exc)) from exc
        return est

    return _check


def _probability(est: Estimate) -> Estimate:
    require_dimension(est.unit, "", "probability")
    if not 0.0 <= est.value <= 1.0:
        raise ValueError(f"probability must lie in [0, 1], got {est.value}")
    u = est.uncertainty
    if isinstance(u, NormalUncertainty) and (u.lower is None or u.upper is None):
        bounded = u.model_copy(
            update={
                "lower": 0.0 if u.lower is None else u.lower,
                "upper": 1.0 if u.upper is None else u.upper,
            }
        )
        return est.model_copy(update={"uncertainty": bounded})
    return est


TimeEstimate = Annotated[Estimate, AfterValidator(requires_unit("s"))]
FrequencyEstimate = Annotated[Estimate, AfterValidator(requires_unit("Hz"))]
LengthEstimate = Annotated[Estimate, AfterValidator(requires_unit("m"))]
AreaEstimate = Annotated[Estimate, AfterValidator(requires_unit("m**2"))]
TemperatureEstimate = Annotated[Estimate, AfterValidator(requires_unit("K"))]
MagneticFieldEstimate = Annotated[Estimate, AfterValidator(requires_unit("T"))]
ElectricFieldEstimate = Annotated[Estimate, AfterValidator(requires_unit("V/m"))]
PressureEstimate = Annotated[Estimate, AfterValidator(requires_unit("Pa"))]
PowerEstimate = Annotated[Estimate, AfterValidator(requires_unit("W"))]
CostEstimate = Annotated[Estimate, AfterValidator(requires_unit("USD"))]
EnergyEstimate = Annotated[Estimate, AfterValidator(requires_unit("J"))]
GyromagneticEstimate = Annotated[Estimate, AfterValidator(requires_unit("Hz/T"))]
NumberDensityEstimate = Annotated[Estimate, AfterValidator(requires_unit("1/m**3"))]
DimensionlessEstimate = Annotated[Estimate, AfterValidator(requires_unit(""))]
ProbabilityEstimate = Annotated[Estimate, AfterValidator(_probability)]

__all__ = [
    "AreaEstimate",
    "CostEstimate",
    "DimensionlessEstimate",
    "ElectricFieldEstimate",
    "EnergyEstimate",
    "Estimate",
    "FrequencyEstimate",
    "GyromagneticEstimate",
    "LengthEstimate",
    "MagneticFieldEstimate",
    "MeasurementBasis",
    "NumberDensityEstimate",
    "PowerEstimate",
    "PressureEstimate",
    "ProbabilityEstimate",
    "TemperatureEstimate",
    "TimeEstimate",
    "estimate_context",
    "parse_shorthand",
]
