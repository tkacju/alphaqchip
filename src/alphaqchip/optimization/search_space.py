"""Mixed, conditional search spaces over architecture parameters.

A genome selects one *family* (an architecture config option such as
``fullerene/full_15n_c60``) and values for that family's variables. Variables
address builder parameters by dotted path (see
:func:`alphaqchip.architectures.base.apply_overrides`) and are tagged with the
:class:`~alphaqchip.core.enums.DesignLevel` they belong to, which is what the
future hierarchical agent will act on.
"""

from __future__ import annotations

import math
from typing import Annotated, Any, Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, model_validator

from alphaqchip.architectures.base import Override
from alphaqchip.core.enums import DesignLevel
from alphaqchip.core.provenance import stable_hash

FloatArray = npt.NDArray[np.float64]


class _Var(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    path: str
    level: DesignLevel | None = None
    description: str = ""


class FloatVariable(_Var):
    kind: Literal["float"] = "float"
    low: float
    high: float
    log: bool = False
    unit: str | None = None
    mode: Literal["design_choice", "keep_provenance"] = "design_choice"

    @model_validator(mode="after")
    def _bounds(self) -> FloatVariable:
        if not self.low < self.high:
            raise ValueError(f"{self.path}: need low < high")
        if self.log and self.low <= 0:
            raise ValueError(f"{self.path}: log-scale bounds must be positive")
        return self

    def to_unit(self, x: float) -> float:
        lo, hi = (math.log(self.low), math.log(self.high)) if self.log else (self.low, self.high)
        v = math.log(x) if self.log else x
        return (v - lo) / (hi - lo)

    def from_unit(self, u: float) -> float:
        u = min(max(u, 0.0), 1.0)
        if self.log:
            return math.exp(math.log(self.low) + u * (math.log(self.high) - math.log(self.low)))
        return self.low + u * (self.high - self.low)


class IntVariable(_Var):
    kind: Literal["int"] = "int"
    low: int
    high: int
    step: int = Field(default=1, ge=1)

    @property
    def values(self) -> list[int]:
        return list(range(self.low, self.high + 1, self.step))


class CategoricalVariable(_Var):
    kind: Literal["categorical"] = "categorical"
    choices: list[Any] = Field(min_length=1)


Variable = Annotated[FloatVariable | IntVariable | CategoricalVariable, Field(discriminator="kind")]


class FamilySpace(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    architecture: str = Field(
        description="Architecture config option, e.g. 'fullerene/full_15n_c60'."
    )
    weight: float = Field(default=1.0, gt=0)
    variables: list[Variable] = Field(default_factory=list)
    seeds: list[dict[str, Any]] = Field(
        default_factory=list,
        description="Genomes placed in the initial population (values by variable path; "
        "variables not given are sampled), e.g. every homogeneous role assignment.",
    )
    fixed: dict[str, Any] = Field(
        default_factory=dict,
        description="Parameter values applied to every genome of this family and not "
        "searched (assumptions, e.g. for sensitivity runs); estimates take {value, unit}.",
    )

    @model_validator(mode="after")
    def _seed_paths(self) -> FamilySpace:
        variables = {v.path: v for v in self.variables}
        searched_and_fixed = set(self.fixed) & set(variables)
        if searched_and_fixed:
            raise ValueError(
                f"{self.architecture}: paths both searched and fixed {sorted(searched_and_fixed)}"
            )
        for seed in self.seeds:
            unknown = set(seed) - set(variables)
            if unknown:
                raise ValueError(
                    f"{self.architecture}: seed sets unknown variables {sorted(unknown)}"
                )
            for path, value in seed.items():
                var = variables[path]
                if isinstance(var, CategoricalVariable) and value not in var.choices:
                    raise ValueError(f"{self.architecture}: seed {path}={value!r} not in choices")
        return self


class Genome(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    family: int
    values: dict[str, Any]
    parents: tuple[str, ...] = ()

    @property
    def key(self) -> str:
        return stable_hash({"family": self.family, "values": self.values}, length=16)


class SearchSpace(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    families: list[FamilySpace] = Field(min_length=1)
    family_switch_rate: float = Field(default=0.05, ge=0, le=1)

    # ------------------------------------------------------------ sampling
    def _sample_value(self, var: Variable, rng: np.random.Generator) -> Any:
        if isinstance(var, FloatVariable):
            return var.from_unit(float(rng.uniform()))
        if isinstance(var, IntVariable):
            return int(rng.choice(var.values))
        return var.choices[int(rng.integers(len(var.choices)))]

    def sample(self, rng: np.random.Generator) -> Genome:
        weights = np.array([f.weight for f in self.families])
        fam = int(rng.choice(len(self.families), p=weights / weights.sum()))
        return self.sample_family(fam, rng)

    def sample_family(self, family: int, rng: np.random.Generator) -> Genome:
        values = {v.path: self._sample_value(v, rng) for v in self.families[family].variables}
        return Genome(family=family, values=values)

    def seed_genomes(self, rng: np.random.Generator) -> list[Genome]:
        """The families' declared seeds (unset variables sampled), in declaration order."""
        genomes = []
        for index, fam in enumerate(self.families):
            for seed in fam.seeds:
                sampled = self.sample_family(index, rng)
                genomes.append(Genome(family=index, values={**sampled.values, **seed}))
        return genomes

    # ------------------------------------------------------------ variation
    def mutate(
        self, genome: Genome, rng: np.random.Generator, rate: float, sigma: float = 0.15
    ) -> Genome:
        if len(self.families) > 1 and rng.uniform() < self.family_switch_rate:
            others = [i for i in range(len(self.families)) if i != genome.family]
            fresh = self.sample_family(int(rng.choice(others)), rng)
            return fresh.model_copy(update={"parents": (genome.key,)})
        values = dict(genome.values)
        for var in self.families[genome.family].variables:
            if rng.uniform() >= rate:
                continue
            current = values[var.path]
            if isinstance(var, FloatVariable):
                u = var.to_unit(float(current)) + float(rng.normal(0.0, sigma))
                values[var.path] = var.from_unit(u)
            elif isinstance(var, IntVariable):
                options = var.values
                idx = options.index(int(current)) if int(current) in options else 0
                idx = int(np.clip(idx + rng.choice([-1, 1]), 0, len(options) - 1))
                values[var.path] = options[idx]
            elif len(var.choices) > 1:
                alternatives = [c for c in var.choices if c != current]
                values[var.path] = alternatives[int(rng.integers(len(alternatives)))]
        return Genome(family=genome.family, values=values, parents=(genome.key,))

    def crossover(self, a: Genome, b: Genome, rng: np.random.Generator) -> tuple[Genome, Genome]:
        if a.family != b.family:
            return a, b
        va, vb = dict(a.values), dict(b.values)
        for var in self.families[a.family].variables:
            if rng.uniform() < 0.5:
                va[var.path], vb[var.path] = vb[var.path], va[var.path]
        parents = (a.key, b.key)
        return Genome(family=a.family, values=va, parents=parents), Genome(
            family=b.family, values=vb, parents=parents
        )

    # ------------------------------------------------------------ encoding
    def feature_names(self) -> list[str]:
        names = [f"family={f.architecture}" for f in self.families]
        for f in self.families:
            for var in f.variables:
                if isinstance(var, CategoricalVariable):
                    names += [f"{f.architecture}:{var.path}={c}" for c in var.choices]
                else:
                    names.append(f"{f.architecture}:{var.path}")
        return names

    def encode(self, genome: Genome) -> FloatArray:
        """Fixed-length numeric encoding (one-hot family, normalised active variables)."""
        out = [1.0 if i == genome.family else 0.0 for i in range(len(self.families))]
        for i, fam in enumerate(self.families):
            for var in fam.variables:
                active = i == genome.family
                if isinstance(var, CategoricalVariable):
                    value = genome.values.get(var.path) if active else None
                    out += [1.0 if active and value == c else 0.0 for c in var.choices]
                elif not active:
                    out.append(0.0)
                elif isinstance(var, FloatVariable):
                    out.append(var.to_unit(float(genome.values[var.path])))
                else:
                    span = max(var.high - var.low, 1)
                    out.append((int(genome.values[var.path]) - var.low) / span)
        return np.asarray(out, dtype=float)

    def overrides(self, genome: Genome) -> dict[str, Override]:
        family = self.families[genome.family]
        result: dict[str, Override] = {}
        for path, value in family.fixed.items():
            if isinstance(value, dict) and "value" in value:
                result[path] = Override(float(value["value"]), unit=value.get("unit"))
            else:
                result[path] = Override(value)
        for var in family.variables:
            value = genome.values[var.path]
            if isinstance(var, FloatVariable):
                result[var.path] = Override(float(value), unit=var.unit, mode=var.mode)
            else:
                result[var.path] = Override(value)
        return result
