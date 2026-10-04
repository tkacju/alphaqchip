"""Yield arithmetic (exact given its assumptions) and a TOY complexity score."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import DemonstrationStatus

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray


def compound_yield(yields: Sequence[ArrayLike]) -> FloatArray:
    """Probability that every independent step succeeds."""
    out = np.asarray(1.0)
    for y in yields:
        out = out * np.clip(np.asarray(y, dtype=float), 0.0, 1.0)
    return np.asarray(out, dtype=float)


def poisson_yield(defect_density_per_m2: ArrayLike, area_m2: ArrayLike) -> FloatArray:
    """Classic Poisson die-yield model Y = exp(-D A)."""
    return np.exp(
        -np.asarray(defect_density_per_m2, dtype=float) * np.asarray(area_m2, dtype=float)
    )


def gaussian_placement_yield(
    pitch: ArrayLike, sigma: ArrayLike, tolerance_fraction: float
) -> FloatArray:
    """P(|placement error| < tolerance * pitch) per axis for Gaussian error of std sigma.

    Exact for its assumptions (independent Gaussian error, symmetric tolerance);
    applied to one axis. Square for 2-D placement if both axes matter.
    """
    from scipy.special import erf

    tol = tolerance_fraction * np.asarray(pitch, dtype=float)
    return np.asarray(erf(tol / (np.sqrt(2.0) * np.asarray(sigma, dtype=float))), dtype=float)


def cells_to_fabricate(working_cells: ArrayLike, cell_yield: ArrayLike) -> FloatArray:
    """Expected cells to fabricate for ``working_cells`` good ones.

    Assumes failed cells can be detected and routed around (reconfiguration or
    post-selection). Architectures without that ability need full-array yield
    instead, which is exponentially worse; this assumption is flagged by the
    cost evaluator.
    """
    y = np.asarray(cell_yield, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(y > 0, np.asarray(working_cells, dtype=float) / y, np.inf)


def toy_complexity_score(
    base: ArrayLike,
    n_material_kinds: int,
    deterministic_placement: DemonstrationStatus | None,
    *,
    per_material_kind: float,
    placement_penalty_per_rank: float,
) -> FloatArray:
    """TOY manufacturing complexity: base + heterogeneity + unproven deterministic placement."""
    penalty = per_material_kind * max(0, n_material_kinds - 1)
    if deterministic_placement is not None:
        missing_rank = DemonstrationStatus.DEMONSTRATED_SINGLE.rank - deterministic_placement.rank
        penalty += placement_penalty_per_rank * missing_rank
    return np.asarray(base, dtype=float) + penalty
