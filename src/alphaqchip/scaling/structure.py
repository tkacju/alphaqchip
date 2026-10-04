"""Structural scaling relations: combinatorics and published constructions.

The relations here are exact counting arguments or cited constructions; the
hardware descriptors they are applied to (multiplexing factors, line pitch,
I/O limits, ...) are inputs and, for the seed architectures, TOY values.

* Lines per tile of n cells: individual ``lam*n``; crossbar ``lam*2*ceil(sqrt n)``
  (one line per row and per column, coincidence addressing); frequency
  multiplexed ``lam*ceil(n/m)``; global ``lam`` (one shared drive per tile).
* Spatial crowding: cells closer than the addressing resolution ``s`` share a
  spatial channel; in a square array of pitch ``p`` a channel covers
  ``ceil((s/p)^2)`` cells, which must then be told apart spectrally.
* Perimeter escape: a ``sqrt(n) x sqrt(n)`` tile of pitch ``p`` offers
  ``4 sqrt(n) p layers / w`` routing tracks of pitch ``w`` across its
  perimeter. Needing more lines forces a larger pitch (the I/O argument behind
  Rent's rule; cf. Franke, Clarke, Vandersypen, Veldhorst, "Rent's rule and
  extensibility in quantum computing", Microprocess. Microsyst. 67, 1 (2019)).
* Residual crosstalk from couplings ~ r^-q adds in quadrature over partners
  (TOY aggregation rule): the per-cell factor is the lattice sum
  ``sum_j (a/r_j)^(2q)`` over a finite square array, normalised to the four
  nearest neighbours.
* Rotated surface code: ``2 d^2 - 1`` cells per logical qubit.
* Lattice-surgery routing (Litinski, "A Game of Surface Codes", Quantum 3,
  128 (2019)): compact block ``1.5 L + 3`` patches, intermediate block
  ``2 L + 4`` patches for ``L`` logical qubits.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import ControlScheme, CrosstalkRange, ReadoutScheme

FloatArray = npt.NDArray[np.float64]
#: Margins are capped so "unlimited" stays finite (constraints treat inf as missing).
MARGIN_CAP = 1e6
NEAREST_NEIGHBOURS = 4  # square lattice


def control_lines(scheme: ControlScheme, n: float, lines_per_cell: float, mux: int) -> float:
    """Control lines needed by one tile of ``n`` cells."""
    if scheme is ControlScheme.INDIVIDUAL:
        return lines_per_cell * n
    if scheme is ControlScheme.CROSSBAR:
        return lines_per_cell * 2.0 * math.ceil(math.sqrt(n))
    if scheme is ControlScheme.FREQUENCY_MULTIPLEXED:
        return lines_per_cell * math.ceil(n / mux)
    return lines_per_cell  # GLOBAL: one shared drive (set) per tile


def readout_channels(scheme: ReadoutScheme, n: float, mux: int) -> float:
    if scheme is ReadoutScheme.INDIVIDUAL:
        return n
    if scheme is ReadoutScheme.IMAGING:
        return 1.0  # one detector array per tile, all cells in parallel
    return float(math.ceil(n / mux))  # frequency or time multiplexed


def readout_time_factor(scheme: ReadoutScheme, mux: int) -> float:
    """Factor on the measurement time: time-multiplexed channels read cells one by one."""
    return float(mux) if scheme is ReadoutScheme.TIME_MULTIPLEXED else 1.0


def spot_crowding(pitch: FloatArray, min_spatial_pitch: FloatArray | None) -> FloatArray:
    """Cells sharing one spatial channel: ``max(1, ceil((s/p)^2))``."""
    if min_spatial_pitch is None:
        return np.ones_like(pitch)
    ratio = np.asarray(min_spatial_pitch, dtype=float) / np.asarray(pitch, dtype=float)
    return np.maximum(1.0, np.ceil(ratio**2 - 1e-9))


def spectral_fanout(scheme: ControlScheme, n_tile: float, mux: int) -> float:
    """Cells one control drive reaches and that must be selected by frequency."""
    if scheme is ControlScheme.FREQUENCY_MULTIPLEXED:
        return float(mux)
    if scheme is ControlScheme.GLOBAL:
        return float(n_tile)
    return 1.0  # individual lines; crossbar selects by row/column coincidence


def readout_spectral_fanout(scheme: ReadoutScheme, mux: int) -> float:
    return float(mux) if scheme is ReadoutScheme.FREQUENCY_MULTIPLEXED else 1.0


def shared_line_fanout(scheme: ControlScheme, n_tile: float, mux: int) -> float:
    """Cells hit at once by a fault on one control line (correlated-error cluster size)."""
    if scheme is ControlScheme.CROSSBAR:
        return float(math.ceil(math.sqrt(n_tile)))
    if scheme is ControlScheme.FREQUENCY_MULTIPLEXED:
        return float(mux)
    if scheme is ControlScheme.GLOBAL:
        return float(n_tile)
    return 1.0


_EXACT_SIDE = 97


@lru_cache(maxsize=4096)
def _square_lattice_sum(side: int, power: float) -> float:
    """sum over sites j != i of (x^2 + y^2)^(-power/2) for the most central site i of a
    side x side array (lattice units).

    Exact for side <= 97; larger arrays add the continuum tail
    2 pi (R0^(2-p) - R^(2-p)) / (p - 2) beyond radius 48.
    """
    if side <= _EXACT_SIDE:
        low = -((side - 1) // 2)
        coords = np.arange(low, low + side, dtype=float)
    else:
        coords = np.arange(-48, 49, dtype=float)
    x, y = np.meshgrid(coords, coords)
    r2 = (x**2 + y**2).ravel()
    r2 = r2[r2 > 0]
    total = float(np.sum(r2 ** (-power / 2.0)))
    if side > _EXACT_SIDE and power > 2.0:
        r0, r1 = 48.5, (side - 1) / 2.0
        total += 2.0 * math.pi * (r0 ** (2.0 - power) - r1 ** (2.0 - power)) / (power - 2.0)
    return total


def crosstalk_factor(
    n_cells: float,
    rng: CrosstalkRange,
    exponent: float,
    z: int = NEAREST_NEIGHBOURS,
) -> float:
    """Per-cell crosstalk relative to the nearest-neighbour-only value of an infinite array."""
    n = max(float(n_cells), 1.0)
    if rng is CrosstalkRange.ALL_TO_ALL:
        return (n - 1.0) / z
    if rng is CrosstalkRange.NEAREST_NEIGHBOUR:
        return min(n - 1.0, float(z)) / z
    side = max(math.ceil(math.sqrt(n)), 1)
    if side == 1:
        return 0.0
    return _square_lattice_sum(side, 2.0 * exponent) / z


def significant_partners(
    n_cells: float,
    rng: CrosstalkRange,
    exponent: float,
    significance: float,
    z: int = NEAREST_NEIGHBOURS,
) -> float:
    """Partners per cell whose crosstalk exceeds ``significance`` x nearest-neighbour value."""
    n = max(float(n_cells), 1.0)
    if rng is CrosstalkRange.ALL_TO_ALL:
        return n - 1.0
    if rng is CrosstalkRange.NEAREST_NEIGHBOUR:
        return min(n - 1.0, float(z))
    radius = significance ** (-1.0 / (2.0 * exponent))  # in units of the pitch
    within = math.pi * radius**2 - 1.0  # lattice points in the disc, minus the cell itself
    return float(min(n - 1.0, max(float(z), within)))


def escape_pitch(lines: float, n_tile: float, line_pitch: FloatArray, layers: int) -> FloatArray:
    """Smallest cell pitch at which ``lines`` tracks leave a tile through its perimeter."""
    return lines * np.asarray(line_pitch, dtype=float) / (4.0 * math.sqrt(n_tile) * layers)


def routing_patches(n_logical: float, model: str) -> float:
    """Surface-code patches (incl. routing space) for ``n_logical`` logical qubits."""
    if model == "litinski_compact":
        return 1.5 * n_logical + 3.0
    if model == "litinski_intermediate":
        return 2.0 * n_logical + 4.0
    return float(n_logical)


def surface_code_cells(distance: float) -> float:
    return 2.0 * distance * distance - 1.0


def module_grid_links(
    modules: FloatArray, cells_per_module: FloatArray, per_cell: float
) -> FloatArray:
    """Quantum links between modules on a square grid: (2M - 2 sqrt M) edges of sqrt(n) cells."""
    m = np.asarray(modules, dtype=float)
    edges = np.maximum(2.0 * m - 2.0 * np.sqrt(m), 0.0)
    return edges * np.sqrt(np.asarray(cells_per_module, dtype=float)) * per_cell
