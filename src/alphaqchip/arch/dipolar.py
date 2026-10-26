"""Geometry and dipolar couplings of molecular electron-spin arrays.

**Coupling.** Point-dipole electron-electron coupling, H = S1 . T . S2 with
T = J0 g1 g2 / 4 (I - 3 n n^T) / r^3, where J0 = (mu0/4pi)(2 mu_B)^2/h = 52.04 MHz nm^3 (g = 2).

**Secular part along the field b.** T_zz = J0 g1 g2/4 (1 - 3 cos^2 theta_rb)/r^3.

**Central-transition qubits of S = 3/2** (|m = +-1/2>):
- S_z = +-1/2, so the ZZ part acts as for spin 1/2: H_zz = T_zz s_z1 s_z2 with s_z = +-1/2.
- <+1/2|S+|-1/2> = 2, so the flip-flop is 4x that of spin 1/2. It matters only for pairs closer
  in frequency than the coupling.

**Geometries:** square, triangular, chain, islands (clusters), sparse random. They come with
positional disorder and with the field direction relative to the array.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]
J0_HZ_NM3 = 52.04e6  # (mu0/4pi)(g mu_B)^2/h for g = 2, Hz nm^3


def zz_coupling(r_vec_nm: FloatArray, field_dir: FloatArray, g1: float = 2.0, g2: float = 2.0
                ) -> float:
    """Secular ZZ coefficient T_zz (Hz) of two electron spins."""
    r = float(np.linalg.norm(r_vec_nm))
    c = float(np.dot(r_vec_nm, field_dir) / (r * np.linalg.norm(field_dir)))
    return J0_HZ_NM3 * g1 * g2 / 4.0 * (1.0 - 3.0 * c * c) / r**3


def coupling_matrix(pos_nm: FloatArray, field_dir: FloatArray) -> FloatArray:
    """T_zz between all pairs (Hz), zero on the diagonal."""
    n = len(pos_nm)
    out = np.zeros((n, n))
    b = field_dir / np.linalg.norm(field_dir)
    for i in range(n):
        d = pos_nm[i + 1 :] - pos_nm[i]
        r = np.linalg.norm(d, axis=1)
        c = d @ b / r
        out[i, i + 1 :] = J0_HZ_NM3 * (1.0 - 3.0 * c * c) / r**3
    return out + out.T


@dataclass(frozen=True)
class Layout:
    name: str
    positions_nm: FloatArray
    pitch_nm: float
    notes: str = ""


def square(pitch: float, n: int, disorder: float = 0.0, seed: int = 0) -> Layout:
    rng = np.random.default_rng(seed)
    g = np.array([(i, j, 0.0) for i in range(n) for j in range(n)], dtype=float) * pitch
    g[:, :2] += rng.normal(0.0, disorder, (len(g), 2))
    return Layout(f"square_{pitch:g}nm", g, pitch, f"{n}x{n}, disorder {disorder} nm")


def triangular(pitch: float, n: int, disorder: float = 0.0, seed: int = 0) -> Layout:
    rng = np.random.default_rng(seed)
    pts = [(i + 0.5 * (j % 2), j * math.sqrt(3) / 2, 0.0) for i in range(n) for j in range(n)]
    g = np.array(pts) * pitch
    g[:, :2] += rng.normal(0.0, disorder, (len(g), 2))
    return Layout(f"triangular_{pitch:g}nm", g, pitch, f"{n}x{n}, disorder {disorder} nm")


def chain(pitch: float, n: int) -> Layout:
    return Layout(f"chain_{pitch:g}nm", np.array([(i * pitch, 0.0, 0.0) for i in range(n)]),
                  pitch)


def islands(intra: float, inter: float, k: int, n_islands_side: int) -> Layout:
    """Square grid of islands; each island is a k-spin compact cluster (k <= 6) with
    nearest-neighbour spacing ``intra``; island centres are ``inter`` apart."""
    shapes = {
        1: [(0, 0)], 2: [(0, 0), (1, 0)], 3: [(0, 0), (1, 0), (0.5, math.sqrt(3) / 2)],
        4: [(0, 0), (1, 0), (0, 1), (1, 1)], 5: [(0, 0), (1, 0), (2, 0), (0.5, 0.87), (1.5, 0.87)],
        6: [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)],
    }
    base = np.array(shapes[k], dtype=float) * intra
    base -= base.mean(axis=0)
    pts = []
    for i in range(n_islands_side):
        for j in range(n_islands_side):
            for b in base:
                pts.append((i * inter + b[0], j * inter + b[1], 0.0))
    return Layout(f"islands_k{k}_{intra:g}/{inter:g}nm", np.array(pts), inter,
                  f"{k}-spin islands, {intra} nm inside, {inter} nm apart")


def line_spread(t_zz: FloatArray) -> FloatArray:
    """Std (Hz) of each spin's frequency shift from all others in random s_z = +-1/2 states:
    the shift is sum_k T_ik s_zk, so its variance is sum_k T_ik^2 / 4."""
    return np.sqrt(np.sum(t_zz**2, axis=1) / 4.0)


def neighbours_within(t_zz: FloatArray, j_tol: float) -> FloatArray:
    """Number of partners each spin couples to with |T_zz| >= j_tol."""
    return np.sum(np.abs(t_zz) >= j_tol, axis=1).astype(float)


def best_field_direction(pos: FloatArray, directions: Sequence[FloatArray]) -> FloatArray:
    """Field direction maximising the weakest nearest-neighbour |T_zz| (gate speed)."""
    best, best_val = directions[0], -1.0
    for b in directions:
        t = np.abs(coupling_matrix(pos, b))
        np.fill_diagonal(t, np.inf)
        val = float(np.min(np.max(np.where(np.isinf(t), 0, t), axis=1)))
        if val > best_val:
            best, best_val = b, val
    return best
