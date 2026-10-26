"""Ab initio hyperfine tensors of the NV- centre from an H-terminated diamond cluster (PySCF).

This replaces the point-dipole tensors of ``alphaqchip.spin.registers.point_dipole_tensor`` for
carbon-13 sites near the NV, where the Fermi-contact term and the spatial extent of the spin
density matter (Phase III excluded every site closer than 0.7 nm for that reason).

**Cluster.** Diamond lattice (a = 3.567 Angstrom, ideal positions, unrelaxed), vacancy at the
origin, nitrogen at a/4 [111]; every lattice atom within ``radius`` of the vacancy; atoms with
fewer than two cluster neighbours removed (repeatedly); every other missing bond capped with
hydrogen at 1.09 Angstrom. The three carbons next to the vacancy keep their dangling bonds.
The sphere is centred on the C3 axis, so the cluster has C3v symmetry. Coordinates are in the
NV frame of ``alphaqchip.spin.nv_dd_gates.diamond_sites`` (z along [111], x along [1-10]).

**Electronic structure.** NV-: charge -1, triplet (2S = 2), unrestricted Kohn-Sham.

**Hyperfine tensor** in H = S . A . I (Hz), the convention of ``point_dipole_tensor``:

    A = A_iso 1 + A_dip,
    A_iso = (2 mu0 / 3) g_e mu_B gamma_N rho_s(R) / (2S),
    A_dip,ij = (mu0 / 4 pi) g_e mu_B gamma_N / (2S) * int rho_s(r) (3 x_i x_j - x^2 d_ij) / x^5,

with rho_s = rho_alpha - rho_beta (integrating to 2S) and x = r - R. The dipolar integral is the
traceless part of the field-gradient integral <mu| d_i d_j 1/|r - R| |nu> contracted with the
spin-density matrix (``int1e_ipiprinv`` + ``int1e_iprinvip`` and their transposes; the delta
term only changes the trace). Sites outside the cluster get the dipolar tensor of the computed
spin density by quadrature on the DFT grid; their contact term is not computed (it decays
exponentially; ``contact_envelope`` fits the decay from the cluster atoms).

Point-dipole check: a spin density 2S delta(r - r0) gives A_dip = (mu0/4pi) g mu_B gamma (3nn - 1)
/ |r0 - R|^3, the formula of ``point_dipole_tensor`` (tested).
"""

from __future__ import annotations

import itertools
import math
import time
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy import constants

FloatArray = npt.NDArray[np.float64]

DIAMOND_A = 3.567  # Angstrom
CC_BOND = DIAMOND_A * math.sqrt(3.0) / 4.0  # 1.5446 Angstrom
CH_BOND = 1.09
ANGSTROM_TO_BOHR = 1.0 / 0.529177210903
BOHR_M = constants.physical_constants["Bohr radius"][0]
MU_B = constants.physical_constants["Bohr magneton"][0]
G_E = 2.0028  # NV- g factor (Felton 2009: 2.0028-2.0030); the repo's point dipole uses 2.003

GAMMA_HZ_PER_T = {"13C": 10.7084e6, "14N": 3.0777e6, "15N": -4.3173e6, "1H": 42.577e6}


def nv_frame() -> FloatArray:
    """Rows x, y, z of the NV frame in cubic coordinates (as ``diamond_sites``)."""
    z = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    x = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    return np.vstack([x, np.cross(z, x), z])


@dataclass
class Cluster:
    symbols: list[str]
    positions: FloatArray  # Angstrom, NV frame, vacancy at the origin
    lattice: npt.NDArray[np.bool_]  # True for lattice atoms (C, N); False for capping H
    radius: float

    @property
    def n_carbon(self) -> int:
        return sum(1 for s in self.symbols if s == "C")

    @property
    def n_hydrogen(self) -> int:
        return sum(1 for s in self.symbols if s == "H")

    def formula(self) -> str:
        return f"C{self.n_carbon}H{self.n_hydrogen}N(-)"

    def atoms(self) -> list[tuple[str, tuple[float, float, float]]]:
        return [(s, (float(p[0]), float(p[1]), float(p[2])))
                for s, p in zip(self.symbols, self.positions, strict=True)]


def _lattice_points(radius: float) -> FloatArray:
    n = math.ceil(radius / DIAMOND_A) + 2
    basis = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
    cells = np.array([[i, j, k] for i in range(-n, n + 1) for j in range(-n, n + 1)
                      for k in range(-n, n + 1)], dtype=float)
    pts = (cells[:, None, :] + basis[None, :, :]).reshape(-1, 3)
    pts = np.concatenate([pts, pts + 0.25]) * DIAMOND_A
    return np.asarray(pts)


def nv_cluster(radius: float, min_neighbours: int = 2) -> Cluster:
    """The H-terminated NV- cluster of all lattice atoms within ``radius`` (Angstrom) of the
    vacancy (see the module docstring)."""
    pts = _lattice_points(radius + 2 * CC_BOND)
    r = np.linalg.norm(pts, axis=1)
    vac = r < 1e-6
    nitrogen = np.linalg.norm(pts - DIAMOND_A * 0.25, axis=1) < 1e-6
    inside = (r <= radius + 1e-9) & ~vac
    idx = np.flatnonzero(inside)
    sel = pts[idx]

    def neighbour_lists(p: FloatArray) -> list[list[int]]:
        d = np.linalg.norm(p[:, None, :] - p[None, :, :], axis=2)
        return [list(np.flatnonzero((row > 0.1) & (row < CC_BOND * 1.1))) for row in d]

    keep = np.ones(len(sel), dtype=bool)
    is_n = nitrogen[idx]
    while True:
        nb = neighbour_lists(sel[keep])
        sub = np.flatnonzero(keep)
        drop = [sub[i] for i, n in enumerate(nb) if len(n) < min_neighbours and not is_n[sub[i]]]
        if not drop:
            break
        keep[drop] = False
    sel = sel[keep]
    is_n = is_n[keep]
    # bonds of every lattice atom: the four tetrahedral directions of its sublattice
    sym, pos, lat = [], [], []
    tet_a = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float) / 4.0
    for k, p in enumerate(sel):
        sym.append("N" if is_n[k] else "C")
        pos.append(p)
        lat.append(True)
    occupied = np.vstack([sel, np.zeros((1, 3))])  # the vacancy counts as occupied: no H there
    for p in sel:
        # sublattice A sites are fcc points; sublattice B is shifted by a/4 (1, 1, 1)
        frac = p / DIAMOND_A
        on_a = np.allclose(frac * 2 - np.round(frac * 2), 0.0, atol=1e-6)
        dirs = tet_a if on_a else -tet_a
        for dvec in dirs * DIAMOND_A:
            q = p + dvec
            if np.min(np.linalg.norm(occupied - q, axis=1)) < 0.1:
                continue
            u = dvec / np.linalg.norm(dvec)
            sym.append("H")
            pos.append(p + CH_BOND * u)
            lat.append(False)
    rot = nv_frame()
    positions = np.asarray(pos) @ rot.T
    return Cluster(sym, positions, np.asarray(lat), radius)


# --------------------------------------------------------------------- SCF
@dataclass
class ScfResult:
    mol: Any
    mf: Any
    dm_a: FloatArray
    dm_b: FloatArray
    energy: float
    converged: bool
    seconds: float
    s2: float
    method: str
    log: dict[str, Any] = field(default_factory=dict)


def build_mol(cluster: Cluster, near_basis: str = "6-31g*", far_basis: str = "6-31g",
              near_radius: float = 4.5, n_basis: str = "cc-pcvdz", h_basis: str = "6-31g",
              max_memory: int = 4500, verbose: int = 0) -> Any:
    """PySCF molecule: near carbons (r <= near_radius) and the nitrogen get the larger basis."""
    from pyscf import gto

    atoms: list[tuple[str, tuple[float, ...]]] = []
    basis: dict[str, str] = {}
    for k, (s, p) in enumerate(zip(cluster.symbols, cluster.positions, strict=True)):
        r = float(np.linalg.norm(p))
        if s == "C":
            label = "C1" if r <= near_radius else "C2"
            basis.setdefault(label, near_basis if r <= near_radius else far_basis)
        elif s == "N":
            label = "N1"
            basis.setdefault(label, n_basis)
        else:
            label = "H1"
            basis.setdefault(label, h_basis)
        atoms.append((label, tuple(float(v) for v in p)))
        del k
    mol = gto.M(atom=atoms, basis=basis, charge=-1, spin=2, unit="Angstrom",
                max_memory=max_memory, verbose=verbose)
    return mol


def run_uks(mol: Any, xc: str = "b3lyp", density_fit: bool = False, conv_tol: float = 1e-7,
            grids_level: int = 3, max_cycle: int = 100, dm0: Any = None, chkfile: str | None = None,
            verbose: int = 4) -> ScfResult:
    from pyscf import dft

    start = time.perf_counter()
    mf = dft.UKS(mol)
    mf.xc = xc
    mf.conv_tol = conv_tol
    mf.max_cycle = max_cycle
    mf.grids.level = grids_level
    mf.verbose = verbose
    mf.level_shift = 0.1
    mf.damp = 0.3
    mf.diis_start_cycle = 2
    if chkfile:
        mf.chkfile = chkfile
    if density_fit:
        mf = mf.density_fit()
    energy = mf.kernel(dm0=dm0)
    if not mf.converged:
        mf.level_shift = 0.0
        mf.damp = 0.0
        energy = mf.kernel(dm0=mf.make_rdm1())
    dm_a, dm_b = mf.make_rdm1()
    s2 = float(mf.spin_square()[0])
    basis_desc = ", ".join(f"{k}: {v}" for k, v in sorted(mol.basis.items())) if isinstance(
        mol.basis, dict) else str(mol.basis)
    return ScfResult(mol, mf, np.asarray(dm_a), np.asarray(dm_b), float(energy),
                     bool(mf.converged), time.perf_counter() - start, s2,
                     f"UKS {xc.upper()} ({basis_desc}){', DF' if density_fit else ''}, "
                     f"grid level {grids_level}")


# --------------------------------------------------------------------- tensors
def _prefactor_hz(gamma_hz_per_t: float, two_s: float) -> float:
    """(mu0/4pi) g_e mu_B gamma_N / (2S) / bohr^3, so A_dip = this x T_dip (T in bohr^-3)."""
    return float(constants.mu_0 / (4 * math.pi) * G_E * MU_B * gamma_hz_per_t / two_s
                 / BOHR_M**3)


def contact_hz(rho_s_au: float, gamma_hz_per_t: float, two_s: float) -> float:
    """A_iso (Hz) from the spin density at the nucleus (bohr^-3)."""
    return float((2.0 / 3.0) * constants.mu_0 * G_E * MU_B * gamma_hz_per_t * rho_s_au
                 / BOHR_M**3 / two_s)


def spin_density_matrix(res: ScfResult) -> FloatArray:
    return np.asarray(res.dm_a - res.dm_b)


def field_gradient_tensor(mol: Any, dm_s: FloatArray, point_bohr: FloatArray) -> FloatArray:
    """int rho_s(r) d_i d_j 1/|r - R| over the spin density, traceless part (bohr^-3)."""
    with mol.with_rinv_origin(point_bohr):
        ipip = mol.intor("int1e_ipiprinv", comp=9).reshape(3, 3, mol.nao, mol.nao)
        ipvip = mol.intor("int1e_iprinvip", comp=9).reshape(3, 3, mol.nao, mol.nao)
    v = ipip + ipip.transpose(0, 1, 3, 2) + ipvip + ipvip.transpose(0, 1, 3, 2)
    t = np.einsum("ijmn,nm->ij", v, dm_s)
    t = 0.5 * (t + t.T)
    return np.asarray(t - np.trace(t) / 3.0 * np.eye(3))


def spin_density_at(mol: Any, dm_s: FloatArray, point_bohr: FloatArray) -> float:
    ao = mol.eval_gto("GTOval", np.asarray(point_bohr, dtype=float).reshape(1, 3))
    return float((ao @ dm_s @ ao.T)[0, 0])


@dataclass(frozen=True)
class SiteTensor:
    index: int
    symbol: str
    position_nm: tuple[float, float, float]
    a_iso_hz: float
    tensor_hz: tuple[tuple[float, ...], ...]  # NV frame, full (contact + dipolar)
    point_dipole_hz: tuple[tuple[float, ...], ...]

    def a(self) -> FloatArray:
        return np.asarray(self.tensor_hz)


def atom_tensors(res: ScfResult, cluster: Cluster, isotope: dict[str, str] | None = None,
                 atom_ids: list[int] | None = None, two_s: float = 2.0) -> list[SiteTensor]:
    """Full hyperfine tensors of cluster lattice atoms (13C for carbon, 14N for nitrogen)."""
    from alphaqchip.spin.registers import point_dipole_tensor

    iso = isotope or {"C": "13C", "N": "14N"}
    dm_s = spin_density_matrix(res)
    out = []
    ids = atom_ids if atom_ids is not None else [k for k, s in enumerate(cluster.symbols)
                                                  if s in iso]
    for k in ids:
        s = cluster.symbols[k]
        gam = GAMMA_HZ_PER_T[iso[s]]
        p_ang = cluster.positions[k]
        p_bohr = p_ang * ANGSTROM_TO_BOHR
        rho = spin_density_at(res.mol, dm_s, p_bohr)
        a_iso = contact_hz(rho, gam, two_s)
        t = field_gradient_tensor(res.mol, dm_s, p_bohr)
        a = a_iso * np.eye(3) + _prefactor_hz(gam, two_s) * t
        pd = point_dipole_tensor(p_ang / 10.0, G_E, gam)
        pos = (float(p_ang[0]) / 10.0, float(p_ang[1]) / 10.0, float(p_ang[2]) / 10.0)
        out.append(SiteTensor(k, s, pos, a_iso,
                              tuple(tuple(float(x) for x in row) for row in a),
                              tuple(tuple(float(x) for x in row) for row in pd)))
    return out


@dataclass
class SpinGrid:
    """The spin density on the DFT integration grid (bohr), for dipolar quadrature."""
    coords: FloatArray
    weighted_rho: FloatArray  # w_g rho_s(r_g), integrates to 2S
    two_s: float

    def total(self) -> float:
        return float(self.weighted_rho.sum())


def spin_grid(res: ScfResult, cutoff: float = 1e-10, block: int = 20000) -> SpinGrid:
    grids = res.mf.grids
    coords = np.asarray(grids.coords)
    weights = np.asarray(grids.weights)
    dm_s = spin_density_matrix(res)
    rho = np.empty(len(coords))
    for i in range(0, len(coords), block):
        ao = res.mol.eval_gto("GTOval", coords[i:i + block])
        rho[i:i + block] = np.einsum("gm,mn,gn->g", ao, dm_s, ao)
    wr = weights * rho
    keep = np.abs(wr) > cutoff * np.max(np.abs(wr))
    return SpinGrid(coords[keep], wr[keep], float(round(np.sum(wr))))


def dipolar_by_quadrature(grid: SpinGrid, points_nm: FloatArray, gamma_hz_per_t: float,
                          chunk: int = 64) -> FloatArray:
    """A_dip (Hz, NV frame) at ``points_nm`` from the gridded spin density. Valid where the
    spin density near the point is negligible (outside the cluster core)."""
    pref = _prefactor_hz(gamma_hz_per_t, grid.two_s)
    pts = np.asarray(points_nm, dtype=float) * 10.0 * ANGSTROM_TO_BOHR
    out = np.empty((len(pts), 3, 3))
    for i in range(0, len(pts), chunk):
        p = pts[i:i + chunk]
        x = grid.coords[None, :, :] - p[:, None, :]  # (c, g, 3)
        r2 = np.einsum("cgi,cgi->cg", x, x)
        inv5 = r2 ** -2.5
        w = grid.weighted_rho[None, :] * inv5
        t = 3.0 * np.einsum("cg,cgi,cgj->cij", w, x, x)
        tr = np.einsum("cg,cg->c", w, r2)
        t -= tr[:, None, None] * np.eye(3)[None]
        out[i:i + chunk] = pref * t
    return out


def contact_envelope(tensors: list[SiteTensor], r_min_nm: float = 0.25) -> dict[str, float]:
    """Fit log|A_iso| = log A0 - r / lambda over carbons beyond r_min (upper envelope: the
    largest |A_iso| in each 0.05 nm shell)."""
    rs = np.array([np.linalg.norm(t.position_nm) for t in tensors if t.symbol == "C"])
    ai = np.array([abs(t.a_iso_hz) for t in tensors if t.symbol == "C"])
    sel = rs >= r_min_nm
    rs, ai = rs[sel], ai[sel]
    edges = np.arange(r_min_nm, rs.max() + 0.05, 0.05)
    env_r, env_a = [], []
    for lo, hi in itertools.pairwise(edges):
        m = (rs >= lo) & (rs < hi)
        if m.any() and ai[m].max() > 0:
            j = np.argmax(np.where(m, ai, -1))
            env_r.append(rs[j])
            env_a.append(ai[j])
    if len(env_r) < 2:
        return {"a0_hz": float("nan"), "lambda_nm": float("nan"), "n": float(len(env_r))}
    slope, icpt = np.polyfit(env_r, np.log(env_a), 1)
    return {"a0_hz": float(math.exp(icpt)), "lambda_nm": float(-1.0 / slope),
            "n": float(len(env_r))}


def principal_values(a: FloatArray) -> FloatArray:
    return np.sort(np.linalg.eigvalsh(0.5 * (a + a.T)))
