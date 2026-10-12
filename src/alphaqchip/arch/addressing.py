"""The 2D frequency-addressing problem: spectral classes and an analytic gate and round error
model for dipolar molecular-spin arrays (Stage-1 screen of the architecture search).

**Why classes.** A CZ between neighbours a and b is the always-on ZZ itself, isolated by
echoes:
- every coupling involving a or b must be refocused;
- so must every coupling between idle spins.

A selective echo refocuses a pair's ZZ only if it flips one partner and not the other, which
needs different spectral classes. Same-class pairs keep their ZZ, unless a global decoupling
sequence averages it (Hamiltonian engineering, :mod:`alphaqchip.arch.decoupling`).

**Class graph.** Pairs coupled above the tolerance J_tol must not share a class, so the minimum
number of classes K is the chromatic number of the graph with edges where |T_zz| >= J_tol.
Here it comes from DSATUR on a periodic patch, plus a lower bound from the largest clique.
J_tol is set by the error budget per round: sum over same-class partners of (pi J t_round)^2
<= eps_budget.

**Spectral budget.** Each class needs a frequency slot of width
Delta f >= kappa Omega + 6 sigma_line, where:
- kappa = selectivity of shaped pulses (default 10 for <= 1e-4 crosstalk);
- Omega = Rabi frequency;
- sigma_line = dipolar line spread from all neighbours in random states plus the inhomogeneous
  width.

K classes need K Delta f of tunable spread from the frequency-engineering sources:
- hyperfine manifolds;
- orientation classes;
- chemical classes;
- local field patterns.

**Errors per operation** (first order; decoherence uses the T2 that applies during it):
- **1q:** t_1q / T2 + leakage (S = 3/2: (Omega/2D')^2 if the satellites sit at 2D') +
  crosstalk 1e-4;
- **CZ:** 2 t_CZ / T2, with t_CZ = 1/(2 |T_zz|) for the gated pair (3x longer under global
  decoupling, which scales the inter-class zz coupling by 1/3);
- **idle per round:** t_round / T2_idle;
- **measurement and initialisation:** from the readout architecture (inputs, never assumed).

The round is one surface-code cycle: 4 CZ layers, 4 single-qubit layers, readout and reset.
Layers of different classes run in parallel when multi-tone pulses are allowed, otherwise in
sequence (K-fold longer).
"""

from __future__ import annotations

import functools
import math
from dataclasses import asdict, dataclass, field
from typing import Any

import networkx as nx
import numpy as np
import numpy.typing as npt

from alphaqchip.arch.dipolar import J0_HZ_NM3, Layout, coupling_matrix, line_spread

FloatArray = npt.NDArray[np.float64]


def classes_needed(layout: Layout, field_dir: FloatArray, j_tol: float, core: float = 0.6
                   ) -> dict[str, Any]:
    """Spectral classes K for coupling tolerance ``j_tol`` (Hz): DSATUR colouring of the
    interaction graph of the patch, counted on its inner ``core`` fraction to limit edge
    effects, plus a clique lower bound."""
    t = coupling_matrix(layout.positions_nm, field_dir)
    adj = np.abs(t) >= j_tol
    g = nx.Graph()
    n = len(layout.positions_nm)
    g.add_nodes_from(range(n))
    rows, cols = np.nonzero(np.triu(adj, 1))
    g.add_edges_from(zip(rows.tolist(), cols.tolist(), strict=True))
    colour = nx.coloring.greedy_color(g, strategy="DSATUR")
    k_all = 1 + max(colour.values()) if colour else 1
    c = layout.positions_nm[:, :2]
    centre = c.mean(axis=0)
    span = np.max(np.abs(c - centre), axis=0)
    inner = [i for i in range(n) if np.all(np.abs(c[i] - centre) <= core * span)]
    k_inner = len({colour[i] for i in inner}) if inner else k_all
    clique = max((len(q) for q in nx.find_cliques(g.subgraph(inner) if inner else g)), default=1)
    degree = float(np.mean(adj[inner].sum(axis=1))) if inner else float(np.mean(adj.sum(axis=1)))
    return {"K_dsatur": int(k_inner), "K_patch": int(k_all), "K_clique_lower": int(clique),
            "mean_partners_above_tol": degree}


def classes_hex_estimate(pitch_nm: float, j_tol_hz: float, angular: float = 1.0
                         ) -> dict[str, float]:
    """Analytic class count when the interaction radius exceeds any patch: same-class spins must
    be at least R apart, where |T_zz(R)| = j_tol (|1 - 3 cos^2| = ``angular``); the densest
    arrangement of such points is hexagonal, so K >= (sqrt3/2)(R/pitch)^2 for R >> pitch."""
    r = (J0_HZ_NM3 * angular / j_tol_hz) ** (1.0 / 3.0)
    return {"R_nm": r, "K_hex": max(1.0, math.sqrt(3.0) / 2.0 * (r / pitch_nm) ** 2)}


@functools.lru_cache(maxsize=4096)
def central_pulse_error(d_prime_hz: float, rabi_hz: float, shape: str = "gaussian",
                        steps: int = 400) -> dict[str, float]:
    """Exact pi pulse on the central transition of an S = 3/2 spin with axial splitting D'
    along the field (rotating frame of the central line; satellites at +-2D'). ``rabi_hz`` is
    the central-transition Rabi frequency: |<+1/2|S_x|-1/2>| = 1, so the drive is
    (Omega/2) S_x and a rectangular pi pulse lasts 1/(2 Omega).
    Returns the leakage out of {|+1/2>, |-1/2>} and the gate error (1 - average fidelity of the
    projected qubit map, including leakage)."""
    from scipy.linalg import expm

    sx = np.zeros((4, 4))
    m = [1.5, 0.5, -0.5, -1.5]
    for i in range(3):
        v = 0.5 * math.sqrt(1.5 * 2.5 - m[i + 1] * (m[i + 1] + 1))
        sx[i, i + 1] = sx[i + 1, i] = v
    sz2 = np.diag([x * x - 1.25 for x in m])
    h0 = 2 * math.pi * d_prime_hz * sz2
    if shape == "square":
        t = 1.0 / (2.0 * rabi_hz)
        env = np.ones(steps)
    else:  # Gaussian, truncated at +-2.5 sigma, same peak Rabi
        x = np.linspace(-2.5, 2.5, steps)
        env = np.exp(-x * x / 2.0)
        t = 1.0 / (2.0 * rabi_hz * np.mean(env))
    dt = t / steps
    u = np.eye(4, dtype=complex)
    for a in env:
        u = expm(-1j * dt * (h0 + 2 * math.pi * 0.5 * rabi_hz * a * sx)) @ u  # Omega_R = rabi
    q = u[np.ix_([1, 2], [1, 2])]
    leak = 1.0 - float(np.mean(np.sum(np.abs(q) ** 2, axis=0)))
    target = np.array([[0, -1j], [-1j, 0]])
    f_pro = abs(np.trace(target.conj().T @ q)) ** 2 / 4.0
    f_avg = (2 * f_pro + (1 - leak)) / 3.0
    return {"duration_s": t, "leakage": leak, "gate_error": max(0.0, 1.0 - f_avg)}


@dataclass(frozen=True)
class Species:
    """A molecular spin qubit. All values from the evidence database or labelled what-ifs."""

    name: str
    spin: float  # 0.5 or 1.5 (central transition)
    t2_hahn: float  # s
    t2_dd: float  # s, under decoupling (idle and gates if dynamically protected)
    t1: float  # s
    d_prime_hz: float = 0.0  # satellite offset for S = 3/2 (axial splitting along B)
    inhomogeneous_hz: float = 0.0  # extra static line width (std)
    provenance: str = ""


@dataclass(frozen=True)
class Control:
    rabi_hz: float = 10e6
    kappa: float = 10.0  # class slot >= kappa * rabi
    multitone: bool = True  # classes driven in parallel
    dynamically_protected: bool = False  # gates and idles under DD (T2_dd applies)
    echo_overhead: float = 0.2  # extra time fraction for refocusing pulses
    #: global homonuclear decoupling of same-class pairs (WAHUHA/MREV type): the fraction of a
    #: same-class coupling that survives (from alphaqchip.arch.decoupling). It applies to the
    #: anisotropic part only; S = 3/2 central-transition pairs keep their isotropic part.
    global_decoupling_residual: float | None = None


@dataclass(frozen=True)
class Readout:
    """The readout and initialisation route (all required, none assumed)."""

    name: str
    t_meas: float  # s
    eps_meas: float
    eps_init: float
    provenance: str = ""


@dataclass
class ArrayErrors:
    layout: str
    pitch_nm: float
    j_nn_hz: float
    sigma_line_hz: float
    t_1q: float
    t_cz: float
    t_round: float
    eps_1q: float
    eps_cz: float
    eps_idle_round: float
    eps_meas: float
    eps_init: float
    classes_needed: int
    classes_slot_hz: float
    spectral_span_needed_hz: float
    j_tol_hz: float
    leak_1q: float
    notes: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


def same_class_tolerance(t_round: float, spin: float, eps_budget: float = 1e-3,
                         partners: int = 8, residual: float | None = None) -> float:
    """Largest |T_zz| (Hz) a same-class pair may keep over a round.

    - **Spin 1/2:** the pair keeps (T/4) s_z s_z; the error is about (pi T t)^2.
    - **S = 3/2 central transitions:** the flip-flop coefficient is twice the ZZ one (the
      isotropic part of the projected dipolar coupling), so the tolerance halves.
    - **Global decoupling** divides the coupling by ``residual`` for spin 1/2. For S = 3/2 only
      the anisotropic part is averaged; the isotropic part (equal in size) survives.
    """
    j = math.sqrt(eps_budget / partners) / (math.pi * t_round)
    if spin > 0.5:
        j /= 2.0
        if residual is not None:
            j /= 1.0  # the isotropic exchange is invariant under global rotations
    elif residual is not None:
        j /= max(residual, 1e-6)
    return j


def array_errors(
    layout: Layout, field_dir: FloatArray, sp: Species, ctl: Control, ro: Readout,
    eps_budget_same_class: float = 1e-3, angular: float = 1.0,
) -> ArrayErrors:
    """Stage-1 error model of a surface-code round on ``layout`` (see module doc)."""
    t = coupling_matrix(layout.positions_nm, field_dir)
    n = len(t)
    centre = layout.positions_nm[:, :2].mean(axis=0)
    i0 = int(np.argmin(np.linalg.norm(layout.positions_nm[:, :2] - centre, axis=1)))
    row = np.abs(t[i0])
    j_nn = float(np.max(row))  # strongest partner of the central spin: the CZ coupling
    sigma = float(line_spread(t)[i0])
    sigma_line = math.hypot(sigma, sp.inhomogeneous_hz)
    t2_gate = sp.t2_dd if ctl.dynamically_protected else sp.t2_hahn
    t2_idle = sp.t2_dd if ctl.dynamically_protected else sp.t2_hahn
    if sp.spin > 0.5:
        pulse = central_pulse_error(round(sp.d_prime_hz, 3), round(ctl.rabi_hz, 3))
        t_1q, coherent_1q, leak = pulse["duration_s"], pulse["gate_error"], pulse["leakage"]
    else:
        t_1q, coherent_1q, leak = 1.0 / (2.0 * ctl.rabi_hz), 0.0, 0.0
    t_cz = (1.0 / (2.0 * j_nn)) * (1.0 + ctl.echo_overhead)
    if ctl.global_decoupling_residual is not None:
        t_cz *= 3.0  # inter-class zz is scaled by 1/3 under the decoupling cycle (decoupling.py)
    eps_1q = t_1q / t2_gate + coherent_1q + 1e-4
    eps_cz = 2.0 * t_cz / t2_gate + 2e-4
    if sp.spin > 0.5 and j_nn > 0.25 * abs(sp.d_prime_hz):
        eps_cz += 0.5  # the coupling mixes the central transition with the satellites
    t_round_core = 4 * t_cz + 4 * t_1q + ro.t_meas
    j_tol = same_class_tolerance(t_round_core, sp.spin, eps_budget_same_class,
                                 residual=ctl.global_decoupling_residual)
    hexk = classes_hex_estimate(layout.pitch_nm, j_tol, angular)
    cls: dict[str, Any] = (
        classes_needed(layout, field_dir, j_tol)
        if hexk["R_nm"] < 0.3 * np.ptp(layout.positions_nm[:, 0])
        else {"K_dsatur": None, "note": "patch smaller than 3 R"})
    k = int(max(math.ceil(hexk["K_hex"]), int(cls.get("K_dsatur") or 1)))
    layers = 1 if ctl.multitone else k
    t_round = 4 * t_cz * layers + 4 * t_1q * layers + ro.t_meas
    slot = ctl.kappa * ctl.rabi_hz + 6.0 * sigma_line
    eps_idle = t_round / t2_idle
    return ArrayErrors(
        layout=layout.name, pitch_nm=layout.pitch_nm, j_nn_hz=j_nn, sigma_line_hz=sigma_line,
        t_1q=t_1q, t_cz=t_cz, t_round=t_round, eps_1q=eps_1q, eps_cz=eps_cz,
        eps_idle_round=eps_idle, eps_meas=ro.eps_meas, eps_init=ro.eps_init,
        classes_needed=k, classes_slot_hz=slot, spectral_span_needed_hz=k * slot,
        j_tol_hz=j_tol, leak_1q=leak,
        notes={"n_spins_patch": n, "classes_dsatur": cls, "classes_hex": hexk,
               "t2_gate": t2_gate, "t2_idle": t2_idle, "coherent_1q": coherent_1q},
    )


#: computed 2026-10-12 (docs/arch_program/data/surface_code_calibration.json): Stim 1.16 rotated
#: memory, rounds = d, uniform circuit depolarising noise p (after Clifford, before each round on
#: data, measurement and reset flips), PyMatching 2.4; d = 3/5/7 cross between p = 1.1 and 1.2 %;
#: low-p fit eps_L = A (p/p_th)^((d+1)/2) with A = 0.035-0.040.
P_THRESHOLD = 0.011
PREFACTOR = 0.04


def surface_code_projection(e: ArrayErrors, p_threshold: float = P_THRESHOLD,
                            prefactor: float = PREFACTOR,
                            distances: tuple[int, ...] = (3, 5, 7)) -> dict[str, Any]:
    """Stage-1 projection: p = max(eps_cz, eps_1q, eps_meas, eps_init, eps_idle/4) per location;
    logical error per round ~ A (p/p_th)^((d+1)/2) (calibrated above)."""
    p = max(e.eps_cz, e.eps_1q, e.eps_meas, e.eps_init, e.eps_idle_round / 4.0)
    lam = p_threshold / p
    return {"p_eff": p, "Lambda": lam,
            "logical_per_round": {d: min(0.5, prefactor * (p / p_threshold) ** ((d + 1) / 2))
                                  for d in distances},
            "below_threshold": p < p_threshold}
