"""Discovery engine of the architecture program: staged multi-objective search with fast
analytic rejection, a Pareto front with uncertainty, and robustness to fabrication variation.

**Design space (genome):**
- family: B (islands, extended to a 2D code with one NV per ancilla), C (NV hub as ancilla) or
  A (uniform array with sensor readout);
- temperature, species (alphaqchip.arch.designs), molecule spacing r;
- spectral class source (mixed isotopes, 14N, 15N, or a nanomagnet gradient with its offset);
- readout route and shallow-NV T2;
- nuclear storage (B0, B1) and slow-bath frequency tracking.

**Stages:**
1. **Coarse.** Random genomes; hard rules reject at once. The rules are those of the Stage-1
   screen: a rejected readout route, J > D'/4 for S = 3/2, nuclear storage bounded by T1e, and
   the array class and span budgets.
2. **Refine.** An NSGA-II-style evolutionary search over the survivors on point estimates
   (median Lambda over a small Monte Carlo).
3. **Robustness.** The final non-dominated set is re-evaluated with a large Monte Carlo over
   the physics uncertainties (bath scale, nitrogen T2, NV readout fidelity) and fabrication
   disorder (positional sigma 0.25 and 0.5 nm).

**Objectives:**
- maximise: median Lambda, 10th-percentile Lambda, and temperature;
- minimise: the number of unmeasured hypotheses (the evidence gap), the fabrication complexity
  score, the months to a first demonstration, and the cost (kEUR, order of magnitude).

Complexity, months and cost come from explicit per-item tables below. They are planning
estimates, not measurements.

**Gate errors** (from Stage 2):
- CZ coherent error: interpolated from :func:`alphaqchip.arch.highfid.cz_gate`, noise-free, vs
  spacing and class offset.
- Quasi-static error: 0.40 (2 pi sigma t_CZ)^2, fitted to the noisy simulations at 4 and 5 nm
  (k = 0.39-0.40).
- Lambda = p_th / p_eff with p_th = 1.1 % (Stim calibration). The Stage-3 Stim memories agree
  within about 20 % at the baseline point.
"""

from __future__ import annotations

import functools
import math
from dataclasses import asdict, dataclass, replace
from typing import Any

import numpy as np

from alphaqchip.arch.addressing import P_THRESHOLD, Control, Readout, array_errors
from alphaqchip.arch.designs import (
    DEPTH_NM,
    NV_FLIP_TIME,
    SPECIES,
    SPECIES_CONDITIONS,
    readout_routes,
    round_budget,
    species_at,
)
from alphaqchip.arch.dipolar import J0_HZ_NM3, square
from alphaqchip.arch.highfid import cz_gate, nuclear_rabi
from alphaqchip.arch.hybrid import coupling
from alphaqchip.arch.noise import fit_ou

TEMPS = (5.0, 10.0, 20.0, 77.0, 150.0, 250.0, 300.0)
FAMILIES = ("B islands 2D", "C NV hub", "A uniform array")
CLASS_SOURCES = ("mixed isotopes", "14N m_I 0/+1", "15N +-1/2", "gradient")
CLASS_DELTA = {"mixed isotopes": 11.12e6, "14N m_I 0/+1": 15.86e6, "15N +-1/2": 22.25e6}
ROUTES = ("non-resonant NV DEER", "nuclear QND via NV", "resonant NV")
QUASI_K = 0.40  # quasi-static CZ error = QUASI_K (2 pi sigma t)^2 (fit to Stage 2)

#: per-item planning tables: (complexity points, months, kEUR). Estimates for a small team
#: with access to a pulsed-EPR lab, a cryogenic confocal NV set-up and a chemistry partner.
ITEMS = {
    "deuteration": (1.0, 6, 40),
    "purification (HPLC)": (0.5, 2, 10),
    "15N-labelled synthesis": (1.5, 6, 60),
    "14N m_I preparation": (1.0, 3, 10),
    "nanomagnet gradient": (2.0, 9, 150),
    "hub NV per island": (2.0, 9, 120),
    "NV per ancilla, registered": (3.0, 18, 400),
    "nuclear storage RF": (1.0, 4, 30),
    "strong RF (> 6 mT)": (1.0, 4, 40),
    "frequency tracking": (0.5, 3, 15),
    "cryogenic <= 20 K": (2.0, 3, 250),
    "cryogenic 77-150 K": (1.0, 2, 80),
    "2D code layout": (2.0, 6, 100),
    "aligned molecular film": (1.5, 6, 60),
}
CHEMISTRY = {"deuteration", "purification (HPLC)", "15N-labelled synthesis",
             "aligned molecular film"}


@dataclass(frozen=True)
class Genome:
    family: str
    t_k: float
    species: str
    r_nm: float
    classes: str
    delta_hz: float  # class offset (the gradient's; fixed by the source otherwise)
    route: str
    nv_t2: float
    storage: bool
    b0: float
    b1: float
    tracking: float
    rabi_hz: float = 10e6  # family A only


# ----------------------------------------------------------------------- gate-error tables
@functools.lru_cache(maxsize=1)
def cz_table() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Noise-free CZ infidelity on a (r, Delta) grid (field normal to the plane)."""
    rs = np.array([3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0])
    ds = np.array([11.12e6, 15.86e6, 22.25e6, 30e6, 60e6, 100e6])
    tab = np.zeros((len(rs), len(ds)))
    for i, r in enumerate(rs):
        for j, d in enumerate(ds):
            tab[i, j] = cz_gate(J0_HZ_NM3 / r**3, d, mode="free")["infidelity"]
    return rs, ds, tab


def cz_coherent(r: float, delta: float) -> float:
    rs, ds, tab = cz_table()
    r = float(np.clip(r, rs[0], rs[-1]))
    delta = float(np.clip(delta, ds[0], ds[-1]))
    i = int(np.clip(np.searchsorted(rs, r) - 1, 0, len(rs) - 2))
    j = int(np.clip(np.searchsorted(ds, delta) - 1, 0, len(ds) - 2))
    fr = (r - rs[i]) / (rs[i + 1] - rs[i])
    fd = (delta - ds[j]) / (ds[j + 1] - ds[j])
    lt = np.log(np.maximum(tab, 1e-7))
    v = ((1 - fr) * (1 - fd) * lt[i, j] + fr * (1 - fd) * lt[i + 1, j]
         + (1 - fr) * fd * lt[i, j + 1] + fr * fd * lt[i + 1, j + 1])
    return float(math.exp(v))


#: slow-bath relation b T_Hahn (rad) of the CCE 2H fit (b = 12.6 kHz rms at T_Hahn = 219 us),
#: used where the OU fit is out of range (Hahn T2 above about 2 ms)
SLOW_BATH_B_TH = 2 * math.pi * 12.6e3 * 219e-6


@functools.lru_cache(maxsize=256)
def _sigma(name: str, t: float) -> float:
    """Quasi-static rms (Hz) of the species' bath (OU fit to its Hahn and CPMG-16 T2)."""
    sp = species_at(name, t)
    assert sp is not None
    if sp.t2_hahn > 2e-3:
        return SLOW_BATH_B_TH / sp.t2_hahn / (2 * math.pi)
    e = max(0.05, math.log(sp.t2_dd / sp.t2_hahn) / math.log(16.0))
    return fit_ou(sp.t2_hahn, e).b / (2 * math.pi)


@functools.lru_cache(maxsize=64)
def _enhancement(b0: float) -> float:
    return nuclear_rabi("14N", round(b0, 3), 0.5)["rabi_Hz_per_T"]


# ----------------------------------------------------------------------- hard rules
def hypotheses(g: Genome) -> list[str]:
    h = list(SPECIES_CONDITIONS[g.species])
    # every route reads one molecule through an NV by DEER: not demonstrated (Pinto 2020 is
    # detection at 4.7 K, not single-shot readout)
    h.append("single-shot NV-DEER readout of one molecule (M4)")
    if g.route == "resonant NV":
        h.append("low-strain shallow NV with resonant readout")
    elif g.route == "nuclear QND via NV":
        h.append("molecular 14N T1 long enough for QND readout")
    if g.route != "resonant NV" and g.t_k > 10:
        h.append(f"N@C60 photostable under NV illumination at {g.t_k:.0f} K")
    if g.family != "A uniform array":
        h.append(f"shallow NV T2 >= {g.nv_t2 * 1e6:.3g} us next to molecules")
    if g.classes == "mixed isotopes":
        h += ["15N-labelled derivative (A = 22.25 MHz, declared transfer)",
              "14N molecules prepared in m_I = 0"]
    elif g.classes == "14N m_I 0/+1":
        h.append("14N molecules prepared in a chosen m_I")
    elif g.classes == "15N +-1/2":
        h.append("15N-labelled derivative (A = 22.25 MHz, declared transfer)")
    elif g.classes == "gradient":
        h.append(f"nanomagnet gradient giving {g.delta_hz / 1e6:.0f} MHz between neighbours")
    if g.storage:
        h += ["molecular 14N T2 long enough for storage", "electron-14N swap as modelled"]
    if g.tracking > 1.0:
        h.append("slow-bath frequency tracking")
    if g.family == "B islands 2D":
        h.append("crosstalk isolation of idle molecules in 2D (open design problem)")
    return h


def items(g: Genome) -> list[str]:
    it: list[str] = []
    if "deuterated" in g.species:
        it.append("deuteration")
    if "purified" in g.species:
        it.append("purification (HPLC)")
    if g.classes == "mixed isotopes":
        it += ["15N-labelled synthesis", "14N m_I preparation"]
    elif g.classes == "15N +-1/2":
        it.append("15N-labelled synthesis")
    elif g.classes == "14N m_I 0/+1":
        it.append("14N m_I preparation")
    elif g.classes == "gradient":
        it.append("nanomagnet gradient")
    if g.family == "B islands 2D":
        it += ["NV per ancilla, registered", "2D code layout"]
    elif g.family == "C NV hub":
        it.append("hub NV per island")
    else:
        it.append("2D code layout")
    if g.storage:
        it.append("nuclear storage RF")
        if g.b1 > 6e-3:
            it.append("strong RF (> 6 mT)")
    if g.tracking > 1.0:
        it.append("frequency tracking")
    if g.t_k <= 20:
        it.append("cryogenic <= 20 K")
    elif g.t_k <= 150:
        it.append("cryogenic 77-150 K")
    it.append("aligned molecular film")  # D' along the field needs oriented molecules
    return it


def planning(g: Genome) -> dict[str, float]:
    it = items(g)
    cx = sum(ITEMS[i][0] for i in it)
    chem = sum(ITEMS[i][1] for i in it if i in CHEMISTRY)
    dev = sum(ITEMS[i][1] for i in it if i not in CHEMISTRY)
    return {"complexity": cx, "months": 3 + max(chem, 0.6 * dev),
            "cost_kEUR": sum(ITEMS[i][2] for i in it)}


def _route(g: Genome) -> Any:
    rr = {r.name.split(",")[0]: r for r in readout_routes(g.t_k)}
    key = "resonant NV" if g.route == "resonant NV" else g.route
    return rr.get(key)


def hard_rejections(g: Genome) -> list[str]:
    out: list[str] = []
    sp = species_at(g.species, g.t_k)
    if sp is None:
        return ["species undefined at this temperature"]
    if g.route == "resonant NV" and g.t_k > 10:
        out.append("resonant NV readout needs <= 10 K")
    route = _route(g)
    if route is not None and route.status == "rejected":
        out.append("readout: " + route.note)
    j = J0_HZ_NM3 / g.r_nm**3
    if sp.spin > 0.5 and j > 0.25 * (sp.d_prime_hz or 17.17e6):
        out.append("J > D'/4")
    if g.family == "B islands 2D" and sp.spin == 0.5:
        out.append("island gate model is the S = 3/2 simulation")
    if g.family != "A uniform array" and not g.storage and g.route != "bound":
        # worst-case angle: in 2D every data molecule has several NV neighbours, so the
        # magic-angle null of one NV-molecule pair cannot be relied on
        dist = math.hypot(DEPTH_NM, g.r_nm)
        j_hub = 2.0 * J0_HZ_NM3 / dist**3
        if j_hub > 1.0 / (2 * math.pi * NV_FLIP_TIME):
            out.append("hub-readout back-action without storage")
    if g.storage and route is not None and route.t_meas / sp.t1 > 2 * 0.0055:
        out.append("nuclear storage bounded by T1e")
    return out


# ----------------------------------------------------------------------- evaluation
@dataclass(frozen=True)
class Uncertainty:
    bath_sigma_ln: float = 0.35  # model-derived coherence (CCE structure sensitivity)
    measured_sigma_ln: float = 0.10  # measured values
    t2n_range: tuple[float, float] = (0.01, 1.0)  # s, log-uniform (unmeasured)
    disorder_nm: float = 0.25  # positional sigma (fabrication)
    nv_shot_sigma: float = 0.01  # resonant single-shot error spread


def evaluate(g: Genome, n_mc: int = 64, seed: int = 0, unc: Uncertainty | None = None
             ) -> dict[str, Any]:
    """Lambda distribution of a genome (hard rejections give Lambda = 0)."""
    unc = unc or Uncertainty()
    hard = hard_rejections(g)
    plan = planning(g)
    hyp = hypotheses(g)
    base = {"genome": asdict(g), "hard": hard, "hypotheses": hyp, **plan}
    if hard:
        return {**base, "lambda": np.zeros(n_mc), "median": 0.0, "p10": 0.0, "p90": 0.0,
                "p_gt1": 0.0, "p_gt2": 0.0, "limiting": "hard"}
    sp = species_at(g.species, g.t_k)
    assert sp is not None
    route = _route(g)
    rng = np.random.default_rng(seed)
    lam = np.zeros(n_mc)
    lim_count: dict[str, int] = {}
    measured = g.species in ("C9H8O_measured",) and g.t_k >= 290
    sig_ln = unc.measured_sigma_ln if measured else unc.bath_sigma_ln
    sigma0 = _sigma(g.species, g.t_k) / g.tracking
    arr = None
    if g.family == "A uniform array":
        ctl = Control(rabi_hz=g.rabi_hz, dynamically_protected=True)
        ro = route.readout() if route is not None else Readout("bound", 1e-6, 0, 0)
        arr = array_errors(square(g.r_nm, 13), np.array([0.0, 0.0, 1.0]), sp, ctl, ro)
        if arr.classes_needed > 30 or arr.spectral_span_needed_hz > 1e9:
            return {**base, "hard": [f"{arr.classes_needed} classes / span"],
                    "lambda": np.zeros(n_mc), "median": 0.0, "p10": 0.0, "p90": 0.0,
                    "p_gt1": 0.0, "p_gt2": 0.0, "limiting": "hard"}
    for k in range(n_mc):
        f = math.exp(rng.normal(0.0, sig_ln))
        t2 = min(sp.t2_dd * f, 2 * sp.t1)
        sigma = sigma0 / f
        r = max(2.0, g.r_nm + rng.normal(0.0, unc.disorder_nm))
        j = J0_HZ_NM3 / r**3
        t_cz = 1.0 / (2 * j)
        if g.family == "C NV hub":
            jh = coupling(min(r, 5.0), 1.0)
            t_cz = 1.0 / (2 * jh)
            eps_cz = t_cz / t2 + t_cz / g.nv_t2
            if g.t_k <= 10:
                t_ro, e_ro = 40e-6, 0.068 + rng.normal(0, unc.nv_shot_sigma)
            else:
                t_ro, e_ro = 20e-3, 0.17
            e_init = 0.003 if g.t_k <= 10 else 0.03
            t_gates = 4 * t_cz
            eps_1q = 1e-4
        elif g.family == "A uniform array":
            assert arr is not None
            eps_cz = 2 * arr.t_cz / t2 + 2e-4 + QUASI_K * (2 * math.pi * sigma * arr.t_cz) ** 2
            eps_1q = arr.eps_1q
            t_ro, e_ro, e_init = arr.t_round - 4 * arr.t_cz - 4 * arr.t_1q, arr.eps_meas, \
                arr.eps_init
            t_gates = 4 * arr.t_cz + 4 * arr.t_1q
        else:
            delta = g.delta_hz
            rabi = delta / 10.0
            t_1q = 1.0 / (2 * rabi * 0.495)
            eps_cz = (cz_coherent(r, delta) + QUASI_K * (2 * math.pi * sigma * t_cz) ** 2
                      + t_cz / t2)
            eps_1q = t_1q / t2 / 2 + (sigma / rabi) ** 2 + 1e-4
            t_gates = 4 * t_cz + 4 * t_1q
            assert route is not None
            if g.route == "resonant NV":
                p_map = (1.0 / (2 * coupling(DEPTH_NM, 0.0))) / g.nv_t2
                p_shot = 1 - (1 - (0.068 + rng.normal(0, unc.nv_shot_sigma))) * (1 - p_map)
                m = 1
                while _maj(p_shot, m) > 0.005 and m < 41:
                    m += 2
                e_ro = _maj(p_shot, m)
                t_ro = m * (40e-6 + 1.0 / (2 * coupling(DEPTH_NM, 0.0)) + 1e-6)
            else:
                t_ro, e_ro = route.t_meas, route.eps_meas
            e_init = e_ro
        swap = None
        if g.storage:
            rabi_n = _enhancement(g.b0) * g.b1
            t_swap = 2 * (1.0 / (2 * rabi_n)) + 1.0 / (2 * 1.5e6)
            swap = (t_swap / 2) / t2
            lo, hi = unc.t2n_range
            t2n = min(math.exp(rng.uniform(math.log(lo), math.log(hi))), sp.t1)
            data = t_gates / t2 + 2 * swap + t_ro / t2n + 0.5 * t_ro / sp.t1
            terms = {"CZ": eps_cz, "1q": eps_1q, "readout": e_ro, "init": e_init,
                     "data per round": data / 4}
            lim = max(terms, key=lambda x: terms[x])
            p = terms[lim]
        else:
            rb = round_budget(t2, sp.t1, t_gates, eps_cz, eps_1q, t_ro, e_ro, e_init, None)
            p, lim = rb.p, rb.limiting
        lam[k] = P_THRESHOLD / max(p, 1e-9)
        lim_count[lim] = lim_count.get(lim, 0) + 1
    return {**base, "lambda": lam, "median": float(np.median(lam)),
            "p10": float(np.quantile(lam, 0.1)), "p90": float(np.quantile(lam, 0.9)),
            "p_gt1": float(np.mean(lam > 1)), "p_gt2": float(np.mean(lam > 2)),
            "limiting": max(lim_count, key=lambda x: lim_count[x])}


def _maj(p: float, m: int) -> float:
    k0 = m // 2 + 1
    return sum(math.comb(m, k) * p**k * (1 - p) ** (m - k) for k in range(k0, m + 1))


# ----------------------------------------------------------------------- search
def random_genome(rng: np.random.Generator) -> Genome:
    fam = FAMILIES[rng.integers(len(FAMILIES))]
    cls = CLASS_SOURCES[rng.integers(len(CLASS_SOURCES))]
    delta = CLASS_DELTA.get(cls, float(rng.uniform(20e6, 100e6)))
    route = ROUTES[rng.integers(len(ROUTES))]
    return Genome(
        family=fam, t_k=float(TEMPS[rng.integers(len(TEMPS))]),
        species=SPECIES[rng.integers(len(SPECIES))], r_nm=float(rng.uniform(3.5, 8.0)),
        classes=cls, delta_hz=delta, route=route,
        nv_t2=float(math.exp(rng.uniform(math.log(2.5e-6), math.log(200e-6)))),
        storage=bool(rng.integers(2)), b0=float(rng.uniform(0.05, 0.4)),
        b1=float(math.exp(rng.uniform(math.log(1e-3), math.log(20e-3)))),
        tracking=float(rng.choice([1.0, 2.0, 3.0, 5.0])),
        rabi_hz=float(rng.choice([5e6, 10e6, 20e6])))


def mutate(g: Genome, rng: np.random.Generator, rate: float = 0.2) -> Genome:
    r = random_genome(rng)
    d = asdict(g)
    for key, val in asdict(r).items():
        if rng.random() < rate:
            if key in ("r_nm", "b0") and isinstance(val, float):
                d[key] = float(np.clip(d[key] + rng.normal(0, 0.4 if key == "r_nm" else 0.05),
                                       3.5 if key == "r_nm" else 0.05,
                                       8.0 if key == "r_nm" else 0.4))
            else:
                d[key] = val
    out = Genome(**d)
    if out.classes in CLASS_DELTA:
        out = replace(out, delta_hz=CLASS_DELTA[out.classes])
    return out


def crossover(a: Genome, b: Genome, rng: np.random.Generator) -> Genome:
    da, db = asdict(a), asdict(b)
    child = Genome(**{k: (da[k] if rng.random() < 0.5 else db[k]) for k in da})
    if child.classes in CLASS_DELTA:
        child = replace(child, delta_hz=CLASS_DELTA[child.classes])
    return child


def objectives(e: dict[str, Any]) -> np.ndarray:
    """Vector to MINIMISE: -median, -p10, -T, gap, complexity, months, cost."""
    return np.array([-e["median"], -e["p10"], -e["genome"]["t_k"], len(e["hypotheses"]),
                     e["complexity"], e["months"], e["cost_kEUR"]])


LAMBDA_MIN = 1.0  # feasibility constraint: median Lambda >= 1


def nondominated(objs: np.ndarray, viol: np.ndarray | None = None) -> list[int]:
    """Indices of the non-dominated rows (minimisation). With constraint violations
    ``viol`` (0 = feasible), a feasible row dominates every infeasible one and infeasible rows
    are ranked by their violation (NSGA-II constrained domination)."""
    n = len(objs)
    viol = np.zeros(n) if viol is None else viol
    keep = []
    for i in range(n):
        if viol[i] > 0:
            dom = viol < viol[i]
        else:
            dom = (viol == 0) & np.all(objs <= objs[i], axis=1) & np.any(objs < objs[i], axis=1)
        if not np.any(dom):
            keep.append(i)
    return keep


def crowding(objs: np.ndarray) -> np.ndarray:
    n, m = objs.shape
    cd = np.zeros(n)
    for j in range(m):
        order = np.argsort(objs[:, j])
        span = objs[order[-1], j] - objs[order[0], j] or 1.0
        cd[order[0]] = cd[order[-1]] = np.inf
        for k in range(1, n - 1):
            cd[order[k]] += (objs[order[k + 1], j] - objs[order[k - 1], j]) / span
    return cd


def search(n_coarse: int = 3000, pop: int = 120, gens: int = 30, n_mc: int = 24,
           seed: int = 1) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    coarse = [random_genome(rng) for _ in range(n_coarse)]
    survivors = [g for g in coarse if not hard_rejections(g)]
    reasons: dict[str, int] = {}
    for g in coarse:
        for h in hard_rejections(g):
            key = h.split(":")[0][:50]
            reasons[key] = reasons.get(key, 0) + 1
    # require a non-zero Lambda for the seed population
    evals = {g: evaluate(g, n_mc, seed=0) for g in survivors[: 4 * pop]}
    popl = sorted(evals, key=lambda g: -evals[g]["median"])[:pop]
    for _ in range(gens):
        kids: list[Genome] = []
        while len(kids) < pop:
            a, b = rng.choice(len(popl), 2, replace=False)
            c = mutate(crossover(popl[a], popl[b], rng), rng)
            if not hard_rejections(c):
                kids.append(c)
        for c in kids:
            if c not in evals:
                evals[c] = evaluate(c, n_mc, seed=0)
        allg = list(dict.fromkeys(popl + kids))
        objs = np.array([objectives(evals[g]) for g in allg])
        viol = np.array([max(0.0, LAMBDA_MIN - evals[g]["median"]) for g in allg])
        # rank by repeated (constrained) non-dominated fronts, then crowding
        remaining = list(range(len(allg)))
        nxt: list[int] = []
        while remaining and len(nxt) < pop:
            front = [remaining[i] for i in nondominated(objs[remaining], viol[remaining])]
            if len(nxt) + len(front) <= pop:
                nxt += front
            else:
                cd = crowding(objs[front])
                order = np.argsort(-cd)
                nxt += [front[i] for i in order[: pop - len(nxt)]]
            remaining = [i for i in remaining if i not in front]
        popl = [allg[i] for i in nxt]
    feas = [g for g, e in evals.items() if e["median"] >= LAMBDA_MIN]
    objs = np.array([objectives(evals[g]) for g in feas]) if feas else np.zeros((0, 7))
    front_g: list[Genome] = [feas[i] for i in nondominated(objs)] if feas else []
    return {"coarse": n_coarse, "coarse_survivors": len(survivors), "coarse_rejections": reasons,
            "evaluated": len(evals), "feasible_evaluated": len(feas), "front": front_g}


def best_at_temperature(t_k: float, gens: int = 25, pop: int = 60, n_mc: int = 24,
                        seed: int = 3) -> dict[str, Any]:
    """Single-objective search for the highest median Lambda at a fixed temperature (any
    family, species, route and settings): the ceiling of that temperature track."""
    rng = np.random.default_rng(seed)
    cand: list[Genome] = []
    while len(cand) < 6 * pop:
        g = replace(random_genome(rng), t_k=t_k)
        cand.append(g)
    evals = {g: evaluate(g, n_mc, seed=0) for g in cand}
    popl = sorted(evals, key=lambda g: -evals[g]["median"])[:pop]
    for _ in range(gens):
        kids = []
        for _ in range(pop):
            a, b = rng.choice(len(popl), 2, replace=False)
            kids.append(replace(mutate(crossover(popl[a], popl[b], rng), rng), t_k=t_k))
        for c in kids:
            if c not in evals:
                evals[c] = evaluate(c, n_mc, seed=0)
        # insertion-ordered de-duplication: set() order follows the per-process string
        # hash seed, which made tie-breaking (and the result) irreproducible
        popl = sorted(dict.fromkeys(popl + kids), key=lambda g: -evals[g]["median"])[:pop]
    best = popl[0]
    e = evaluate(best, 400, seed=5)
    viable = sum(1 for v in evals.values() if not v["hard"])
    return {"T_K": t_k, "best": {k: v for k, v in e.items() if k != "lambda"},
            "evaluated": len(evals), "passing_hard_rules": viable}


def robustness(front: list[Genome], n_mc: int = 400) -> list[dict[str, Any]]:
    out = []
    for g in front:
        e1 = evaluate(g, n_mc, seed=5)
        e2 = evaluate(g, n_mc, seed=6, unc=Uncertainty(disorder_nm=0.5))
        row = {k: v for k, v in e1.items() if k != "lambda"}
        row["disorder_0p5nm"] = {"median": e2["median"], "p10": e2["p10"],
                                 "p_gt1": e2["p_gt1"], "p_gt2": e2["p_gt2"]}
        out.append(row)
    return out
