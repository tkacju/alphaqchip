"""Shared design-point models of the architecture program (Stage-1 screen and the discovery
engine).

**Species.** Coherence of N@C60-C9H8O and labelled what-ifs vs temperature. The measured 295 K
rates are split into:
- the proton bath, from CCE on a model solid, temperature independent;
- the remainder, which tracks T1 (1/T1 ~ T^2.2, the measured law).

**Readout routes.** Molecule-to-NV readout by temperature. Each route carries its evidence
status:
- **rejected:** a measured contradiction or a physical impossibility;
- **conditional:** needs the listed unmeasured hypotheses;
- **diagnostic:** an idealised bound.

**Round budget.** The per-location error of a memory round. The data either wait for the
readout at T2_dd, or are stored in the molecular 14N; T2n <= T1e because each electron flip
shifts the nitrogen by A = 15.86 MHz.

**Class sources and storage settings** for islands, from the Stage-2 simulations
(alphaqchip.arch.highfid).
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field

from alphaqchip.arch.addressing import P_THRESHOLD, Readout, Species
from alphaqchip.arch.hybrid import NVReadout, coupling, cycles_for_error, molecule_t1

EPS_READOUT = 0.005
TARGET_P = P_THRESHOLD / 2.0  # Lambda = 2

# ------------------------------------------------------------------------------- species
#: measured 295 K rates (us) and their split: proton bath (CCE, temperature independent) + rest
HAHN_RT, CPMG_RT = 7.63, 38.2
CCE_1H = {"hahn": 16.7, "cpmg": 163.0}
CCE_2H = {"hahn": 219.0, "cpmg": 2141.0}
OTHER_RT = {"hahn": 1.0 / (1.0 / HAHN_RT - 1.0 / CCE_1H["hahn"]),
            "cpmg": 1.0 / (1.0 / CPMG_RT - 1.0 / CCE_1H["cpmg"])}
SPECIES = ("C9H8O_measured", "C9H8O_T1tracking", "C9H8O_deuterated",
           "C9H8O_deuterated_purified", "spin_half_whatif", "spin_half_deuterated_purified")
#: hypotheses each species needs (empty: measured or a measured-law extrapolation)
SPECIES_CONDITIONS = {
    "C9H8O_measured": [],
    "C9H8O_T1tracking": ["T2 tracks T1 literally below 295 K (needs T2(T) data)"],
    "C9H8O_deuterated": ["deuterated derivative made; 2H-bath coherence as CCE predicts"],
    "C9H8O_deuterated_purified": ["deuterated derivative made; 2H-bath coherence as CCE predicts",
                                  "the non-proton dephasing is removable byproducts (M1)"],
    "spin_half_whatif": ["a spin-1/2 molecule with the derivative's coherence exists"],
    "spin_half_deuterated_purified": [
        "a spin-1/2 molecule with the derivative's coherence exists",
        "deuterated derivative made; 2H-bath coherence as CCE predicts",
        "the non-proton dephasing is removable byproducts (M1)"],
}


def species_at(name: str, t: float) -> Species | None:
    """Coherence at temperature t (None where a bracket is undefined). See the module doc."""
    t1 = molecule_t1(t)
    scale = t1 / molecule_t1(295.0)

    def combine(bath: dict[str, float] | None, other: bool) -> tuple[float, float]:
        out = []
        for kind in ("hahn", "cpmg"):
            rate = (1.0 / bath[kind] if bath else 0.0)
            rate += 1.0 / (OTHER_RT[kind] * scale) if other else 0.0
            out.append(min(1e-6 / rate, 2 * t1))
        return out[0], out[1]

    if name == "C9H8O_measured":
        h, d = combine(CCE_1H, True)
    elif name == "C9H8O_T1tracking":
        if t < 20.0:
            return None
        h = min(HAHN_RT * 1e-6 * scale, 2 * t1)
        d = min(CPMG_RT * 1e-6 * scale, 2 * t1)
    elif name == "C9H8O_deuterated":
        h, d = combine(CCE_2H, True)
    elif name == "C9H8O_deuterated_purified":
        h, d = combine(CCE_2H, False)
    elif name == "spin_half_whatif":
        h, d = combine(CCE_1H, True)
        return Species(name, 0.5, h, d, t1, provenance="what-if")
    elif name == "spin_half_deuterated_purified":
        h, d = combine(CCE_2H, False)
        return Species(name, 0.5, h, d, t1, provenance="what-if (E + D)")
    else:
        raise ValueError(name)
    return Species(name, 1.5, h, d, t1, d_prime_hz=17.17e6, provenance="see module doc")


# ------------------------------------------------------------------------------- readout
@dataclass
class Route:
    name: str
    t_meas: float
    eps_meas: float
    eps_init: float
    status: str  # "diagnostic", "conditional", "rejected"
    note: str
    conditions: list[str] = field(default_factory=list)

    def readout(self) -> Readout:
        return Readout(self.name, self.t_meas, self.eps_meas, self.eps_init)


DEPTH_NM = 3.0
NV_T2_SHALLOW = 2.5e-6  # Pinto 2020, 4.7 K, with surface molecules
P_RESONANT = 1.0 - 0.932  # Robledo 2011, 40 us window
T_RESONANT = 40e-6
NV_FLIP_TIME = 8.1e-6  # Robledo 2011: spin-flip time under Ex readout


def majority_error(p: float, m: int) -> float:
    """Error of a majority vote over m independent shots of error p (m odd)."""
    k0 = m // 2 + 1
    return sum(math.comb(m, k) * p**k * (1 - p) ** (m - k) for k in range(k0, m + 1))


def readout_routes(t: float) -> list[Route]:
    j = coupling(DEPTH_NM, 0.0)
    t_map = 1.0 / (2.0 * j)  # DEER conditional phase pi
    t1 = molecule_t1(t)
    routes = [Route("bound (1 us, error-free)", 1e-6, 0.0, 0.0, "diagnostic", "idealised")]
    # non-resonant NV readout, optimistic photon budget
    nv = NVReadout(photons_per_shot=0.3)
    n = cycles_for_error(EPS_READOUT, nv)
    t_read = n * (2 * t_map + nv.t_optical)
    flip = 1.0 - math.exp(-t_read / t1)
    if flip >= EPS_READOUT:
        routes.append(Route("non-resonant NV DEER", t_read, EPS_READOUT, EPS_READOUT, "rejected",
                            f"molecule flips during the {t_read * 1e3:.2g} ms readout "
                            f"(T1 {t1 * 1e3:.2g} ms)"))
    elif t >= 295.0:
        routes.append(Route("non-resonant NV DEER", t_read, EPS_READOUT, EPS_READOUT, "rejected",
                            "N@C60 signal lost at 300 K under the NV laser (Pinto 2020)"))
    elif t > 10.0:
        routes.append(Route("non-resonant NV DEER", t_read, EPS_READOUT, EPS_READOUT,
                            "conditional", "photostability under illumination unmeasured here",
                            [f"N@C60 photostable under NV illumination at {t:.0f} K"]))
    else:
        routes.append(Route("non-resonant NV DEER", t_read, EPS_READOUT, EPS_READOUT,
                            "conditional", "single N@C60 detected at 4.7 K (Pinto 2020); "
                            "single-shot readout not demonstrated",
                            ["single-shot NV-DEER readout of one molecule (M4)"]))
    # nuclear QND: needs nuclear T1 >= t_read / eps
    t_cycle = 2e-6 + 2 * t_map + nv.t_optical + 0.2e-6
    t_q = 5e-6 + n * t_cycle
    need_t1n = t_q / EPS_READOUT
    cond = [f"molecular 14N T1 >= {need_t1n:.2g} s at {t:.0f} K (unmeasured)"]
    if t >= 295.0:
        routes.append(Route("nuclear QND via NV", t_q, EPS_READOUT, EPS_READOUT, "rejected",
                            "needs the NV laser: N@C60 signal lost at 300 K (Pinto 2020)", cond))
    else:
        if t > 10.0:
            cond = [*cond, f"N@C60 photostable under NV illumination at {t:.0f} K"]
        routes.append(Route("nuclear QND via NV", t_q, EPS_READOUT, EPS_READOUT, "conditional",
                            "nuclear-memory readout chain", cond))
    # resonant low-temperature NV readout with majority voting
    if t <= 10.0:
        p_map = t_map / NV_T2_SHALLOW
        p_shot = 1 - (1 - P_RESONANT) * (1 - p_map)
        m = 1
        while majority_error(p_shot, m) > EPS_READOUT and m < 41:
            m += 2
        eps = majority_error(p_shot, m)
        t_r = m * (T_RESONANT + t_map + 1e-6)
        routes.append(Route(f"resonant NV, majority of {m}", t_r, eps, eps,
                            "conditional", f"per shot {p_shot:.3f} (readout 6.8 % + mapping "
                            f"{p_map:.3f}); initialisation by measurement (same error)",
                            ["single-shot NV-DEER readout of one molecule (M4)",
                             "low-strain shallow NV with resonant readout"]))
    return routes


# ------------------------------------------------------------------------------- helpers
def bisect_t2(p_of: Callable[[float], float], target: float = TARGET_P) -> float:
    """Smallest T2 with p_of(T2) <= target (bisection in log T2), inf if none up to 10 s."""
    lo, hi = 1e-7, 10.0
    if p_of(hi) > target:
        return math.inf
    for _ in range(45):
        mid = math.sqrt(lo * hi)
        if p_of(mid) > target:
            lo = mid
        else:
            hi = mid
    return hi


#: storage of the data in the molecular 14N during readout: RF field B1 (T) at B0 = 0.15 T
#: (ENDOR enhancement about 18; away from the NV ground-state anticrossing at 0.102 T); the
#: swap error follows from alphaqchip.arch.highfid.swap_budget and the species' T2_dd. None:
#: no storage.
STORAGE_B1 = (None, 2e-3, 6e-3)
SWAP_B0 = 0.15
#: spectral class sources for an island (Stage 2, alphaqchip.arch.highfid):
#: slow-bath frequency tracking between rounds (Bayesian estimation; needs tau_c >> round):
#: the quasi-static rms seen by the free-evolution CZ is divided by this factor.
TRACKING = {"none": 1.0, "3x tracking": 3.0}
CLASS_SOURCES = {
    "mixed isotopes": {"delta_hz": 11.12e6, "rabi_hz": 1.11e6, "conditions": [
        "15N-labelled N@C60-C9H8O made (A(15N) = 22.25 MHz, declared isotope transfer)",
        "14N molecules prepared in m_I = 0"]},
    "nanomagnet gradient": {"delta_hz": 30e6, "rabi_hz": 3.0e6, "conditions": [
        "nanomagnet gradient giving >= 30 MHz between neighbours (about 0.2 mT/nm at 5 nm)"]},
}


@dataclass
class RoundBudget:
    """Per-location error p (surface-code convention: data error per round / 4) and the term
    that limits it."""

    p: float
    limiting: str
    t_round: float
    t2n_needed: float | None  # nuclear T2 needed for Lambda = 2 (storage designs)


def round_budget(t2_dd: float, t1e: float, t_gates: float, eps_cz: float, eps_1q: float,
                 t_ro: float, eps_meas: float, eps_init: float, swap: float | None
                 ) -> RoundBudget:
    """Data error per round: gate-time idling at T2_dd plus the readout wait, either at T2_dd
    (no storage) or in the 14N (two swaps + t_ro / T2n). Nuclear coherence cannot outlive the
    electron's T1 (one electron flip shifts the 14N by A = 15.86 MHz), so T2n <= T1e: the best
    case is used for p, and the T2n needed for Lambda = 2 is reported."""
    if swap is None:
        data = (t_gates + t_ro) / t2_dd
        t2n_needed = None
    else:
        data = t_gates / t2_dd + 2 * swap + t_ro / t1e
        room = 4 * TARGET_P - t_gates / t2_dd - 2 * swap
        t2n_needed = t_ro / room if room > 0 else math.inf
    terms = {"CZ": eps_cz, "1q": eps_1q, "readout": eps_meas, "init": eps_init,
             "data idle/storage per round": data / 4.0}
    lim = max(terms, key=lambda k: terms[k])
    return RoundBudget(terms[lim], lim, t_gates + t_ro, t2n_needed)
