"""Device-level screens of strict N@C60 designs.

**Why.** The strict bound (:mod:`alphaqchip.strict.evaluate`) treats every spin as a two-level
qubit whose gates fail only by decoherence, and counts every spin flip as a spin-1/2 flip. The
deep simulation of the best strict candidate (2026-10-11, ``scripts/deep_simulation_r4.py``)
found what that abstraction leaves out. These four screens check it for every design, from the
design's own data and its bound evaluation.

**The screens:**
1. **Level structure.** An S > 1/2 spin holds a qubit only if its other Delta m = 1 lines lie
   far from the qubit line. The pipeline's own pulse is simulated with every level, from the
   measured static splitting. A 15N whose unknown state moves the electron line becomes a
   requirement.
2. **Spectral crowding.** Always-on couplings to spins in random code states spread every
   pulsed spin's line: the lattice, plus the partner during swaps. The pipeline's pulse is
   simulated over that spread. The value is the two-level limit; the error with every level as
   well is reported too.
3. **Frequency plan.** The coupler spins' frequency pattern: the hyperfine pair, or a linear
   field gradient in its best direction. Pairs that frequency-selective echoes cannot separate
   keep their ZZ coupling, and every pair exchanges by flip-flop.
4. **Device QEC.** The idle error is recomputed with each spin's own flip statistics:
   - jumps by |Delta m|;
   - leakage, removed by an ideal reduction step and counted depolarising.

   Its threshold scale comes from the same calibration as the bound. Optionally, Lambda at the
   design's own noise is computed with correlated flips (:mod:`alphaqchip.qec.correlated`).

**Statuses.** Each screen is:
- **pass:** within the error budget;
- **fail:** outside it, on measured data;
- **requirement:** passes only if an unmeasured quantity reaches a stated value.

**Budget.** The budget is the design's own requirement when its bound reaches threshold: every
unknown error must reach it, so every device error must too. Otherwise it is
:attr:`ScreenSettings.default_budget`.

**Choices within the data.** Where the data allow a range (the S = 3/2 relaxation bracket, the
encoding), the screens take the most favourable choice, as the bound does.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from alphaqchip.core.models import Candidate
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.evaluation.settings import ToyPhysicsSettings
from alphaqchip.spin import device_sim as ds
from alphaqchip.spin import flip_statistics as fs
from alphaqchip.spin.hamiltonian import MU_B_OVER_H
from alphaqchip.strict.nc60 import Combination, Library, partner_distance_nm

if TYPE_CHECKING:
    from alphaqchip.strict.evaluate import StrictResult

Status = Literal["pass", "fail", "requirement", "not applicable"]
GATES: dict[str, float] = {"X": math.pi, "X/2": math.pi / 2}
SCREENS = ("level structure", "spectral crowding", "frequency plan", "device QEC")
_ORDER = {"fail": 3, "requirement": 2, "pass": 1, "not applicable": 0}


@dataclass(frozen=True)
class ScreenSettings:
    default_budget: float = 1e-3  # when the design has no requirement of its own
    families: tuple[str, ...] = ("square", "gaussian", "corpse")
    #: "full" adds the requirement scans (Rabi frequency, static splitting); "fast" does not
    detail: Literal["fast", "full"] = "full"
    rabi_factors: tuple[float, ...] = (2.0, 4.0, 8.0, 16.0, 32.0, 64.0)
    zfs_grid_hz: tuple[float, ...] = (3e6, 10e6, 30e6, 100e6, 300e6, 1e9, 3e9)
    shells: int = 6
    patch_distance: int = 25  # a gradient's field range is checked across this patch
    gradient_angles: int = 177  # directions scanned between the lattice axes
    qec: Literal["never", "candidates", "always"] = "candidates"
    qec_correlated: bool = False
    workers: int = 1


@dataclass(frozen=True)
class ScreenResult:
    name: str
    status: Status
    value: float | None  # the screened quantity
    limit: float | None  # its pass limit (value <= limit, or >= for 'device QEC')
    unit: str
    summary: str
    requirement: str | None = None
    details: dict[str, Any] = field(default_factory=dict)

    @property
    def violation(self) -> float:
        """Graded violation of a failed screen (0 otherwise): decades beyond the limit."""
        if self.status != "fail" or self.value is None or self.limit is None:
            return 0.0 if self.status != "fail" else 1.0
        if self.name == "device QEC":  # a scale that must reach the limit from below
            return 1.0 + max(0.0, math.log10(self.limit / max(self.value, 1e-12)))
        return 1.0 + max(0.0, math.log10(max(self.value, 1e-300) / self.limit))

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "status": self.status,
            "value": self.value,
            "limit": self.limit,
            "unit": self.unit,
            "summary": self.summary,
            "requirement": self.requirement,
            "details": self.details,
        }


@dataclass(frozen=True)
class DeviceScreenReport:
    budget: float
    budget_source: str
    results: tuple[ScreenResult, ...]
    device_channels: dict[str, Any] = field(default_factory=dict)

    def get(self, name: str) -> ScreenResult | None:
        return next((r for r in self.results if r.name == name), None)

    @property
    def failed(self) -> tuple[ScreenResult, ...]:
        return tuple(r for r in self.results if r.status == "fail")

    @property
    def requirements(self) -> tuple[ScreenResult, ...]:
        return tuple(r for r in self.results if r.status == "requirement")

    @property
    def passed(self) -> bool:
        return not self.failed

    @property
    def violation(self) -> float:
        return sum(r.violation for r in self.results)

    @property
    def verdict(self) -> str:
        if self.failed:
            return "fails the device screens: " + "; ".join(
                f"{r.name} ({r.summary})" for r in self.failed
            )
        if self.requirements:
            return "passes the device screens if: " + "; ".join(
                r.requirement or r.summary for r in self.requirements
            )
        return "passes the device screens"

    def to_dict(self) -> dict[str, Any]:
        return {
            "verdict": self.verdict,
            "passed": self.passed,
            "violation": self.violation,
            "budget": self.budget,
            "budget_source": self.budget_source,
            "results": [r.to_dict() for r in self.results],
            "device_channels": self.device_channels,
        }


# ------------------------------------------------------------- gate errors
OffsetKey = tuple[Any, ...]


def _offsets(key: OffsetKey) -> tuple[np.ndarray, np.ndarray] | None:
    """Offset distributions by key: ('none',), ('lattice', J_nn, shells),
    ('pair', J) or ('lattice+pair', J_nn, shells, J)."""
    kind = key[0]
    if kind == "none":
        return None
    pair = None
    if kind in ("pair", "lattice+pair"):
        j = key[-1]
        pair = (np.array([-j / 2.0, j / 2.0]), np.array([0.5, 0.5]))
    if kind == "pair":
        return pair
    lattice = ds.lattice_offsets(key[1], key[2])
    if kind == "lattice":
        return lattice
    assert pair is not None
    return ds.combine_offsets(lattice, pair)


def _r(x: float) -> float:
    return float(f"{x:.4g}")


@lru_cache(maxsize=8192)
def _gate(
    spin: float,
    enc: tuple[float, float],
    theta: float,
    family: str,
    rabi: float,
    zfs: float,
    key: OffsetKey,
) -> ds.OffsetGateError:
    return ds.gate_error_over_offsets(
        spin,
        enc,
        theta,
        family,
        rabi,
        _offsets(key),
        zfs_hz=zfs,
        optimise_carrier=spin > 0.5 and zfs > 0,
    )


def _encodings(spin: float) -> tuple[tuple[float, float], ...]:
    if spin == 1.5:
        return (ds.INNER, ds.OUTER)
    if spin == 1.0:
        return (ds.PARTNER_S1,)
    return ((0.5, -0.5),)


def _best(
    spin: float,
    rabi: float,
    zfs: float,
    key: OffsetKey,
    families: Sequence[str],
    *,
    isolated: bool = False,
) -> tuple[float, dict[str, Any]]:
    """Error of the gate set (X and X/2) on the best encoding: per gate the best pulse family,
    the gate set limited by its worse gate."""
    best: tuple[float, dict[str, Any]] = (math.inf, {})
    for enc in _encodings(spin):
        per_gate: dict[str, Any] = {}
        for name, theta in GATES.items():
            options = {
                fam: _gate(spin, enc, theta, fam, _r(rabi), _r(zfs), key) for fam in families
            }
            fam, res = min(
                options.items(), key=lambda kv: kv[1].isolated if isolated else kv[1].mean
            )
            err = res.isolated if isolated else res.mean
            per_gate[name] = {"error": err, "pulse": fam, "duration_ns": res.duration * 1e9}
        worst = max(v["error"] for v in per_gate.values())
        if worst < best[0]:
            label = {ds.INNER: "inner", ds.OUTER: "outer", ds.PARTNER_S1: "{0, -1}"}.get(
                enc, "two-level"
            )
            best = (worst, {"encoding": label, "gates": per_gate})
    return best


def _first_passing(
    grid: Sequence[float], error_of: Callable[[float], float], budget: float
) -> float | None:
    """Smallest value on ``grid`` (increasing) whose error is within ``budget``, interpolated
    in log-log with the grid point before it; None if none passes."""
    prev: tuple[float, float] | None = None
    for x in grid:
        e = error_of(x)
        if e <= budget:
            if prev is None or prev[1] <= 0 or e <= 0:
                return x
            x0, e0 = prev
            t = (math.log(budget) - math.log(e0)) / (math.log(e) - math.log(e0))
            return math.exp(math.log(x0) + t * (math.log(x) - math.log(x0)))
        prev = (x, e)
    return None


@lru_cache(maxsize=1024)
def _selective_detuning(rabi: float, budget: float) -> float:
    """Smallest detuning (Hz) at which a frequency-selective (Gaussian) pi pulse at ``rabi``
    leaves the other spin within ``budget`` (bisection in log detuning)."""
    lo, hi = 0.0, rabi
    while ds.off_resonant_error(math.pi, "gaussian", rabi, hi) > budget:
        lo, hi = hi, hi * 2.0
        if hi > 1e12:
            return math.inf
    for _ in range(30):
        mid = math.sqrt(max(lo, rabi * 1e-3) * hi)
        if ds.off_resonant_error(math.pi, "gaussian", rabi, mid) > budget:
            lo = mid
        else:
            hi = mid
        if hi / max(lo, 1.0) < 1.02:
            break
    return hi


# --------------------------------------------------------------- the design
def _value(evaluation: CandidateEvaluation, key: str) -> float | None:
    est = evaluation.outputs.get(key)
    if est is None:
        return None
    v = float(np.asarray(est.value).ravel()[0])
    return v if math.isfinite(v) else None


@dataclass(frozen=True)
class _Design:
    """What the screens read from a combination, its library and its bound evaluation."""

    combo: Combination
    lib: Library
    evaluation: CandidateEvaluation
    candidate: Candidate

    @property
    def field(self) -> float:
        return self.combo.field_T

    @property
    def mol_spin(self) -> float:
        return self.lib.molecule.electron.spin

    @property
    def partner_spin(self) -> float | None:
        if self.combo.partner is None:
            return None
        return self.lib.partners[self.combo.partner].spin

    def value(self, key: str) -> float | None:
        return _value(self.evaluation, key)

    @property
    def j_link(self) -> float | None:
        v = self.value("coupling.link.strength")
        return None if v is None else abs(v)

    @property
    def j_ee(self) -> float | None:
        """Molecule-molecule coupling of neighbouring cells (always on)."""
        if self.combo.design in ("molecule", "mol_proc"):
            return self.j_link
        v = self.value("coupling.nb_ee.strength")
        return None if v is None else abs(v)

    @property
    def j_pe(self) -> float | None:
        v = self.value("coupling.pe.strength")
        return None if v is None else abs(v)

    @property
    def r_pe(self) -> float | None:
        if self.combo.design not in ("mol_proc", "partner_proc"):
            return None
        return partner_distance_nm(self.combo, self.lib)

    @property
    def t_round(self) -> float | None:
        return self.value("noise.t_round")

    @property
    def molecule_rabi(self) -> float:
        return self.lib.molecule.electron_rabi.magnitude("Hz")

    @property
    def partner_rabi(self) -> float | None:
        if self.combo.partner is None:
            return None
        r = self.lib.partners[self.combo.partner].drive_rabi
        return None if r is None else r.magnitude("Hz")

    @property
    def hyperfine(self) -> float:
        return self.lib.molecule.hyperfine.magnitude("Hz")

    def molecule_zfs(self) -> tuple[float | None, str]:
        """Effective axial splitting D' of the molecule's lines (half their separation): the
        measured static splitting, at least the second-order hyperfine separation A^2/2nu."""
        e = self.lib.molecule.electron
        nu = e.g_iso.value * MU_B_OVER_H * self.field
        second = self.hyperfine**2 / (2.0 * nu)
        if e.static_zfs is None:
            return None, "static splitting not measured"
        d = abs(e.static_zfs.magnitude("Hz"))
        sep = max(2.0 * d, second)
        why = (
            f"measured static splitting {d / 1e6:.3g} MHz"
            if 2.0 * d >= second
            else f"lines degenerate up to the second-order hyperfine shift ({second / 1e3:.3g} kHz)"
        )
        return sep / 2.0, why

    def partner_zfs(self) -> float | None:
        if self.combo.partner is None:
            return None
        d = self.lib.partners[self.combo.partner].zfs_D
        return None if d is None else abs(d.magnitude("Hz"))

    @property
    def coupler(self) -> str:
        return "e" if self.combo.design in ("molecule", "mol_proc") else "p"

    @property
    def pulses_molecule(self) -> bool:
        return self.combo.design != "partner"

    @property
    def pulses_partner(self) -> bool:
        return self.combo.partner is not None and self.combo.design != "molecule"

    @property
    def has_swap(self) -> bool:
        return any(op.name == "swap_pe" for op in self.candidate.operations)


def _budget(result: StrictResult | None, settings: ScreenSettings) -> tuple[float, str]:
    if (
        result is not None
        and result.bound is not None
        and result.bound >= 1.0
        and result.requirement is not None
        and math.isfinite(result.requirement)
        and result.requirement > 0
    ):
        return result.requirement, "the design's requirement (every unknown error must reach it)"
    return settings.default_budget, "default budget (the bound does not set one)"


# --------------------------------------------------------- 1 level structure
def _isolated_zfs_scan(d: _Design, settings: ScreenSettings) -> Callable[[float], float]:
    def error(zfs: float) -> float:
        return _best(d.mol_spin, d.molecule_rabi, zfs, ("none",), settings.families, isolated=True)[
            0
        ]

    return error


def screen_level_structure(d: _Design, budget: float, settings: ScreenSettings) -> ScreenResult:
    name = SCREENS[0]
    parts: dict[str, Any] = {}
    statuses: list[Status] = []
    values: list[float] = []
    reqs: list[str] = []
    if d.pulses_molecule and d.mol_spin > 0.5:
        zfs, why = d.molecule_zfs()
        if zfs is None:
            statuses.append("requirement")
            reqs.append("a static splitting of the N@C60 lines (not measured)")
            parts["molecule"] = {"spin": d.mol_spin, "splitting": why}
        else:
            err, info = _best(
                d.mol_spin, d.molecule_rabi, zfs, ("none",), settings.families, isolated=True
            )
            values.append(err)
            ok = err <= budget
            statuses.append("pass" if ok else "fail")
            parts["molecule"] = {
                "spin": d.mol_spin,
                "splitting": why,
                "rabi_MHz": d.molecule_rabi / 1e6,
                "error": err,
                **info,
            }
            if not ok and settings.detail == "full":
                need = _first_passing(settings.zfs_grid_hz, _isolated_zfs_scan(d, settings), budget)
                parts["molecule"]["splitting_needed_MHz"] = None if need is None else need / 1e6
                reqs.append(
                    f"a static splitting D' >= {need / 1e6:.3g} MHz of the N@C60 lines ({why})"
                    if need is not None
                    else "a static splitting of the N@C60 lines beyond the scanned range"
                )
        if d.combo.data == "electron":  # the electron's line moves with the 15N state
            pol = _best(0.5, d.molecule_rabi, 0.0, ("pair", _r(d.hyperfine)), settings.families)
            parts["15N"] = {
                "hyperfine_MHz": d.hyperfine / 1e6,
                "gate_error_if_unpolarised": pol[0],
            }
            if pol[0] > budget:
                statuses.append("requirement")
                reqs.append(
                    "every 15N polarised and known (wrong state <= budget): no measured route"
                )
    if d.pulses_partner and (d.partner_spin or 0.5) > 0.5:
        zfs = d.partner_zfs()
        rabi = d.partner_rabi
        assert d.partner_spin is not None
        if zfs is None:
            statuses.append("requirement")
            reqs.append("the partner's zero-field splitting (not measured)")
        elif rabi is None:
            statuses.append("requirement")
            reqs.append(
                f"partner pulses selective against its other line {2 * zfs / 1e9:.3g} GHz away "
                "(partner drive not measured)"
            )
            parts["partner"] = {"spin": d.partner_spin, "line_separation_GHz": 2 * zfs / 1e9}
        else:
            err, info = _best(
                d.partner_spin, rabi, zfs, ("none",), settings.families, isolated=True
            )
            values.append(err)
            statuses.append("pass" if err <= budget else "fail")
            parts["partner"] = {
                "spin": d.partner_spin,
                "rabi_MHz": rabi / 1e6,
                "error": err,
                **info,
            }
    if not statuses:
        return ScreenResult(name, "not applicable", None, budget, "", "only spin-1/2 qubits pulsed")
    status = max(statuses, key=lambda s: _ORDER[s])
    value = max(values) if values else None
    summary = (
        f"gate-set error {value:.2g} > budget {budget:.2g}"
        if status == "fail" and value is not None
        else (
            f"gate-set error {value:.2g} <= budget {budget:.2g}"
            if value is not None
            else "no measured value to simulate"
        )
    )
    return ScreenResult(
        name, status, value, budget, "per gate", summary, "; ".join(reqs) or None, parts
    )


# -------------------------------------------------------- 2 spectral crowding
def _contexts(
    d: _Design, settings: ScreenSettings
) -> list[tuple[str, str, OffsetKey, float | None]]:
    """(spin label, context, offsets key, Rabi frequency) of every pulsed spin's gates."""
    out: list[tuple[str, str, OffsetKey, float | None]] = []
    j_ee, j_pe = d.j_ee, d.j_pe
    if d.pulses_molecule and j_ee is not None:
        out.append(
            ("molecule", "round gates", ("lattice", _r(j_ee), settings.shells), d.molecule_rabi)
        )
        if d.has_swap and j_pe is not None:
            out.append(
                (
                    "molecule",
                    "swap pulses (partner state random)",
                    ("lattice+pair", _r(j_ee), settings.shells, _r(j_pe)),
                    d.molecule_rabi,
                )
            )
    if d.pulses_partner and j_pe is not None:
        if d.combo.design == "partner":
            key: OffsetKey = ("lattice", _r(d.j_link or 0.0), settings.shells)
        elif d.combo.design == "partner_proc" and d.j_link:
            key = ("lattice+pair", _r(d.j_link), settings.shells, _r(j_pe))
        else:
            key = ("pair", _r(j_pe))
        out.append(("partner", "partner pulses (molecule state random)", key, d.partner_rabi))
    return out


def _rabi_scan(rabi: float, key: OffsetKey, settings: ScreenSettings) -> Callable[[float], float]:
    def error(factor: float) -> float:
        return _best(0.5, factor * rabi, 0.0, key, settings.families)[0]

    return error


def _zfs_scan(
    spin: float, rabi: float, key: OffsetKey, settings: ScreenSettings
) -> Callable[[float], float]:
    def error(zfs: float) -> float:
        return _best(spin, rabi, zfs, key, settings.families)[0]

    return error


def screen_crowding(d: _Design, budget: float, settings: ScreenSettings) -> ScreenResult:
    name = SCREENS[1]
    contexts = _contexts(d, settings)
    if not contexts:
        return ScreenResult(name, "not applicable", None, budget, "", "no coupled pulsed spin")
    rows = []
    statuses: list[Status] = []
    values: list[float] = []
    reqs: list[str] = []
    for spin_label, context, key, rabi in contexts:
        offs = _offsets(key)
        assert offs is not None
        grid, prob = offs
        spread = math.sqrt(float(np.sum(prob * grid**2)))
        row: dict[str, Any] = {
            "spin": spin_label,
            "context": context,
            "spread_std_MHz": spread / 1e6,
            "spread_max_MHz": float(np.max(np.abs(grid[prob > 1e-12]))) / 1e6,
        }
        if rabi is None:
            statuses.append("requirement")
            row["rabi"] = "not measured"
            reqs.append(f"{spin_label} drive robust to a {spread / 1e6:.3g} MHz (std) line spread")
            rows.append(row)
            continue
        two, info = _best(0.5, rabi, 0.0, key, settings.families)
        row.update({"rabi_MHz": rabi / 1e6, "error": two, **info})
        spin = d.mol_spin if spin_label == "molecule" else (d.partner_spin or 0.5)
        zfs = (d.molecule_zfs()[0] if spin_label == "molecule" else d.partner_zfs()) or 0.0
        if spin > 0.5 and zfs > 0 and settings.detail == "full":
            row["error_with_level_structure"] = _best(spin, rabi, zfs, key, settings.families)[0]
        values.append(two)
        ok = two <= budget
        statuses.append("pass" if ok else "fail")
        if not ok and settings.detail == "full":
            factor = _first_passing(settings.rabi_factors, _rabi_scan(rabi, key, settings), budget)
            need = None if factor is None else factor * rabi
            row["rabi_needed_MHz"] = None if need is None else need / 1e6
            if need is not None and spin > 0.5:
                z_need = _first_passing(
                    settings.zfs_grid_hz, _zfs_scan(spin, _r(need), key, settings), budget
                )
                row["splitting_needed_at_that_rabi_MHz"] = None if z_need is None else z_need / 1e6
            reqs.append(
                f"{spin_label} {context}: Rabi frequency >= {need / 1e6:.3g} MHz"
                if need is not None
                else f"{spin_label} {context}: Rabi frequency beyond the scanned range"
            )
        rows.append(row)
    status = max(statuses, key=lambda s: _ORDER[s])
    value = max(values) if values else None
    summary = (
        f"gate-set error {value:.2g} {'>' if status == 'fail' else '<='} budget {budget:.2g} "
        "over the neighbours' line spread"
        if value is not None
        else "pulse not measured"
    )
    return ScreenResult(
        name,
        status,
        value,
        budget,
        "per gate",
        summary,
        "; ".join(reqs) or None,
        {"contexts": rows},
    )


# ---------------------------------------------------------- 3 frequency plan
def _pair_errors(
    j_nn: float,
    detuning_of: Callable[[int, int], float],
    t_round: float,
    m2: float,
    selective: float,
    shells: int,
) -> tuple[float, float, list[dict[str, Any]]]:
    """Per-round (ZZ, flip-flop) error of one spin from every pair within ``shells``."""
    zz = ff = 0.0
    worst: list[dict[str, Any]] = []
    for m in range(-shells, shells + 1):
        for n in range(-shells, shells + 1):
            if m == 0 and n == 0:
                continue
            r2 = m * m + n * n
            j = j_nn / r2**1.5
            delta = abs(detuning_of(m, n))
            e_zz = 0.0
            if delta < selective:  # no frequency-selective echo separates the pair
                phi = 2.0 * math.pi * j * t_round
                e_zz = 0.8 * math.sin(phi / 4.0) ** 2
            g = j * m2 / 4.0
            omega = math.sqrt(delta**2 + 4.0 * g * g)
            e_ff = (4.0 * g * g / omega**2) * math.sin(math.pi * omega * t_round) ** 2
            zz += e_zz
            ff += e_ff
            if e_zz + e_ff > 1e-6 and m >= 0:
                worst.append(
                    {
                        "pair": [m, n],
                        "J_MHz": j / 1e6,
                        "detuning_MHz": delta / 1e6,
                        "zz": e_zz,
                        "flip_flop": e_ff,
                    }
                )
    worst.sort(key=lambda w: -(w["zz"] + w["flip_flop"]))
    return zz, ff, worst[:4]


def screen_frequency_plan(d: _Design, budget: float, settings: ScreenSettings) -> ScreenResult:
    name = SCREENS[2]
    j = d.j_link
    t = d.t_round
    if j is None or t is None:
        return ScreenResult(name, "not applicable", None, budget, "", "no coupler lattice")
    coupler_spin = d.mol_spin if d.coupler == "e" else (d.partner_spin or 0.5)
    m2 = {0.5: 1.0, 1.0: 2.0, 1.5: 3.0}.get(coupler_spin, 1.0)  # best encoding's |<m+1|S+|m>|^2
    rabi = d.molecule_rabi if d.coupler == "e" else d.partner_rabi
    selective = 0.0 if rabi is None else _selective_detuning(_r(rabi), _r(budget))
    details: dict[str, Any] = {
        "coupler": "molecule" if d.coupler == "e" else "partner",
        "J_nn_MHz": j / 1e6,
        "selective_echo_needs_MHz": selective / 1e6 if math.isfinite(selective) else None,
        "pattern": d.combo.coupler_detuning,
    }
    if d.combo.coupler_detuning == "hyperfine":
        src = d.lib.molecule if d.coupler == "e" else d.lib.partners[d.combo.partner or ""]
        det = None if src.coupler_detuning is None else src.coupler_detuning.magnitude("Hz")
        if det is None:
            return ScreenResult(name, "not applicable", None, budget, "", "no hyperfine detuning")

        def checkerboard(m: int, n: int, det: float = det) -> float:
            return det if (m + n) % 2 else 0.0  # two frequencies on a checkerboard

        zz, ff, worst = _pair_errors(j, checkerboard, t, m2, selective, settings.shells)
        details.update(
            {
                "zz": zz,
                "flip_flop": ff,
                "dominant_pairs": worst,
                "frequencies": 2,
                "detuning_MHz": det / 1e6,
            }
        )
        value, feasible, note = zz + ff, True, "two frequencies (15N states) on a checkerboard"
    else:
        gamma = (
            d.lib.molecule.electron.g_iso.value
            if d.coupler == "e"
            else (d.lib.partners[d.combo.partner or ""].g_iso.value)  # type: ignore[union-attr]
        ) * MU_B_OVER_H
        best: tuple[float, dict[str, Any]] | None = None
        for alpha in np.linspace(math.radians(1.0), math.radians(44.9), settings.gradient_angles):
            c, s = math.cos(alpha), math.sin(alpha)
            per_cell = d.combo.selectivity * j / min(c, s)  # Hz per cell along the gradient

            def linear(m: int, n: int, c: float = c, s: float = s, g: float = per_cell) -> float:
                return g * (m * c + n * s)

            zz, ff, worst = _pair_errors(j, linear, t, m2, selective, settings.shells)
            span_cells = 2 * (settings.patch_distance - 1) * max(c, s)
            field_range = per_cell * span_cells / gamma  # T
            gradient = per_cell / gamma / (d.combo.pitch_nm * 1e-9) * 1e-6  # mT/nm
            cand = (
                zz + ff,
                {
                    "angle_deg": math.degrees(alpha),
                    "zz": zz,
                    "flip_flop": ff,
                    "gradient_mT_per_nm": gradient,
                    "field_range_T": field_range,
                    "dominant_pairs": worst,
                },
            )
            if field_range < d.field and (best is None or cand[0] < best[0]):
                best = cand
        if best is None:
            return ScreenResult(
                name,
                "fail",
                None,
                budget,
                "per round",
                "no gradient direction keeps the field range below the operating field",
                "a frequency pattern other than a linear gradient (or dipolar decoupling)",
                details,
            )
        value = best[0]
        details.update(best[1])
        feasible = True
        note = (
            f"linear gradient at {best[1]['angle_deg']:.1f} deg, "
            f"{best[1]['gradient_mT_per_nm']:.3g} mT/nm, field range "
            f"{best[1]['field_range_T'] * 1e3:.3g} mT across a d = {settings.patch_distance} patch"
        )
    ok = feasible and value <= budget
    status: Status = "pass" if ok else "fail"
    if rabi is None and ok:
        status = "requirement"
    summary = (
        f"{note}: {value:.2g} per molecule per round "
        f"{'<=' if ok else '>'} budget {budget:.2g} (unrefocusable ZZ + flip-flop)"
    )
    req = (
        None
        if ok
        else (
            "a 2D frequency plan with no pair inside the coupling range that selective echoes "
            "cannot separate (more frequencies than a hyperfine pair or a linear gradient give), "
            "or dipolar decoupling"
        )
    )
    return ScreenResult(name, status, value, budget, "per round", summary, req, details)


# -------------------------------------------------------------- 4 device QEC
def _molecule_options(d: _Design, t: float, t1: float) -> list[fs.FlipStats]:
    rel = d.lib.molecule.electron.relaxation
    if d.mol_spin != 1.5 or rel is None:
        return []
    r_i, r_o = rel.inner_T2_over_T1.value, rel.outer_over_inner_T2.value
    base = ds.NC60Relaxation(t1, 0.0, r_i, r_o)
    out = []
    for f1 in sorted({0.0, base.max_rank1}):
        relax = ds.NC60Relaxation(t1, f1, r_i, r_o)
        for enc in (ds.INNER, ds.OUTER):
            out.append(fs.multiplet(t, relax, enc))
    return out


def _partner_stats(d: _Design, t: float) -> fs.FlipStats | None:
    if d.combo.partner is None or d.combo.design not in ("mol_proc", "partner_proc"):
        return None
    t1 = d.value("comp.p.T1")
    if t1 is None:
        return None
    if d.partner_spin == 1.0:
        return fs.spin_one(t, t1, d.value("comp.p.T2_eff") or 2 * t1, pumped=True)
    return fs.spin_half(t, t1, d.value("comp.p.T2_eff") or 2 * t1)


def device_idle(d: _Design) -> dict[str, Any] | None:
    """Idle error per round of the data spin with each spin's own flip statistics (the most
    favourable option the data allow), or None when the design's data spin is not covered."""
    t, t1 = d.t_round, d.value("comp.e.T1")
    if t is None:
        return None
    partner = _partner_stats(d, t)
    data = d.candidate.cell.data_component
    if data == "e" and t1 is not None:
        options = _molecule_options(d, t, t1) or [
            fs.spin_half(t, t1, d.value("comp.e.T2_eff") or 2 * t1)
        ]
        best: dict[str, Any] | None = None
        for own in options:
            nb = fs.lattice_dephasing(own, d.j_ee or 0.0, t)
            own_p = others = 0.0
            if partner is not None and d.j_pe is not None and d.r_pe is not None:
                own_p, others = fs.cross_dephasing(partner, d.j_pe, d.r_pe, d.combo.pitch_nm, t)
            total, split = fs.idle_channel(own, [own_p, nb, others])
            row = {
                "own": own,
                "neighbour_flips": nb,
                "own_partner": own_p,
                "partner_flips": others,
                "idle": total,
                "split": split,
            }
            if best is None or total < best["idle"]:
                best = row
        return best
    if data == "n" and t1 is not None:
        options = _molecule_options(d, t, t1) or [fs.spin_half(t, t1, 2 * t1)]
        x = math.pi * d.hyperfine * t
        best = None
        for own in options:  # every electron jump moves the nuclear line by A |Delta m|
            z = sum(q * fs.kick_error(x, k) for k, _, q in own.categories)
            if best is None or z < best["idle"]:
                best = {"own": own, "electron_jumps": z, "idle": z, "split": (0.0, 0.0, 1.0)}
        return best
    if data == "p":
        t1p = d.value("comp.p.T1")
        if t1p is None:
            return None
        t2p = d.value("comp.p.T2_eff") or 2 * t1p
        own = (
            fs.spin_one(t, t1p, t2p, pumped=False)
            if d.partner_spin == 1.0
            else fs.spin_half(t, t1p, t2p)
        )
        nb = fs.lattice_dephasing(own, d.j_link or 0.0, t)
        total, split = fs.idle_channel(own, [nb])
        return {"own": own, "neighbour_flips": nb, "idle": total, "split": split}
    return None


def screen_device_qec(
    d: _Design,
    result: StrictResult | None,
    settings: ScreenSettings,
    physics: ToyPhysicsSettings | None,
) -> tuple[ScreenResult, dict[str, Any]]:
    name = SCREENS[3]
    idle = device_idle(d)
    if idle is None:
        return ScreenResult(name, "not applicable", None, 1.0, "", "data spin not covered"), {}
    own: fs.FlipStats = idle["own"]
    channels: dict[str, Any] = {
        "idle": idle["idle"],
        "split": list(idle["split"]),
        "own_statistics": own.label,
        "leak_per_round": own.leak,
        "jumps_per_round": own.events,
        **{k: v for k, v in idle.items() if k not in ("own", "idle", "split")},
        "strict_idle": d.value("noise.p_idle"),
    }
    run = settings.qec == "always" or (
        settings.qec == "candidates"
        and result is not None
        and result.bound is not None
        and result.bound >= 1.0
    )
    if not run:
        summary = (
            f"idle {idle['idle']:.3g} per round with the spins' own flip statistics "
            f"(strict model {channels['strict_idle']:.3g}); QEC not run"
        )
        status: Status = "not applicable"
        return ScreenResult(
            name, status, None, 1.0, "threshold scale", summary, None, channels
        ), channels
    from alphaqchip.qec.calibration import calibrate
    from alphaqchip.qec.noise_model import CircuitNoiseModel, effective_error_rate

    physics = physics or ToyPhysicsSettings()
    rates = {
        k: d.value(f"noise.{k}") or 0.0 for k in ("p_1q", "p_2q", "p_meas", "p_reset", "p_leak")
    }
    noise = CircuitNoiseModel(
        p_1q=rates["p_1q"],
        p_2q=rates["p_2q"],
        p_meas=rates["p_meas"],
        p_reset=rates["p_reset"],
        p_idle=min(idle["idle"], 1.0),
        p_leak=rates["p_leak"],
        t_round_s=d.t_round or 1e-6,
        idle_pauli=(idle["split"][0], idle["split"][1], idle["split"][2]),
    )
    p_eff = float(
        effective_error_rate(
            p_1q=noise.p_1q,
            p_2q=noise.p_2q,
            p_meas=noise.p_meas,
            p_reset=noise.p_reset,
            p_idle=noise.p_idle,
            p_leak=noise.p_leak,
            weights=physics.qec.weights,
        )
    )
    per_basis = {}
    for basis in ("x", "z"):
        cal = calibrate(
            noise,
            p_eff,
            physics.circuit_qec.calibration(),
            start_scale=physics.qec.threshold / p_eff if p_eff > 0 else 1.0,
            basis=basis,
        )
        per_basis[basis] = cal.threshold_scale
    found = [v for v in per_basis.values() if v is not None]
    scale = min(found) if found else None
    channels["threshold_scale"] = {
        "bases": per_basis,
        "device": scale,
        "strict": result.bound if result else None,
    }
    lam = None
    if settings.qec_correlated and d.t_round is not None and d.j_ee is not None:
        from alphaqchip.qec.correlated import FlipModel, MemoryChannels, operating_point

        stim_ch = noise.stim_channels()
        mem = MemoryChannels(
            stim_ch["depolarize1"],
            stim_ch["depolarize2"],
            stim_ch["idle"],
            stim_ch["measure"],
            stim_ch["reset"],
            (idle["split"][0], idle["split"][1], idle["split"][2]),
        )
        partner = _partner_stats(d, d.t_round)
        model = FlipModel(
            d.combo.pitch_nm,
            d.j_ee,
            d.t_round,
            own,
            own.own_pauli[2],
            partner,
            d.j_pe or 0.0,
            d.r_pe or 0.0,
        )
        op = operating_point(mem, model, workers=settings.workers)
        lam = {code: v["lambda"] for code, v in op["codes"].items()}
        channels["correlated_lambda"] = lam
        channels["correlated"] = op
    ok = scale is not None and scale >= 1.0
    if lam is not None:
        ok = ok and max((v or 0.0) for v in lam.values()) > 1.0
    status = "pass" if ok else "fail"
    summary = (
        f"threshold scale {scale:.3g} with the spins' own flip statistics (idle "
        f"{idle['idle']:.3g} per round, strict model {channels['strict_idle']:.3g})"
        if scale is not None
        else "threshold not found with the device-level idle"
    )
    if lam is not None:
        summary += "; Lambda with correlated flips " + ", ".join(
            f"{k} {v:.3g}" if v is not None else f"{k} -" for k, v in lam.items()
        )
    req = (
        None if ok else "fewer or slower spin flips (T1), or leakage reduction, or a shorter round"
    )
    return ScreenResult(
        name, status, scale, 1.0, "threshold scale", summary, req, channels
    ), channels


# ---------------------------------------------------------------- driver
def screen_nc60(
    combo: Combination,
    lib: Library,
    candidate: Candidate,
    evaluation: CandidateEvaluation,
    result: StrictResult | None = None,
    settings: ScreenSettings | None = None,
    physics: ToyPhysicsSettings | None = None,
) -> DeviceScreenReport:
    """The four device screens of one N@C60 combination (its bound evaluation and strict
    result give the couplings, round time, coherence and budget)."""
    settings = settings or ScreenSettings()
    budget, source = _budget(result, settings)
    d = _Design(combo, lib, evaluation, candidate)
    results = [
        screen_level_structure(d, budget, settings),
        screen_crowding(d, budget, settings),
        screen_frequency_plan(d, budget, settings),
    ]
    qec, channels = screen_device_qec(d, result, settings, physics)
    results.append(qec)
    return DeviceScreenReport(budget, source, tuple(results), channels)


DeviceHook = Callable[[Candidate, CandidateEvaluation, "StrictResult"], DeviceScreenReport]


def nc60_hook(
    combo: Combination,
    lib: Library,
    settings: ScreenSettings | None = None,
    physics: ToyPhysicsSettings | None = None,
) -> DeviceHook:
    """A device hook for :func:`alphaqchip.strict.evaluate.evaluate_strict`."""

    def hook(
        candidate: Candidate, evaluation: CandidateEvaluation, result: StrictResult
    ) -> DeviceScreenReport:
        return screen_nc60(combo, lib, candidate, evaluation, result, settings, physics)

    return hook
