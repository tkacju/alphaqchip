"""Device-level screens of strict N@C60 designs (alphaqchip.strict.device_screens)."""

from __future__ import annotations

import math
from types import SimpleNamespace
from typing import Any

import pytest

from alphaqchip.core.estimate import Estimate
from alphaqchip.core.provenance import Provenance
from alphaqchip.strict import device_screens as dscr
from alphaqchip.strict.evaluate import StrictResult
from alphaqchip.strict.nc60 import Combination, Library, build, default_library
from alphaqchip.strict.search import objectives

#: R4's verified bound values (results/verification, 2026-10-10), as a stub evaluation
R4 = {
    "coupling.link.strength": 6.5037e6,
    "coupling.pe.strength": -22.927e6,
    "noise.t_round": 7.7294e-7,
    "comp.e.T1": 1.6748e-4,
    "comp.e.T2_eff": 8.1235e-5,
    "comp.p.T1": 1.491e-4,
    "comp.p.T2_eff": 2.1697e-5,
    "noise.p_idle": 0.027209,
    "noise.p_1q": 1.1074e-3,
    "noise.p_2q": 9.400e-4,
    "noise.p_meas": 0.0,
    "noise.p_reset": 9.934e-3,
    "noise.p_leak": 0.0,
}
FAST = dscr.ScreenSettings(detail="fast", qec="never")


def _evaluation(values: dict[str, float]) -> Any:
    return SimpleNamespace(outputs={k: SimpleNamespace(value=v) for k, v in values.items()})


def _design(detuning: str = "gradient", lib: Library | None = None) -> dscr._Design:
    lib = lib or default_library()
    combo = Combination(
        design="mol_proc",
        data="electron",
        partner="vv_sic_alkene",
        partner_distance=2.0,
        pitch_nm=4.0,
        field_T=0.35,
        temperature_K=250.0,
        init="native",
        readout="direct",
        coupler_detuning=detuning,  # type: ignore[arg-type]
    )
    return dscr._Design(combo, lib, _evaluation(R4), build(combo, lib))


def _with_static_zfs(mhz: float) -> Library:
    lib = default_library()
    zfs = Estimate.exact(mhz, "MHz", Provenance.design("what-if static splitting"))
    electron = lib.molecule.electron.model_copy(update={"static_zfs": zfs})
    molecule = lib.molecule.model_copy(update={"electron": electron})
    return lib.model_copy(update={"molecule": molecule})


def test_degenerate_nc60_lines_fail_the_level_structure_screen() -> None:
    res = dscr.screen_level_structure(_design(), 2.4e-3, FAST)
    assert res.status == "fail"
    assert res.value is not None and res.value > 0.1
    assert "15N" in (res.requirement or "")


def test_a_large_static_splitting_leaves_only_requirements() -> None:
    res = dscr.screen_level_structure(_design(lib=_with_static_zfs(3000.0)), 2.4e-3, FAST)
    assert res.status == "requirement"  # 15N polarisation and the partner drive remain
    assert res.value is not None and res.value < 2.4e-3


def test_the_library_rabi_frequency_cannot_ride_the_neighbour_spread() -> None:
    res = dscr.screen_crowding(_design(), 2.4e-3, FAST)
    assert res.status == "fail"
    molecule = res.details["contexts"][0]
    assert molecule["spread_std_MHz"] == pytest.approx(7.02, rel=0.01)
    assert molecule["error"] > 0.1  # X at 6.25 MHz over a 7 MHz spread


def test_hyperfine_checkerboard_leaves_diagonal_pairs_at_equal_frequency() -> None:
    res = dscr.screen_frequency_plan(_design("hyperfine"), 2.4e-3, FAST)
    assert res.details["frequencies"] == 2
    diagonal = [p for p in res.details["dominant_pairs"] if sorted(map(abs, p["pair"])) == [1, 1]]
    assert diagonal and diagonal[0]["detuning_MHz"] == 0.0 and diagonal[0]["zz"] > 0.0
    assert res.status == "fail"


def test_gradient_plan_reports_its_direction_and_field_range() -> None:
    res = dscr.screen_frequency_plan(_design("gradient"), 2.4e-3, FAST)
    assert 0.0 < res.details["angle_deg"] < 45.0
    assert 0.0 < res.details["field_range_T"] < 0.35
    assert res.details["gradient_mT_per_nm"] > 0.0


def test_device_idle_counts_s32_flips_and_leakage() -> None:
    idle = dscr.device_idle(_design())
    assert idle is not None
    assert idle["own"].leak > 1e-3
    assert idle["idle"] > 2.0 * R4["noise.p_idle"]


def test_budget_is_the_designs_requirement_at_threshold() -> None:
    at = StrictResult("x", "id", "demonstrated", bound=1.4, requirement=2.4e-3)
    below = StrictResult("x", "id", "demonstrated", bound=0.6)
    assert dscr._budget(at, FAST)[0] == 2.4e-3
    assert dscr._budget(below, FAST)[0] == FAST.default_budget


def _report(*statuses: dscr.Status) -> dscr.DeviceScreenReport:
    results = tuple(
        dscr.ScreenResult(name, status, 0.1 if status == "fail" else 1e-4, 1e-3, "", name)
        for name, status in zip(dscr.SCREENS, statuses, strict=False)
    )
    return dscr.DeviceScreenReport(1e-3, "test", results)


def test_candidate_status_needs_the_bound_and_the_screens() -> None:
    def result(bound: float, device: dscr.DeviceScreenReport | None) -> StrictResult:
        return StrictResult("x", "id", "demonstrated", bound=bound, device=device)

    assert result(0.6, _report("pass")).candidate_status == "below threshold"
    assert result(1.4, None).candidate_status == "not screened"
    assert result(1.4, _report("pass", "fail")).candidate_status == "fails device screens"
    assert result(1.4, _report("pass", "requirement")).candidate_status == "conditional"
    assert result(1.4, _report("pass", "pass")).candidate_status == "candidate"


def test_failed_screens_grade_their_violation() -> None:
    rep = _report("fail")
    assert rep.violation == pytest.approx(1.0 + math.log10(0.1 / 1e-3))
    assert "fails the device screens" in rep.verdict


def _row(bound: float, device: dscr.DeviceScreenReport) -> dict[str, Any]:
    return {
        "valid": True,
        "evaluable": True,
        "bound": bound,
        "requirement": 2e-3,
        "slots": [{"kind": "error"}],
        "coverage_fraction": 0.5,
        "unknowns": 3,
        "device": device.to_dict(),
        "device_screens_mode": "enforce",
    }


def test_search_enforces_the_screens_only_for_designs_at_threshold() -> None:
    failing = _report("fail")
    _, violation, why = objectives(_row(1.4, failing))
    assert violation > 0 and why is not None and why.startswith("device screens")
    assert objectives(_row(0.6, failing))[1] == 0.0
    assert objectives(_row(1.4, _report("pass")))[1] == 0.0
