"""Strict N@C60 combinations (alphaqchip.strict.nc60, .search) and the C60 host screen."""

from __future__ import annotations

import numpy as np
import pytest
from pydantic import BaseModel

from alphaqchip.control.gates import cz_duration_from_ising
from alphaqchip.core.enums import SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.databases.fullerene_hosts import describe_host, find_cages
from alphaqchip.device.coupling import dipolar_coupling_ee
from alphaqchip.spin.cce import Structure
from alphaqchip.spin.cce_presets import STRUCTURES
from alphaqchip.spin.hamiltonian import MU_B_OVER_H
from alphaqchip.strict.inputs import SlotKind, prepare
from alphaqchip.strict.nc60 import (
    Combination,
    CombinationError,
    build,
    coupling_summary,
    default_library,
    partner_qubits,
    qubit_frequency_hz,
    selectivity_ratio,
)
from alphaqchip.strict.search import decode, objectives, search_space


def _estimates(obj, path=""):
    if isinstance(obj, Estimate):
        yield path, obj
    elif isinstance(obj, BaseModel):
        for name in type(obj).model_fields:
            yield from _estimates(getattr(obj, name), f"{path}.{name}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            yield from _estimates(v, f"{path}[{k}]")


def test_every_library_value_states_its_source():
    lib = default_library()
    found = list(_estimates(lib))
    assert len(found) > 40
    for path, est in found:
        # a value without a source parses as heuristic (unknown to the strict evaluation)
        assert est.provenance.source_type is not SourceType.HEURISTIC, path
        assert not est.contains_toy, path
        if est.provenance.source_type in (SourceType.EXPERIMENT, SourceType.LITERATURE):
            assert est.provenance.reference, path


def nv_mol_proc(**kw):
    base = {
        "design": "mol_proc",
        "data": "nucleus",
        "partner": "nv",
        "init": "rti",
        "readout": "scc",
        "pitch_nm": 20.0,
        "partner_distance": 9.0,
        "field_T": 0.35,
        "temperature_K": 300.0,
        "coupler_detuning": "gradient",  # nuclear data: no fixed hyperfine detuning
    }
    return Combination(**{**base, **kw})


def test_molecule_design_uses_thermal_reset_and_unknown_readout():
    cand = build(
        Combination(
            design="molecule",
            pitch_nm=1.008,
            field_T=0.35,
            temperature_K=300.0,
            coupler_detuning="gradient",
        )
    )
    assert cand.cell.reset == ("init_e", "transfer_en")
    readout = cand.operation("readout_e")
    assert readout.error is None and readout.duration is None  # never demonstrated
    slots = {s.path for s in prepare(cand).slots}
    assert {"operations[readout_e].error", "operations[readout_e].duration"} <= slots


def test_nv_partner_routes_carry_measured_values():
    cand = build(nv_mol_proc())
    init, read = cand.operation("init_p"), cand.operation("readout_p")
    assert init.error is not None and init.error.value == pytest.approx(0.063)
    assert read.error is not None and read.error.value == pytest.approx(0.319)
    assert cand.cell.measurement == ("cnot_en", "swap_pe", "readout_p")
    prepared = prepare(cand)
    assert not prepared.refusals
    assert "operations[init_p].error" not in {s.path for s in prepared.slots}


def test_swap_lasts_three_cz_and_the_pulses():
    combo = nv_mol_proc()
    cand = build(combo)
    lib = default_library()
    r = cand.coupling("pe").distance
    assert r is not None
    j = abs(
        float(dipolar_coupling_ee(r.magnitude("m"), 2.0030, lib.molecule.electron.g_iso.value, 0.0))
    )
    pulses = 3 * (1 / (2 * 6.25e6)) + 3 * (1 / (2 * 10e6))
    swap = cand.operation("swap_pe")
    assert swap.duration is not None
    assert swap.duration.magnitude("s") == pytest.approx(
        3 * float(cz_duration_from_ising(j)) + pulses
    )
    assert swap.source_operations == ("pulse_e",) * 3 + ("pulse_p",) * 3
    summary = coupling_summary(combo)
    assert summary["J_pe_hz"] == pytest.approx(j, rel=1e-9)


def test_selectivity_rule_rejects_a_partner_that_reaches_its_neighbours():
    assert selectivity_ratio(1.0, 10.0) < 0.01
    assert selectivity_ratio(9.6, 6.0) > 0.1
    # near the magic angle a neighbour hardly couples: 9.6 nm deep at 10 nm pitch passes
    assert selectivity_ratio(9.6, 10.0) < 0.1
    with pytest.raises(CombinationError, match="couples to another molecule"):
        build(nv_mol_proc(pitch_nm=6.0))


def test_secular_approximation_is_checked():
    # V_B- in the top hBN layer couples at ~370 MHz but is detuned by at most D = 3.48 GHz
    with pytest.raises(CombinationError, match="secular"):
        build(
            Combination(
                design="mol_proc",
                data="electron",
                partner="v_b_hbn",
                init="native",
                readout="native",
                pitch_nm=2.0,
                partner_distance=0.0,
                field_T=0.35,
                temperature_K=300.0,
                coupler_detuning="gradient",
            )
        )
    # NV (0 <-> -1) and N@C60 are resonant where |D - g muB B/h| = g muB B/h
    lib = default_library()
    nv = lib.partners["nv"]
    assert nv.zfs_D is not None
    f_nv = qubit_frequency_hz(1.0, 2.0030, nv.zfs_D.magnitude("Hz"), 0.0513)
    f_e = qubit_frequency_hz(0.5, 2.0021, 0.0, 0.0513)
    assert abs(f_nv - f_e) < 0.02e9
    with pytest.raises(CombinationError, match="secular"):
        build(nv_mol_proc(field_T=0.0513, partner_distance=3.0, pitch_nm=40.0))


def test_partner_without_g_factor_is_a_data_gap():
    with pytest.raises(CombinationError, match="data gap"):
        build(
            Combination(
                design="mol_proc",
                data="electron",
                partner="pentacene",
                init="isc",
                readout="native",
                pitch_nm=5.0,
                partner_distance=1.0,
                field_T=0.35,
                temperature_K=300.0,
            )
        )


def test_unmeasured_partner_routes_become_slots():
    cand = build(
        Combination(
            design="mol_proc",
            data="electron",
            partner="v_b_hbn",
            init="native",
            readout="native",
            pitch_nm=3.0,
            partner_distance=1.0,  # second layer: the top layer is too strongly coupled
            field_T=0.35,
            temperature_K=300.0,
        )
    )
    slots = {s.path: s.kind for s in prepare(cand).slots}
    assert slots["operations[init_p].error"] is SlotKind.ERROR
    assert slots["operations[readout_p].duration"] is SlotKind.DURATION
    assert slots["operations[pulse_p].duration"] is SlotKind.DURATION  # drive strength unknown


def test_genomes_decode_into_the_partners_own_routes():
    lib = default_library()
    space = search_space(lib)
    assert "partner" not in space.families[0].variables[0].choices  # references apart
    values = {
        "design": "mol_proc",
        "data": "electron",
        "partner": "nv",
        "host": "c60_crystal",
        "coupler_detuning": "hyperfine",
        "init_u": 0.99,
        "readout_u": 0.0,
        "distance_u": 0.5,
        "pitch_nm": 30.0,
        "field_T": 0.35,
        "temperature_K": 280.0,
    }
    combo = decode(values, lib)
    assert combo.init == "thermal" and combo.readout == "repetitive_13c"
    assert combo.partner_distance == pytest.approx(3.0 + 0.5 * 22.0)


def test_objectives_rank_ruled_out_designs_worst():
    ok = {
        "valid": True,
        "evaluable": True,
        "bound": 2.0,
        "requirement": 0.005,
        "coverage_fraction": 0.3,
        "unknowns": 6,
        "slots": [{"kind": "error"}],
    }
    out = {**ok, "bound": 0.5, "requirement": None}
    f_ok, v_ok, _ = objectives(ok)
    f_out, _, _ = objectives(out)
    assert v_ok == 0.0
    assert f_ok[0] < f_out[0] and f_ok[1] < f_out[1]
    _, v_bad, why = objectives({"valid": False, "reason": "data gap"})
    assert v_bad == 1.0 and why == "data gap"


# --------------------------------------------------------------- host screen
def test_c60_crystal_has_one_pristine_cage():
    s = Structure.load(STRUCTURES / "c60_mp-667273.json")
    host = describe_host("mp", "mp-667273", "C", s.cell, s.symbols, s.positions)
    assert host.screened and len(host.cages) == 1
    assert host.cage_spacing == pytest.approx(10.08, abs=0.02)
    assert host.spins is not None and set(host.spins.counts) == {"13C"}


def test_derivatised_and_endohedral_cages_are_recognised():
    s = Structure.load(STRUCTURES / "c60_mp-667273.json")
    pos = np.asarray(s.positions)
    center = np.asarray(find_cages(s.cell, s.symbols, s.positions)[0].center)
    outward = (pos[0] - center) / np.linalg.norm(pos[0] - center)
    with_h = describe_host(
        "test", "h", "C60H", s.cell, [*s.symbols, "H"], [*s.positions, list(pos[0] + 1.1 * outward)]
    )
    assert with_h.verdict.startswith("derivatised") and "H" in with_h.cages[0].exohedral
    with_n = describe_host(
        "test", "n", "NC60", s.cell, [*s.symbols, "N"], [*s.positions, list(center)]
    )
    assert with_n.verdict == "endohedral cage"


def test_identical_neighbours_need_a_measured_detuning():
    hbn = {
        "design": "mol_proc",
        "data": "electron",
        "partner": "v_b_hbn",
        "init": "native",
        "readout": "native",
        "partner_distance": 1.0,
        "field_T": 0.35,
        "temperature_K": 300.0,
    }
    # 15N hyperfine (22 MHz) detunes neighbours: J <= 2.2 MHz, i.e. pitch >= ~2.9 nm
    with pytest.raises(CombinationError, match="not secular"):
        build(Combination(pitch_nm=1.5, **hbn))
    build(Combination(pitch_nm=3.0, **hbn))
    # a field gradient is not in the data: allowed, reported as an unknown with its size
    combo = Combination(pitch_nm=1.5, coupler_detuning="gradient", **hbn)
    build(combo)
    gradient = coupling_summary(combo)["gradient_needed_mT_per_nm"]
    assert gradient is not None and gradient > 1.0
    # nuclear data qubits leave no fixed hyperfine detuning
    with pytest.raises(CombinationError, match="hold the data"):
        build(Combination(pitch_nm=3.0, **{**hbn, "data": "nucleus"}))


def test_a_fast_relaxing_partner_dephases_the_data_electron():
    from alphaqchip.evaluation.pipeline import Pipeline
    from alphaqchip.evaluation.settings import ToyPhysicsSettings
    from alphaqchip.evaluation.toy_stages import (
        ToyCouplingStage,
        ToyPrefilterStage,
        ToySpinPhysicsStage,
    )
    from alphaqchip.spin.coherence import hyperfine_telegraph_rate

    combo = Combination(
        design="mol_proc",
        data="electron",
        partner="v_b_hbn",
        init="native",
        readout="native",
        pitch_nm=3.0,
        partner_distance=2.0,
        field_T=0.35,
        temperature_K=300.0,
    )
    cand = build(combo)

    def t2(on: bool) -> float:
        physics = ToyPhysicsSettings(electron_telegraph_dephasing=on, coherence_policy="dd")
        stages = [ToyPrefilterStage(), ToySpinPhysicsStage(physics), ToyCouplingStage()]
        ev = Pipeline(stages).evaluate(cand, n_samples=1, nominal=True)
        return ev.outputs["comp.e.T2_eff"].value

    j = coupling_summary(combo)["J_pe_hz"]
    limit = 1.0 / float(hyperfine_telegraph_rate(j, 18e-6))  # V_B- T1 = 18 us
    assert limit == pytest.approx(36e-6, rel=0.01)  # flips at 1/(2 T1), each randomising
    assert t2(False) == pytest.approx(80e-6, rel=0.01)
    assert t2(True) == pytest.approx(1.0 / (1.0 / 80e-6 + 1.0 / limit), rel=0.01)


def test_neighbour_flips_add_to_the_idle_error():
    from alphaqchip.evaluation.pipeline import Pipeline
    from alphaqchip.evaluation.settings import ToyPhysicsSettings
    from alphaqchip.evaluation.toy_stages import (
        ToyCellNoiseStage,
        ToyCouplingStage,
        ToyGateStage,
        ToyPrefilterStage,
        ToySpinPhysicsStage,
    )
    from alphaqchip.strict.inputs import prepare, substitute

    combo = Combination(
        design="molecule",
        data="electron",
        pitch_nm=3.0,
        field_T=0.35,
        temperature_K=300.0,
    )
    cand = substitute(prepare(build(combo)), "bound")

    def idle(on: bool) -> tuple[float, float]:
        physics = ToyPhysicsSettings(neighbour_flip_dephasing=on, strict=True)
        stages = [
            ToyPrefilterStage(),
            ToySpinPhysicsStage(physics),
            ToyCouplingStage(),
            ToyGateStage(physics),
            ToyCellNoiseStage(physics),
        ]
        ev = Pipeline(stages).evaluate(cand, n_samples=1, nominal=True)
        nb = ev.outputs.get("noise.p_idle_neighbour_flips")
        return ev.outputs["noise.p_idle"].value, 0.0 if nb is None else nb.value

    base, none = idle(False)
    with_flips, p_nb = idle(True)
    assert none == 0.0 and p_nb > 0.0
    assert with_flips == pytest.approx(1.0 - (1.0 - base) * (1.0 - p_nb), rel=1e-9)
    # a flip probability t_round / 2 T1 times a lattice sum of at most ~1/2 per neighbour
    assert p_nb < 0.5 * 48 * (1.0 - np.exp(-1e-6 / 240e-6))


def hbn_carbon(**kw):
    base = {
        "design": "mol_proc",
        "data": "electron",
        "partner": "c_hbn",
        "init": "optical",
        "readout": "direct",
        "pitch_nm": 3.0,
        "partner_distance": 2.0,
        "field_T": 0.35,
        "temperature_K": 250.0,
    }
    return Combination(**{**base, **kw})


def test_an_axial_partner_keeps_the_closed_form_qubit():
    lib = default_library()
    for name in ("nv", "v_b_hbn", "v_si"):
        p = lib.partners[name]
        assert p.zfs_D is not None and p.g_iso is not None
        (q,) = partner_qubits(p, 0.35)
        assert q.delta_s == (0.0, 0.0, 1.0)
        assert q.frequency_hz == pytest.approx(
            qubit_frequency_hz(p.spin, p.g_iso.value, p.zfs_D.magnitude("Hz"), 0.35)
        )
    # the generalised selectivity rule reduces to the axial one
    for r, a in ((1.0, 3.0), (9.6, 6.0), (2.0, 1.5)):
        old = 0.0
        for m in range(-3, 4):
            for n in range(-3, 4):
                if m or n:
                    d2 = (m * m + n * n) * a**2 + r**2
                    old = max(old, abs(1.0 - 3.0 * r**2 / d2) / d2**1.5)
        assert selectivity_ratio(r, a) == pytest.approx(old / (2.0 / r**3), rel=1e-12)


def test_an_in_plane_defect_axis_is_solved_exactly():
    lib = default_library()
    p = lib.partners["c_hbn"]
    assert p.zfs_D is not None and p.zfs_E is not None and p.g_iso is not None
    d, e = p.zfs_D.magnitude("Hz"), p.zfs_E.magnitude("Hz")
    zeeman = p.g_iso.value * MU_B_OVER_H * 3.0
    qubits = partner_qubits(p, 3.0)
    assert len(qubits) == 2  # which in-plane axis lies along the normal is not in the data
    # high field: the field-quantised -1 <-> 0 line moves up by D/2 -+ 3E/2 (first order:
    # the axial part along the field is -D/2 +- 3E/2)
    shifts = sorted(q.frequency_hz - zeeman for q in qubits)
    assert shifts[0] == pytest.approx(d / 2 - 3 * e / 2, rel=0.05)
    assert shifts[1] == pytest.approx(d / 2 + 3 * e / 2, rel=0.05)
    for q in qubits:
        assert abs(q.delta_s[2]) == pytest.approx(1.0, abs=1e-3)
    # at 50 mT the zero-field splitting mixes the states: <Sz> changes by less than 1
    low = partner_qubits(p, 0.05)
    assert all(abs(q.delta_s[2]) < 0.9 for q in low)


def test_carbon_defect_partner_follows_its_measured_routes():
    # in the second hBN layer it couples at ~106 MHz but sits only ~0.84-0.95 GHz from N@C60
    with pytest.raises(CombinationError, match="secular"):
        build(hbn_carbon(partner_distance=1.0))
    combo = hbn_carbon()
    cand = build(combo)
    summary = coupling_summary(combo)
    # the qubit line is 0.946 GHz away; its transition to the third level, 0.839 GHz
    assert summary["detuning_pe_hz"] == pytest.approx(0.839e9, rel=0.01)
    assert summary["partner_delta_sz"] == pytest.approx(0.995, abs=0.003)
    init = cand.operation("init_p")
    assert init.error is None  # spin polarisation of one defect: not reported
    assert init.duration is not None and init.duration.magnitude("us") == pytest.approx(30.0)
    # its measured 12 MHz drive puts three 41.7 ns pulses into every swap
    swap = cand.operation("swap_pe")
    assert swap.duration is not None
    j = summary["J_pe_hz"]
    assert j is not None
    pulses = 3 * (1 / (2 * 6.25e6)) + 3 * (1 / (2 * 12e6))
    assert swap.duration.magnitude("s") == pytest.approx(3 / (2 * j) + pulses)
    with pytest.raises(CombinationError, match="in-plane defect axis"):
        build(hbn_carbon(design="partner_proc", init="optical", readout="optical"))


def test_a_hyperfine_line_shift_detunes_a_g2_partner():
    combo = hbn_carbon(partner="c_hbn_13c", partner_distance=4.0)
    build(combo)
    lib = default_library()
    g_p = lib.partners["c_hbn_13c"].g_iso.value
    g_e = lib.molecule.electron.g_iso.value
    zeeman_gap = (g_p - g_e) * MU_B_OVER_H * 0.35  # ~ -10 MHz
    expected = min(abs(zeeman_gap + 145e6), abs(zeeman_gap - 145e6))
    assert coupling_summary(combo)["detuning_pe_hz"] == pytest.approx(expected)
    # three layers down it couples too strongly for that detuning
    with pytest.raises(CombinationError, match="secular"):
        build(hbn_carbon(partner="c_hbn_13c", partner_distance=3.0))


def test_a_passivation_layer_moves_the_molecule_away_and_t2_star_stands_in():
    from alphaqchip.strict.nc60 import partner_distance_nm

    lib = default_library()
    combo = hbn_carbon(partner="vv_sic_alkene", init="native", pitch_nm=6.0, partner_distance=2.0)
    host = lib.hosts["c60_crystal"]
    standoff = host.cage_spacing.magnitude("nm") - lib.molecule.cage_radius.magnitude("nm")
    # 2 nm deep + 1 nm C12 alkene chain + the C60 standoff (Li et al., Nat. Mater. 2025)
    assert partner_distance_nm(combo, lib) == pytest.approx(2.0 + 1.0 + standoff)
    cand = build(combo)
    coherence = cand.component("p").coherence
    assert coherence is not None
    assert coherence.T2_hahn is None  # only a Ramsey T2* was measured
    assert coherence.T2_star is not None
    assert coherence.T2_star.magnitude("us") == pytest.approx(1.0)
    # the depth is fixed to the measured 2 nm
    with pytest.raises(CombinationError, match="outside"):
        build(hbn_carbon(partner="vv_sic_alkene", init="native", partner_distance=1.0))


def test_every_partner_transition_must_stay_off_resonance():
    """V_Si (S = 3/2): its +1/2 <-> -1/2 line sits at the free-electron Zeeman frequency,
    3.4 MHz from N@C60 at 0.35 T: a flip-flop through it is resonant, so V_Si is no partner
    within a few nm (it was accepted before only the qubit line was checked)."""
    v_si = {
        "design": "mol_proc",
        "data": "electron",
        "partner": "v_si",
        "init": "native",
        "readout": "direct",
        "field_T": 0.35,
        "temperature_K": 250.0,
    }
    with pytest.raises(CombinationError, match="secular"):
        build(Combination(pitch_nm=4.0, partner_distance=3.0, **v_si))
    summary = coupling_summary(Combination(pitch_nm=16.0, partner_distance=9.0, **v_si))
    assert summary["detuning_pe_hz"] == pytest.approx(3.43e6, rel=0.01)
    # S = 1 partners: the 0 <-> +1 line is as far away as the qubit line
    lib = default_library()
    (q,) = partner_qubits(lib.partners["nv"], 0.35)
    assert q.other_hz and min(abs(f - q.frequency_hz) for f in q.other_hz) > 5e9
