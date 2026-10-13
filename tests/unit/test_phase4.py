"""Phase IV regression tests: implementation consistency, not physical validity."""

from __future__ import annotations

import math

import numpy as np
import pytest

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase3.nc60_lru import LRUConfig, characterise
from alphaqchip.phase4 import coherent_rep as cr
from alphaqchip.phase4 import e1_sequence as e1
from alphaqchip.phase4 import flag_channel as fc
from alphaqchip.phase4 import m4a_model as m4
from alphaqchip.phase4 import nv_control as nc
from alphaqchip.phase4 import nv_register as nr
from alphaqchip.phase4.island_sampler import RepairSpec, apply_repair, ideal_table


def _nv_cfg() -> LRUConfig:
    return LRUConfig(flag="nv", nv_reference=0.0, spectator="none", sigma_flag_hz=50e3,
                     flag_widths=2.0, repair_widths=2.0)


def _pair(orbit: int = 1478) -> list[o.Nucleus]:
    tab = lp.site_table(2.5, 0.7)
    ob = {x["orbit"]: x for x in lp.orbit_summary(tab)}[orbit]
    return [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]]


def test_flag_channel_reproduces_phase3() -> None:
    cfg = _nv_cfg()
    ph3 = characterise(cfg, gh=3)
    tt = fc.transfer_table(fc.ChannelSpec(cfg, echo=False, gh=3))
    key = next(k for k in tt["table"] if k.startswith("comp|ref"))
    lkey = next(k for k in tt["table"] if k.startswith("leak|ref"))
    rep = sum(v for k, v in tt["table"][lkey].items() if k.startswith("ok|"))
    ind = sum(v for k, v in tt["table"][key].items() if k.startswith("leaked|"))
    assert rep == pytest.approx(ph3["p_repaired"], abs=1e-9)
    assert ind == pytest.approx(ph3["p_leak_induced"], abs=1e-9)
    f_cal = tt["process_fidelity_per_realisation_calibrated"][key.split("|")[1]]
    assert f_cal == pytest.approx(ph3["qubit_fidelity"], abs=1e-6)


def test_residual_flag_inverts_the_repair_and_echo_restores_fidelity() -> None:
    cfg = _nv_cfg()
    tt = fc.transfer_table(fc.ChannelSpec(cfg, echo=False, gh=3))
    fk = next(k for k in tt["table"] if k.startswith("comp|flagged"))
    assert sum(v for k, v in tt["table"][fk].items() if k.startswith("leaked|")) > 0.99
    rk = next(k for k in tt["process_fidelity"] if k.startswith("ref"))
    assert tt["process_fidelity"][rk] < 0.9  # the quasi-static phase is not calibratable
    te = fc.transfer_table(fc.ChannelSpec(cfg, echo=True, gh=3))
    assert te["process_fidelity"][rk] > 0.999


def test_resets() -> None:
    r = fc.nv_reset(3e-3, 1e-3, -1.0)
    assert sum(r.values()) == pytest.approx(1.0)
    assert r["+0.0"] == pytest.approx(0.0015 * 0.999 + 0.997 * 1e-3, rel=1e-6)
    mr = fc.molecule_reset_channel(fc.MolResetConfig(), gh=3)["transition"]
    assert mr["-0.5"]["+0.5"] > 0.9 and mr["+0.5"]["-0.5"] < 0.01
    for row in mr.values():
        assert sum(row.values()) == pytest.approx(1.0, abs=1e-9)


def test_island_markov_update() -> None:
    rng = np.random.default_rng(1)
    spec = RepairSpec(ideal_table(0.9, 1e-3), eps_flagged=0.02)
    n = 200_000
    leaked = np.zeros((1, n), dtype=bool)
    leaked[0, : n // 2] = True
    res = apply_repair(rng, spec, leaked, np.ones((1, n), dtype=bool))
    rep = res["repaired"][0, : n // 2].mean()
    ind = res["leaked"][0, n // 2:].mean()
    assert rep == pytest.approx(0.98 * 0.9, abs=0.01)  # flagged-flag applications are blocked
    assert ind == pytest.approx(0.02 + 0.98 * 1e-3, abs=0.003)


def test_independent_frames_noiseless_and_agree_with_stim() -> None:
    import pymatching

    from alphaqchip.arch.qec_sim import NoiseParams, surface_memory
    from alphaqchip.phase4.frames import FrameModel, FrameSim
    from alphaqchip.qec.correlated import per_round

    zero = NoiseParams(0, 0, 0, 0, 0, 0, 0, 0)
    r = FrameSim(3, 3, FrameModel(zero)).run(50, np.random.default_rng(1))
    assert not r["detectors"].any() and not r["logical"].any()
    n = NoiseParams(p2_depol=4e-3, p2_dephase=1e-3, p1=1e-3, data_z=8e-3, data_x=1e-3,
                    data_depol=1e-3, p_meas=5e-3, p_init=5e-3)
    fr = FrameSim(5, 5, FrameModel(n)).memory(20_000, seed=3)
    circ = surface_memory(5, 5, n)
    m = pymatching.Matching.from_detector_error_model(
        circ.detector_error_model(decompose_errors=True))
    det, obs = circ.compile_detector_sampler(seed=4).sample(20_000, separate_observables=True)
    st = per_round(float(np.mean(np.any(m.decode_batch(det) != obs, axis=1))), 5)
    assert fr["per_round"] == pytest.approx(st, rel=0.25)


def test_coherent_repetition_matches_frozen_pauli_at_d3() -> None:
    a = cr.run(3, 3, 0.4, 0.005, 20_000, "coherent", seed=2)
    b = cr.run(3, 3, 0.4, 0.005, 20_000, "pauli_frozen", seed=2)
    assert a["per_round"] == pytest.approx(b["per_round"], rel=0.3)


def test_interaction_bound_and_controllability() -> None:
    assert nc.interaction_bound(3e3, 4e3) == pytest.approx(1 / (2 * 5e3))
    assert nc.interaction_bound(3e3, 4e3, True) == pytest.approx(1 / (4 * 5e3))
    mem = _pair()
    ps = nc.pair_system(mem, o.Field(0.5), include_nn=False)
    assert nc.commutant_dimension([ps.h0, ps.hx, ps.hy, ps.hrf])["commutant_dimension"] == 1
    tab = lp.site_table(2.5, 0.7)
    ob = {x["orbit"]: x for x in lp.orbit_summary(tab)}[1478]
    eq = [mem[0], o.Nucleus(tuple(tab.positions_nm[ob["sites"][1]]),
                            tensor=tuple(map(tuple, mem[0].a())))]
    pe = nc.pair_system(eq, o.Field(0.5), include_nn=False)
    assert nc.commutant_dimension([pe.h0, pe.hx, pe.hy, pe.hrf])["commutant_dimension"] == 2


def test_grape_gradient_matches_finite_difference() -> None:
    ps = nc.pair_system(_pair(), o.Field(0.5), include_nn=False)
    n, dt = 30, 8e-9
    rng = np.random.default_rng(1)
    x = np.concatenate([rng.uniform(-1, 1, n) * 2e7, rng.uniform(-1, 1, n) * 2e7,
                        rng.uniform(-1, 1, n) * 2e4])
    w, cols = nc.syndrome_isometry()
    _, g = nc.grape_objective(ps, x, n, dt, w, cols)
    for idx, h in ((3, 1e2), (n + 5, 1e2), (2 * n + 7, 1.0)):
        xp, xm = x.copy(), x.copy()
        xp[idx] += h
        xm[idx] -= h
        fd = (nc.grape_objective(ps, xp, n, dt, w, cols)[0]
              - nc.grape_objective(ps, xm, n, dt, w, cols)[0]) / (2 * h)
        assert g[idx] == pytest.approx(fd, rel=1e-3, abs=1e-14)


def test_azimuth_mismatch_and_dd_only_cnot() -> None:
    import json
    from pathlib import Path

    gates = {r["orbit"]: r for r in json.loads(
        Path("docs/phase3/data/pair_gates.json").read_text())["rows"]}
    cr_ = gates[1478]["fields"]["0.5"]["crot"]
    res = nc.dd_only_cnot(_pair(), o.Field(0.5), cr_["tau_s"], cr_["units"], waits=97)
    assert res["fidelity"] > 0.99


def test_dark_state_of_a_symmetric_pair() -> None:
    mem = _pair()
    chan = nr.readout_channel(mem, o.Field(0.5), branch="average")
    a_row, b_row = mem[0].a()[2], mem[1].a()[2]
    dphi = math.atan2(a_row[1], a_row[0]) - math.atan2(b_row[1], b_row[0])

    def leak(a: float) -> float:
        psi = np.zeros(4, dtype=complex)
        psi[1], psi[2] = 1 / math.sqrt(2), np.exp(1j * a) / math.sqrt(2)
        r = (chan @ np.outer(psi, psi.conj()).reshape(-1)).reshape(4, 4)
        return 1 - float(np.real(r[1, 1] + r[2, 2]))

    dark = dphi + math.pi
    assert leak(dark) < 1e-6 < leak(dark + math.pi) * 1e-2


def test_register_round_without_readout() -> None:
    import json
    from pathlib import Path

    gates = {r["orbit"]: r for r in json.loads(
        Path("docs/phase3/data/pair_gates.json").read_text())["rows"]}
    cr_ = gates[1478]["fields"]["0.5"]["crot"]
    gate = nr.dd_only_gate(_pair(), o.Field(0.5), cr_["tau_s"], cr_["units"], waits=97)
    res = nr.one_round(gate, None)
    assert res["memory_basis_error"] < 3e-3


def test_m4a_model_and_voi() -> None:
    t = m4.slow_jump_t2n(1.0)
    assert t["3/2"] / t["1/2"] == pytest.approx(7 / 3)
    lo = m4.voi(m4.VoIInputs(mu_log10=math.log10(0.03)))
    hi = m4.voi(m4.VoIInputs(mu_log10=math.log10(0.3)))
    assert lo["p_stop"] > hi["p_stop"]


def test_e1_phase_cycling_cancels_dq() -> None:
    chan = np.eye(16, dtype=complex)
    r = e1.phase_cycle_zq(chan, 0.8, 0)
    assert abs(r["dq_signal_cycled"]) < 1e-12
    assert r["zq_signal"] == pytest.approx(4 * 0.16, rel=1e-9)
    assert e1.screening(0.1) == pytest.approx(math.log(0.1) / math.log(0.9))
    rho = e1.prepared_state(0.8, 0.0)
    assert e1.observables(rho)["p_code"] == pytest.approx(0.5)
