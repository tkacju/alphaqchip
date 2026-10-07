"""TSGP decision engine: the decision rule, every use case, run records and the API."""

from __future__ import annotations

import json
import time

import numpy as np
import pytest

from alphaqchip.campaign.planner import Resource
from alphaqchip.engine.core import (
    AVAILABLE,
    Environment,
    Evidence,
    Param,
    RequestError,
    Route,
    decide,
    make_decision,
    runnable,
)
from alphaqchip.engine.runs import EngineBusyError, EngineRuns
from alphaqchip.engine.usecases import USECASES
from alphaqchip.engine.usecases.keys import block_frequency_test, frequency_test, runs_test
from alphaqchip.engine.usecases.maxcut import anneal_numpy, cut_values, qaoa_emulate, random_graph

CPU_ONLY = Environment(cpu_cores=4, memory_bytes=8 * 2**30, gpu=None, gpu_name="", hpc=False)


# ------------------------------------------------------------------ decision rule
def _route(rid: str, resource: Resource, seconds: float, quality: float = 1.0, **kw) -> Route:
    return Route(
        rid, resource, rid, kw.pop("status", AVAILABLE), seconds, quality, Evidence.MEASURED, **kw
    )


def test_fastest_eligible_route_wins_and_qpu_needs_an_acceptance_test():
    routes = [
        _route("cpu", Resource.CPU, 2.0),
        _route("gpu", Resource.GPU, 1.0),
        _route("qpu", Resource.TSGP_QPU, 0.001),  # fastest, but never accepted
        _route("emu", Resource.CPU, 0.0001, emulates=Resource.TSGP_QPU),
    ]
    chosen, rationale = decide(routes, None)
    assert chosen == "gpu"
    by = {r.id: r for r in routes}
    assert not by["qpu"].eligible and "acceptance" in by["qpu"].reason
    assert not by["emu"].eligible and "demonstration only" in by["emu"].reason
    assert "Quantum routes" in rationale

    accepted = [_route("qpu", Resource.TSGP_QPU, 0.001, acceptance="passed: beats annealing")]
    assert decide([*routes[:2], *accepted], None)[0] == "qpu"


def test_quality_target_and_blocked_routes_and_no_route_at_all():
    routes = [_route("fast", Resource.CPU, 1.0, 0.8), _route("good", Resource.GPU, 5.0, 0.99)]
    assert decide(routes, 0.95)[0] == "good"
    lower_is_better = [_route("a", Resource.CPU, 1.0, 1e-3), _route("b", Resource.CPU, 2.0, 1e-9)]
    assert decide(lower_is_better, 1e-6, higher_is_better=False)[0] == "b"
    blocked = [_route("only", Resource.CPU, 1.0, blocked="the request requires X")]
    chosen, rationale = decide(blocked, None)
    assert chosen is None and "requires X" in rationale


def test_parameters_are_validated():
    param = Param("n", "Vertices", "int", 16, 4, 512)
    assert param.coerce(None) == 16 and param.coerce("20") == 20
    for bad in (3, 513, 2.5, "x", float("nan")):
        with pytest.raises(RequestError):
            param.coerce(bad)
    choice = Param("alg", "Algorithm", "choice", "a", choices=("a", "b"))
    with pytest.raises(RequestError):
        choice.coerce("c")
    with pytest.raises(RequestError, match="unknown parameters"):
        USECASES["security.pqc"].parse({"algorithm": "AES-128", "shell": "x"})


# ------------------------------------------------------------------ use cases
def test_every_use_case_decides_with_its_defaults():
    for usecase in USECASES.values():
        if usecase.id == "security.anomaly":
            continue  # trains a model to estimate time: tested below
        decision = make_decision(usecase, {}, CPU_ONLY)
        assert decision.chosen is not None, usecase.id
        assert all(r.reason for r in decision.routes)
        quantum = [r for r in decision.routes if r.quantum]
        assert quantum and not any(r.eligible for r in quantum), usecase.id
        json.dumps(decision.to_dict())  # serialisable


def test_maxcut_routes_agree_and_the_emulator_is_labelled():
    ei, ej = random_graph(10, 0.5, 4)
    optimum = int(cut_values(10, ei, ej).max())
    adj = np.zeros((10, 10), dtype=np.float32)
    adj[ei, ej] = adj[ej, ei] = 1.0
    assert anneal_numpy(adj, 64, 20, 1)[0] == optimum
    qaoa = qaoa_emulate(10, ei, ej, 1, 0, restarts=1, maxiter=40)
    assert qaoa["optimum"] == optimum and 0.5 < qaoa["ratio"] <= 1.0
    assert abs(sum([qaoa["p_optimal"], 0.0])) <= 1.0

    usecase = USECASES["compute.maxcut"]
    decision = make_decision(usecase, {"n": 10}, CPU_ONLY)
    assert decision.chosen == "cpu.exact"
    demo = runnable(decision, "qpu.emulator")  # allowed as a demonstration
    result = usecase.run(demo, decision.params, CPU_ONLY)
    assert "not a QPU run" in result["emulated"] and result["classical optimum"] == optimum
    assert result["acceptance test"].startswith(("not passed", "passed on this instance"))
    with pytest.raises(RequestError):
        runnable(decision, "qpu.tsgp")  # no backend never runs
    big = make_decision(usecase, {"n": 64}, CPU_ONLY)
    assert big.chosen == "cpu.anneal" and big.route("cpu.exact").status == "infeasible"


def test_keys_refuse_the_emulator_and_never_record_the_bytes():
    usecase = USECASES["security.keys"]
    decision = make_decision(usecase, {"bytes": 2048}, CPU_ONLY)
    assert decision.chosen == "cpu.csprng"
    assert decision.route("qpu.emulator").status == "refused"
    with pytest.raises(RequestError):
        runnable(decision, "qpu.emulator")
    result = usecase.run(decision.route("cpu.csprng"), decision.params, CPU_ONLY)
    assert result["passed"] == result["of"] == 3 and len(result["sha256 fingerprint"]) == 64
    text = json.dumps(result)
    assert len(text) < 2000  # 2,048 random bytes would not fit: only statistics are kept

    strict = make_decision(usecase, {"bytes": 2048, "quantum_required": True}, CPU_ONLY)
    assert strict.chosen is None and "requires quantum entropy" in strict.rationale


def test_randomness_tests_reject_biased_bits():
    rng = np.random.default_rng(0)
    fair = rng.integers(0, 2, 20_000)
    biased = (rng.random(20_000) < 0.6).astype(int)
    assert frequency_test(fair) > 0.01 > frequency_test(biased)
    assert block_frequency_test(fair) > 0.01
    assert runs_test(np.tile([0, 1], 5000)) < 0.01  # alternating: far too many runs


def test_crypto_assessment_applies_mosca_and_cites_sources():
    usecase = USECASES["security.pqc"]
    rsa = make_decision(
        usecase, {"algorithm": "RSA-2048", "shelf_life": 10, "migration": 5, "crqc": 12}, CPU_ONLY
    )
    assert rsa.route("qpu.attack").status == "infeasible"
    result = usecase.run(rsa.route("cpu.assess"), rsa.params, CPU_ONLY)
    assert result["quantum-vulnerable"] and result["verdict"].startswith("at risk")
    assert "2505.15917" in result["citation"] and result["margin (years)"] == -3
    limit = make_decision(usecase, {"shelf_life": 10, "migration": 5, "crqc": 15}, CPU_ONLY)
    result = usecase.run(limit.route("cpu.assess"), limit.params, CPU_ONLY)
    assert result["verdict"].startswith("at the limit")  # x + y = z: borderline
    aes = make_decision(usecase, {"algorithm": "AES-256"}, CPU_ONLY)
    result = usecase.run(aes.route("cpu.assess"), aes.params, CPU_ONLY)
    assert not result["quantum-vulnerable"] and "not broken" in result["verdict"]


def test_linear_solve_measures_and_metal_has_no_float64():
    usecase = USECASES["compute.linsolve"]
    decision = make_decision(usecase, {"n": 256}, CPU_ONLY)
    assert decision.chosen == "cpu.lapack" and decision.route("cpu.lapack").evidence.value == (
        "measured here"
    )
    result = usecase.run(decision.route("cpu.lapack"), decision.params, CPU_ONLY)
    assert result["relative residual"] < 1e-4
    metal = Environment(4, 8 * 2**30, "mps", "Apple GPU", False)
    routes = {r.id: r for r in usecase.routes(usecase.parse({"precision": "float64"}), metal)}
    assert routes["gpu.torch"].status == "unavailable here"
    assert routes["qpu.hhl"].status == "infeasible" and "Aaronson" in routes["qpu.hhl"].citation


def test_anomaly_detection_finds_injected_anomalies():
    pytest.importorskip("torch")
    usecase = USECASES["security.anomaly"]
    tiny = make_decision(usecase, {"flows": 4000, "epochs": 3, "width": 64}, CPU_ONLY)
    assert tiny.chosen is None and "misses the target" in tiny.rationale  # 12 steps
    budget = make_decision(usecase, {"flows": 20000, "epochs": 3, "width": 64}, CPU_ONLY)
    assert budget.chosen is None  # 48 steps x width 64: expected AUC 0.85 < 0.9
    decision = make_decision(usecase, {"flows": 20000, "epochs": 3, "width": 256}, CPU_ONLY)
    assert decision.chosen == "cpu.torch"
    result = usecase.run(decision.route("cpu.torch"), decision.params, CPU_ONLY)
    assert result["ROC AUC"] > 0.9 and result["input"].endswith("(TOY)")


# ------------------------------------------------------------------ run records
def test_runs_are_recorded_one_at_a_time(tmp_path):
    usecase = USECASES["security.pqc"]
    decision = make_decision(usecase, {}, CPU_ONLY)
    runs = EngineRuns(tmp_path)
    run = runs.start(usecase, decision, runnable(decision, None), CPU_ONLY)
    for _ in range(100):
        if runs.get(run.id).status != "running":
            break
        time.sleep(0.02)
    record = json.loads((tmp_path / f"{run.id}.json").read_text())
    assert record["status"] == "finished" and record["decision"]["chosen"] == "cpu.assess"
    assert record["result"]["algorithm"] == "RSA-2048"
    assert EngineRuns(tmp_path).get(run.id) is not None  # survives a restart

    slow = USECASES["compute.maxcut"]
    slow_decision = make_decision(slow, {"n": 22}, CPU_ONLY)
    runs.start(slow, slow_decision, runnable(slow_decision, None), CPU_ONLY)
    with pytest.raises(EngineBusyError):
        runs.start(usecase, decision, runnable(decision, None), CPU_ONLY)
