"""TSGP Fabric: providers, planner, runtime, audit chain, and the Cyber / intelligence pack."""

from __future__ import annotations

import json
import socket
import threading
import time
from typing import Any

import numpy as np
import pytest

from alphaqchip.campaign.planner import Representation
from alphaqchip.engine.core import Environment, RequestError, measured
from alphaqchip.engine.fabric import (
    AuditLog,
    Criterion,
    FabricRuns,
    Kernel,
    Requirements,
    Workload,
    execute,
    plan,
    posture,
)
from alphaqchip.engine.packs import PACKS, WORKLOADS
from alphaqchip.engine.packs.cyber import (
    SERVERS,
    TECHNIQUES,
    _plain,
    canonical,
    generate,
    ingest,
    resolve,
    surprise,
)
from alphaqchip.engine.providers import (
    PROVIDERS,
    ProviderUnavailableError,
    Qubo,
    capabilities,
    resource_estimate,
)
from alphaqchip.ui.jobs import JobManager
from alphaqchip.ui.server import App, make_server
from tests.unit.test_ui import TOKEN, call

CPU_ONLY = Environment(cpu_cores=4, memory_bytes=8 * 2**30, gpu=None, gpu_name="", hpc=False)
SMALL = {"users": 200, "seed": 1, "top_k": 12}


# ------------------------------------------------------------------ providers
def test_partner_and_tsgp_providers_refuse_instead_of_guessing_an_api():
    problem = Qubo(3, np.array([0, 1]), np.array([1, 2]), np.array([1.0, 1.0]))
    for provider_id in ("qpu.classiq", "qpu.tsgp"):
        provider = PROVIDERS[provider_id]
        assert not provider.get_capabilities().available
        for request in (
            lambda p=provider: p.estimate_resources(problem, 1),
            lambda p=provider: p.compile_or_synthesize(problem, 1),
            lambda p=provider: p.submit_problem(problem, 1),
            lambda p=provider: p.get_result("job"),
        ):
            with pytest.raises(ProviderUnavailableError):
                request()
    emulator = PROVIDERS["qpu.emulator"]
    assert emulator.get_capabilities().emulated
    result = emulator.get_result(emulator.submit_problem(problem, 1))
    assert result["optimum"] == 2.0 and 0 < result["ratio"] <= 1.0
    with pytest.raises(ProviderUnavailableError):
        emulator.compile_or_synthesize(Qubo(19, *np.triu_indices(19, 1), np.ones(171)), 1)


def test_capabilities_cover_every_backend_type():
    caps = {c.id: c for c in capabilities(CPU_ONLY)}
    assert {c.backend_type.value for c in caps.values()} == {
        "CPU",
        "GPU",
        "HPC",
        "QPU",
        "ACCELERATOR",
    }
    assert caps["cpu.local"].available and not caps["gpu.local"].available
    assert caps["qpu.emulator"].emulated and not caps["qpu.classiq"].available


def test_qubo_cut_values_and_resource_formulas():
    q = Qubo(3, np.array([0, 0]), np.array([1, 2]), np.array([2.0, -1.0]))
    cuts = q.cut_values()  # bit q = side of vertex q
    assert cuts[0b000] == 0 and cuts[0b001] == 1.0 and cuts[0b010] == 2.0 and cuts[0b100] == -1.0
    est = resource_estimate(12, 66, 2)
    assert est["logical qubits"] == 12 and est["two-qubit gates"] == 132
    assert est["error budget per two-qubit gate"] == pytest.approx(1 / 132)


# ------------------------------------------------------------------ audit and requirements
def test_audit_chain_detects_edits_and_deletions(tmp_path):
    log = AuditLog(tmp_path / "audit.jsonl")
    for i in range(4):
        log.append("event", run=f"r{i}", value=i)
    assert log.verify() == {"ok": True, "entries": 4, "first_bad": None}
    lines = log.path.read_text().splitlines()
    edited = json.loads(lines[1])
    edited["value"] = 99
    log.path.write_text("\n".join([lines[0], json.dumps(edited), *lines[2:]]) + "\n")
    assert log.verify()["first_bad"] == 2
    log.path.write_text("\n".join([lines[0], *lines[2:]]) + "\n")  # entry 2 removed
    assert not log.verify()["ok"]


def test_requirements_registry_round_trip(tmp_path):
    reg = Requirements(tmp_path / "req.jsonl")
    reg.add([{"kernel": "k", "logical qubits": 12, "error": float("nan")}])
    assert reg.all() == [{"kernel": "k", "logical qubits": 12, "error": None}]


# ------------------------------------------------------------------ planner and runtime
class Toy(Workload):
    """A two-kernel workload whose GPU implementation fails (to test the fallback)."""

    id = "toy"
    kernels = (
        Kernel("a", "A", Representation.DATA, "parsing"),
        Kernel("b", "B", Representation.LINEAR_ALGEBRA, "dense", ("a",), ("cpu", "gpu")),
    )
    acceptance = (Criterion("sum", "total", ">=", 3.0),)

    def inputs(self, p: dict[str, Any]) -> dict[str, Any]:
        return {"x": np.arange(3.0)}

    def input_digest(self, state: dict[str, Any]) -> str:
        return "d"

    def estimate(
        self, kernel: str, backend: str, p: dict[str, Any], env: Environment
    ) -> float | None:
        return {"cpu": 1.0, "gpu": 0.1}.get(backend)  # the GPU looks faster

    def run_kernel(self, kernel, backend, state, p, env):
        if backend == "gpu":
            raise RuntimeError("device lost")
        return ({"y": state["x"] + 1} if kernel == "a" else {"total": float(state["y"].sum())}), {}

    def report(self, state, p):
        return {"metrics": {"total": state["total"]}}


def test_planner_prefers_the_measured_fastest_and_falls_back_gracefully():
    gpu_env = Environment(4, 8 * 2**30, "mps", "test GPU", False)
    toy = Toy()
    execution_plan = plan(toy, {}, gpu_env, "classical")
    kb = execution_plan.kernels[1]
    assert kb.selected == "gpu" and kb.fallback == "cpu" and kb.baseline == "cpu"
    out = execute(toy, execution_plan, gpu_env)
    record = out["kernels"][1]
    assert record["backend"] == "cpu" and "device lost" in record["fallback reason"]
    assert out["verdict"] == "accepted" and out["metrics"]["total"] == 6.0
    with pytest.raises(RequestError):
        plan(toy, {}, gpu_env, "quantum-everything")


FAKE_SECRET = "fabric-test-value-0123456789"  # a made-up value, never a real credential


class Leaky(Toy):
    """A workload whose kernel errors quote a credential-like environment value."""

    id = "leaky"
    fail_on_cpu = False

    def run_kernel(self, kernel, backend, state, p, env):
        if kernel == "b" and (backend == "gpu" or self.fail_on_cpu):
            raise RuntimeError(f"backend refused {FAKE_SECRET!r}")
        return super().run_kernel(kernel, "cpu", state, p, env)


def test_credentials_never_reach_records_or_the_audit_log(monkeypatch, tmp_path):
    monkeypatch.setenv("AQC_FABRIC_TEST_TOKEN", FAKE_SECRET)
    gpu_env = Environment(4, 8 * 2**30, "mps", "test GPU", False)
    leaky = Leaky()
    out = execute(leaky, plan(leaky, {}, gpu_env, "classical"), gpu_env)
    assert "<AQC_FABRIC_TEST_TOKEN redacted>" in out["kernels"][1]["fallback reason"]
    assert FAKE_SECRET not in json.dumps(out)
    leaky.fail_on_cpu = True  # the fallback fails too: the whole run fails
    runs = FabricRuns(tmp_path)
    run = runs.start(leaky, plan(leaky, {}, gpu_env, "classical"), gpu_env)
    for _ in range(200):
        if run.status != "running":
            break
        time.sleep(0.01)
    assert run.status == "failed" and "<AQC_FABRIC_TEST_TOKEN redacted>" in run.error
    written = [path.read_text() for path in tmp_path.rglob("*") if path.is_file()]
    assert written and not any(FAKE_SECRET in text for text in written)
    assert runs.audit.verify()["ok"]


def test_cyber_plan_decides_against_quantum_and_offers_hybrid():
    workload = WORKLOADS["cyber.threat_detection"]
    classical = plan(workload, SMALL, CPU_ONLY, "classical")
    partition = next(k for k in classical.kernels if k.kernel == "partition")
    assert partition.selected == "cpu" and partition.quantum_candidate
    quantum = [r for r in partition.routes if r.quantum]
    assert {r.id for r in quantum} == {"qpu.emulator", "qpu.classiq", "qpu.tsgp"}
    assert not any(r.eligible for r in quantum)
    hybrid = plan(workload, SMALL, CPU_ONLY, "hybrid")
    assert next(k for k in hybrid.kernels if k.kernel == "partition").quantum_path == "qpu.emulator"


# ------------------------------------------------------------------ the Cyber pack
def test_telemetry_ground_truth_and_entity_resolution_rules():
    telemetry = generate(150, 24, 3)
    assert len(telemetry.campaigns["A"]) == 10 and len(telemetry.campaigns["B"]) == 3
    assert any(line.startswith("%%%") for line in telemetry.lines)  # malformed lines exist
    for raw, key in telemetry.alias.items():  # every alias resolves to its true identity
        assert canonical(key.split(":", 1)[0], raw) == key
    for addr in ("203.0.113.66", "203.0.113.99"):
        assert any(addr in line for line in telemetry.lines)  # RFC 5737 documentation range


def test_rarity_is_measured_within_peer_groups():
    raw = np.array([[0.0], [0.0], [0.0], [5.0], [5.0], [5.0], [5.0], [9.0]])
    group = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    s = surprise(raw, group)
    assert s[3, 0] > 0.5  # 5 is rare among group 0
    assert s[4, 0] == 0.0  # and typical in group 1


def test_threat_detection_end_to_end_without_network(monkeypatch, tmp_path):
    def no_network(*args: Any, **kwargs: Any) -> None:
        raise AssertionError("the workload tried to open a network connection")

    monkeypatch.setattr(socket, "socket", no_network)
    monkeypatch.setattr(socket, "create_connection", no_network)
    workload = WORKLOADS["cyber.threat_detection"]
    runs = FabricRuns(tmp_path)
    out = execute(
        workload,
        plan(workload, SMALL, CPU_ONLY, "hybrid"),
        CPU_ONLY,
        audit=runs.audit,
        requirements=runs.requirements,
        run_id="t1",
    )
    assert out["verdict"] == "accepted", out["acceptance"]
    assert set(out["report"]["techniques"].values()) == {"found"}
    quantum = out["kernels"][-1]["quantum"]
    assert "not a QPU" in quantum["status"] and quantum["acceptance"].startswith("not passed")
    assert quantum["adopted"].startswith("classical")
    assert len(runs.requirements.all()) == 3 and runs.audit.verify()["ok"]
    json.dumps(out)  # API-safe
    statuses = {p["requirement"]: p["status"] for p in posture(runs)}
    assert statuses["Immutable audit logs"] == "partial"  # unsigned: tamper-evident only


def test_threat_detection_is_reproducible():
    workload = WORKLOADS["cyber.threat_detection"]
    a = execute(workload, plan(workload, SMALL, CPU_ONLY, "classical"), CPU_ONLY)
    b = execute(workload, plan(workload, SMALL, CPU_ONLY, "classical"), CPU_ONLY)
    assert a["input digest"] == b["input digest"]
    digests = [[k["output_digest"] for k in run["kernels"]] for run in (a, b)]
    assert digests[0] == digests[1]


def test_packs_follow_the_strategy():
    assert [p["id"] for p in PACKS] == ["cyber", "materials", "sensors"]
    assert next(p for p in PACKS if p["id"] == "sensors")["status"] == "planned"


def test_network_destinations_are_addresses_not_hosts():
    telemetry = generate(120, 12, 4)
    outputs, _ = ingest(telemetry.lines)
    names = resolve(outputs["events"], telemetry.alias)[0]["names"]
    hosts = [n for n in names if n.startswith("host:")]
    assert len(hosts) == 120 + len(SERVERS) + 1  # workstations, servers, the rogue host
    assert not any(n[5:].replace(".", "").isdigit() for n in hosts)


@pytest.mark.parametrize("seed", [1, 5])
def test_detection_holds_where_raw_pagerank_failed(seed):
    """800 users, seeds 1 and 5: raw PageRank let shared SaaS hubs and benign hosts push
    attack entities out of the top k; the PageRank lift keeps both accepted."""
    workload = WORKLOADS["cyber.threat_detection"]
    params = {"users": 800, "seed": seed}
    out = execute(workload, plan(workload, params, CPU_ONLY, "classical"), CPU_ONLY)
    assert out["verdict"] == "accepted", out["metrics"]


def test_report_reads_as_a_briefing():
    workload = WORKLOADS["cyber.threat_detection"]
    params = {"users": 200, "seed": 1}  # k = 16: room for benign entities among the flagged
    report = execute(workload, plan(workload, params, CPU_ONLY, "classical"), CPU_ONLY)["report"]
    summary = report["summary"]
    assert summary["accounts"] == 200 and summary["log lines"] > summary["malformed lines"] > 0
    incidents = report["incidents"]
    assert [x["incident"] for x in incidents] == list(range(1, len(incidents) + 1))
    titled = {x["title"] for x in incidents}
    assert titled == {"Password spraying → lateral movement", "Beaconing → exfiltration"}
    for x in incidents:
        assert x["timeline"] and all(line["text"] for line in x["timeline"])
        hours = [line["hour"] for line in x["timeline"]]
        assert hours == sorted(hours)
        for t in x["techniques"]:
            assert t["tactic"].endswith(")") and t["entity"]
    spraying = next(
        t for x in incidents for t in x["techniques"] if t["name"] == "password spraying"
    )
    assert spraying["technique"] == "T1110.003" and spraying["rule"]
    # techniques come from rules over each entity's own evidence, never from the answer key
    assert report["recognised techniques"] == list(TECHNIQUES)
    benign = [e for e in report["suspicious entities"] if e["ground truth (synthetic)"] == "benign"]
    assert benign and not any(e["techniques"] for e in benign)
    lateral = next(x for x in incidents if x["title"].startswith("Password"))
    grouped = [line for line in lateral["timeline"] if len(line["entities"]) > 1]
    assert grouped, "the lateral-movement targets read as one event"
    entity = report["suspicious entities"][0]
    assert entity["incident"] in {1, 2} and entity["findings"][0]["text"]


def test_findings_use_singular_and_plural():
    assert _plain(3, 1.0) == "1 failed logon sent from this host"
    assert _plain(3, 40.0) == "40 failed logons sent from this host"
    assert _plain(7, 4.96e8) == "496.0 MB transferred"
    assert (
        _plain(9, 0.978) == "connections at fixed intervals, like a beacon (regularity 0.98 of 1)"
    )


# ------------------------------------------------------------------ API
def test_fabric_api(tmp_path):
    app = App(tmp_path, jobs=JobManager(tmp_path / "ui"), token=TOKEN)
    app._environment = CPU_ONLY
    server = make_server(app, port=0)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        status, catalog = call(server, "GET", "/api/fabric/catalog")
        assert status == 200 and catalog["workloads"][0]["id"] == "cyber.threat_detection"
        assert any(c["id"] == "qpu.classiq" and not c["available"] for c in catalog["capabilities"])
        body = {"workload": "cyber.threat_detection", "params": SMALL, "mode": "classical"}
        status, execution_plan = call(server, "POST", "/api/fabric/plan", body)
        assert status == 200 and len(execution_plan["kernels"]) == 6
        assert call(server, "POST", "/api/fabric/plan", {**body, "mode": "x"})[0] == 400
        assert call(server, "POST", "/api/fabric/plan", {**body, "workload": "x"})[0] == 404
        status, run = call(server, "POST", "/api/fabric/runs", body)
        assert status == 201
        for _ in range(400):
            record = call(server, "GET", f"/api/fabric/runs/{run['id']}")[1]
            if record["status"] != "running":
                break
            time.sleep(0.05)
        assert record["status"] == "finished" and record["result"]["verdict"] == "accepted"
        assert len(call(server, "GET", "/api/fabric/requirements")[1]) == 3
        audit = call(server, "GET", "/api/fabric/audit")[1]
        assert audit["verification"]["ok"] and audit["latest"][0]["event"] == "run finished"
    finally:
        server.shutdown()
        server.server_close()


def test_measurements_warm_up_once_and_cached_reads_touch_no_device():
    """Estimates run on every plan request: a cached estimate must not run the warm-up or
    the benchmark again (on Metal, concurrent device use from two threads crashed)."""
    calls: list[str] = []
    key = "test.fabric.warm-up-once"
    first = measured(
        key, lambda: calls.append("run"), repeats=2, warmup=lambda: calls.append("warm")
    )
    again = measured(
        key, lambda: calls.append("run"), repeats=2, warmup=lambda: calls.append("warm")
    )
    assert calls == ["warm", "run", "run"] and first == again
