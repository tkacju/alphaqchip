"""Local UI: intake validation, the CLI call it builds, the API and its security checks."""

from __future__ import annotations

import http.client
import json
import shlex
import sys
import threading
import time
from pathlib import Path
from typing import Any

import pytest
from pydantic import ValidationError

from alphaqchip.config import load_config
from alphaqchip.ui.intake import (
    Intake,
    IntakeError,
    campaign_argv,
    campaign_overrides,
    display_command,
)
from alphaqchip.ui.jobs import JobManager
from alphaqchip.ui.server import App, make_server

PLATFORMS = ["fullerene", "diamond_lit", "fullerene_lit"]
TOKEN = "test-token-0123456789"
RUN_ID = "20261007T010203Z-campaign-plan-smoke-abc123"


# ------------------------------------------------------------------ intake
def test_intake_overrides_are_accepted_by_hydra(tmp_path):
    intake = Intake(
        preset="real_data",
        action="plan",
        target="logical_qubit",
        temperature_k=295,
        population=16,
        generations=2,
        n_samples=32,
        top_k=4,
        per_class=1,
        mode="rank",
        platforms=["diamond_lit"],
        hpc=True,
        escalate_samples=64,
    )
    overrides = campaign_overrides(
        intake,
        results=tmp_path,
        platforms=PLATFORMS,
        preset_screen=["search.generations=9", "search.keep_samples=false"],
    )
    cfg, _ = load_config(overrides)
    cc = cfg.campaign
    assert cc is not None and cc.name == "real_data"
    assert (cc.select.top_k, cc.select.per_class, cc.select.mode) == (4, 1, "rank")
    assert cc.select.platforms == ["diamond_lit"] and cc.resources.hpc
    assert cc.escalate.n_samples == 64
    assert "search.generations=2" in cc.screen.overrides  # the form replaces the preset value
    assert "search.keep_samples=false" in cc.screen.overrides  # other preset values stay
    search, _ = load_config([f"search={cc.screen.search}", *cc.screen.overrides])
    assert search.search.population_size == 16 and search.search.target.value == "logical_qubit"
    assert float(search.search.scenario_temperature) == 295.0


def test_intake_rejects_what_the_form_cannot_ask(tmp_path):
    for bad in ({"population": 100000}, {"preset": "anything"}, {"shell": "rm -rf /"}):
        with pytest.raises(ValidationError):
            Intake.model_validate(bad)
    with pytest.raises(IntakeError):
        campaign_overrides(Intake(platforms=["nope"]), results=tmp_path, platforms=PLATFORMS)
    for run_id in ("../../etc", "20261007T000000Z-campaign-run-x-abc"):
        with pytest.raises(IntakeError):  # traversal; not a search run
            campaign_overrides(Intake(reuse_runs=[run_id]), results=tmp_path, platforms=PLATFORMS)


def test_reused_screen_runs_may_have_spaces_in_their_path(tmp_path):
    results = tmp_path / "with space"
    run = results / "runs" / "20261007T000000Z-search-x-abc123"
    run.mkdir(parents=True)
    (run / "evaluations.parquet").write_bytes(b"")
    overrides = campaign_overrides(
        Intake(reuse_runs=[run.name]), results=results, platforms=PLATFORMS
    )
    cfg, _ = load_config(overrides)
    assert cfg.campaign is not None and cfg.campaign.screen.runs == [str(run.resolve())]


def test_displayed_command_round_trips_through_a_shell():
    argv = campaign_argv(
        Intake(), ["campaign=smoke", "campaign.screen.overrides=['search.workers=2']"]
    )
    assert argv[:3] == [sys.executable, "-m", "alphaqchip.cli.main"]
    shown = display_command(argv)
    assert "'\"'\"'" not in shown  # readable: no nested shell quoting
    assert shlex.split(shown) == ["alphaqchip", *argv[3:]]


# ------------------------------------------------------------------ server
class FakeProcess:
    pid = 2**22 + 12345  # never a real process group (cancel falls back to terminate)

    def __init__(self, done: threading.Event) -> None:
        self.done = done

    def wait(self) -> int:
        self.done.wait(10)
        return 0

    def terminate(self) -> None:
        self.done.set()


@pytest.fixture
def ui(tmp_path):
    spawned: list[tuple[list[str], dict[str, Any]]] = []
    done = threading.Event()

    def spawn(argv: list[str], **kwargs: Any) -> FakeProcess:
        spawned.append((argv, kwargs))
        kwargs["stdout"].write(
            b"screen: search ...\ninvalid genome {}: x\n"
            b"run directory: /r/runs/20261007T000000Z-campaign-run-smoke-abc123\n"
        )
        return FakeProcess(done)

    app = App(tmp_path, jobs=JobManager(tmp_path / "ui", spawn=spawn), token=TOKEN)
    server = make_server(app, port=0)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield server, app, spawned, done
    done.set()
    server.shutdown()
    server.server_close()


def call(
    server: Any,
    method: str,
    path: str,
    body: Any = None,
    *,
    token: str | None = TOKEN,
    host: str | None = None,
    headers: dict[str, str] | None = None,
) -> tuple[int, Any]:
    port = server.server_address[1]
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=20)
    sent = {"Host": host or f"127.0.0.1:{port}", **(headers or {})}
    if token:
        sent["X-AQC-Token"] = token
    payload = None if body is None else json.dumps(body)
    if payload is not None:
        sent["Content-Type"] = "application/json"
    conn.request(method, path, body=payload, headers=sent)
    response = conn.getresponse()
    raw = response.read()
    conn.close()
    if (response.getheader("Content-Type") or "").startswith("application/json"):
        return response.status, json.loads(raw)
    return response.status, raw.decode()


def test_page_carries_the_token_and_only_known_files_are_served(ui):
    server, *_ = ui
    status, page = call(server, "GET", "/", token=None)
    assert status == 200 and f'content="{TOKEN}"' in page and "__AQC_TOKEN__" not in page
    status, script = call(server, "GET", "/static/app.js", token=None)
    assert status == 200 and "textContent" in script
    assert call(server, "GET", "/static/../server.py", token=None)[0] == 404
    assert call(server, "GET", "/static/index.html", token=None)[0] == 404


def test_api_rejects_missing_token_foreign_host_and_foreign_origin(ui):
    server, *_ = ui
    assert call(server, "GET", "/api/campaigns", token=None)[0] == 403
    assert call(server, "GET", "/api/campaigns", token="wrong")[0] == 403
    assert call(server, "GET", "/api/campaigns", host="evil.example:8765")[0] == 403
    assert call(server, "GET", "/", token=None, host="evil.example")[0] == 403  # DNS rebinding
    status, _ = call(
        server, "POST", "/api/campaigns/preview", {}, headers={"Origin": "https://evil.example"}
    )
    assert status == 403
    assert call(server, "GET", "/api/campaigns")[0] == 200


def test_server_binds_to_this_machine_only(tmp_path):
    with pytest.raises(ValueError, match="this machine only"):
        make_server(App(tmp_path, token=TOKEN), host="0.0.0.0", port=0)


def test_options_preview_and_one_campaign_at_a_time(ui):
    server, app, spawned, done = ui
    status, options = call(server, "GET", "/api/options")
    assert status == 200
    assert {p["name"] for p in options["presets"]} == {"smoke", "room_temperature", "real_data"}
    assert (
        "TSGP QPU" in options["resources"] and "quantum Hamiltonian" in options["representations"]
    )
    assert any(p["key"] == "fullerene_lit" and p["sourced"] for p in options["platforms"])
    assert any(p["key"] == "fullerene" and not p["sourced"] for p in options["platforms"])

    status, preview = call(server, "POST", "/api/campaigns/preview", {"population": 12})
    assert status == 200
    assert preview["command"].startswith("alphaqchip --profile local campaign run campaign=smoke")
    status, error = call(server, "POST", "/api/campaigns/preview", {"population": 3})
    assert status == 400 and "population" in error["error"]

    status, job = call(server, "POST", "/api/campaigns", {"preset": "smoke", "action": "plan"})
    assert status == 201 and job["status"] == "running"
    argv, kwargs = spawned[0]
    assert argv[3:7] == ["--profile", "local", "campaign", "plan"]
    assert kwargs["env"]["ALPHAQCHIP_RESULTS"] == str(app.results)
    assert kwargs["start_new_session"] is True
    assert call(server, "POST", "/api/campaigns", {"preset": "smoke"})[0] == 409

    done.set()
    for _ in range(100):
        jobs = call(server, "GET", "/api/jobs")[1]
        if jobs[0]["status"] != "running":
            break
        time.sleep(0.05)
    assert jobs[0]["status"] == "finished"
    assert jobs[0]["run_id"] == "20261007T000000Z-campaign-run-smoke-abc123"
    assert jobs[0]["log"]["rejected_proposals"] == 1
    assert "screen: search ..." in jobs[0]["log"]["lines"]


def _campaign_run(results: Path) -> None:
    run = results / "runs" / RUN_ID
    (run / "dossiers").mkdir(parents=True)
    task = {
        "title": "t",
        "representation": "quantum Hamiltonian",
        "status": "needs HPC",
        "cost": "1 h",
        "command": "c",
        "designs": ["#1 x"],
        "aspects": ["spin.hyperfine"],
        "outcome": {},
    }
    summary = {
        "campaign": {"name": "smoke", "description": "d"},
        "executed": False,
        "contains_toy": True,
        "runs": [],
        "screen": {"evaluated": 24, "unique": 23, "feasible": 0, "candidates": 23},
        "finalists": [
            {
                "label": "#1 x",
                "metrics": {"circuit_threshold_scale": 0.2},
                "score": {"critical": 3, "good": 1, "toy": 2, "missing": 0},
                "dossier": "dossiers/01.json",
            }
        ],
        "tasks": [
            {**task, "resolver": "dft_hyperfine", "resource": "HPC", "experiment": ""},
            {**task, "resolver": "measurement", "resource": "lab / literature", "experiment": ""},
        ],
        "data_needs": [],
    }
    (run / "campaign.json").write_text(json.dumps(summary))
    (run / "dossiers" / "01.json").write_text(json.dumps({"name": "x", "aspects": []}))


def test_runs_dossiers_and_job_scripts_never_submitted(ui):
    server, app, *_ = ui
    _campaign_run(app.results)
    status, listing = call(server, "GET", "/api/campaigns")
    assert status == 200 and listing[0]["id"] == RUN_ID and listing[0]["action"] == "plan"
    assert listing[0]["best_circuit_threshold_scale"] == 0.2
    status, run = call(server, "GET", f"/api/runs/{RUN_ID}")
    assert status == 200 and run["tasks"][0]["resolver"] == "dft_hyperfine"
    assert call(server, "GET", f"/api/runs/{RUN_ID}/dossiers/1")[0] == 200
    assert call(server, "GET", f"/api/runs/{RUN_ID}/dossiers/2")[0] == 404
    assert call(server, "GET", "/api/runs/..%2F..%2Fetc")[0] == 404
    assert call(server, "GET", "/api/runs/20261007T010203Z-campaign-nope-abc")[0] == 404

    # the experiment falls back to the planner's (older records have none)
    status, script = call(server, "POST", f"/api/runs/{RUN_ID}/tasks/dft_hyperfine/script")
    assert status == 201 and script["submitted"] is False
    assert script["experiment"] == "dft_hyperfine_nc60" and "dft_hyperfine.py" in script["script"]
    assert Path(script["path"]).is_file() and script["submit"].startswith("sbatch ")
    assert call(server, "POST", f"/api/runs/{RUN_ID}/tasks/measurement/script")[0] == 400


def test_a_job_running_when_the_ui_stopped_is_shown_as_lost(tmp_path):
    record = tmp_path / "jobs.json"
    record.write_text(
        json.dumps(
            [{"id": "20261007T000000Z-abc123", "command": "c", "intake": {}, "started": "s"}]
        )
    )
    (job,) = JobManager(tmp_path).recent()
    assert job.status == "lost"


def test_engine_api_decides_refuses_and_runs(ui):
    server, *_ = ui
    status, catalog = call(server, "GET", "/api/engine/catalog")
    assert status == 200
    assert {u["domain"] for u in catalog["usecases"]} == {"processor", "compute"}
    assert "TSGP QPU" in catalog["resources"] and catalog["environment"]["cpu_cores"] >= 1

    body = {"usecase": "compute.maxcut", "params": {"n": 24}}
    status, decision = call(server, "POST", "/api/engine/decide", body)
    assert status == 200 and decision["chosen"] in ("cpu.anneal", "gpu.anneal")
    assert call(server, "POST", "/api/engine/decide", {"usecase": "nope"})[0] == 404
    bad = {"usecase": "compute.maxcut", "params": {"n": 1}}
    assert call(server, "POST", "/api/engine/decide", bad)[0] == 400

    refused = {**body, "route": "qpu.emulator"}  # 24 vertices: beyond the emulator
    status, error = call(server, "POST", "/api/engine/runs", refused)
    assert status == 400 and "emulation stops" in error["error"]

    status, run = call(
        server, "POST", "/api/engine/runs", {"usecase": "compute.linsolve", "params": {"n": 128}}
    )
    assert status == 201 and run["route"] in ("cpu.lapack", "gpu.torch")
    for _ in range(100):
        record = call(server, "GET", f"/api/engine/runs/{run['id']}")[1]
        if record["status"] != "running":
            break
        time.sleep(0.02)
    assert record["status"] == "finished" and record["result"]["relative residual"] < 1e-3
    listing = call(server, "GET", "/api/engine/runs")[1]
    assert listing[0]["id"] == run["id"] and "decision" not in listing[0]
