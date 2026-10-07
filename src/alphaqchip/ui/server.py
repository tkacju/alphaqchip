"""HTTP server of the UI: one static page and a JSON API, on 127.0.0.1 only.

Security (one local user, but a browser also visits other sites):
* loopback binding only;
* the Host header must name this server: blocks DNS rebinding;
* every API call carries the session token embedded in the page: other origins cannot
  read the page, so they cannot learn it;
* a POST with a foreign Origin header is rejected;
* a strict Content-Security-Policy and no inline scripts;
* the CLI runs from an argument list built from whitelisted values (intake.py).

Endpoints (all JSON, token required):
  GET  /api/options                      presets, targets, platforms, the planner vocabulary
  POST /api/campaigns/preview            validate a form, return the command
  POST /api/campaigns                    start a campaign job
  GET  /api/campaigns                    campaign runs, newest first
  GET  /api/jobs | /api/jobs/<id>        jobs with their log tail
  POST /api/jobs/<id>/cancel
  GET  /api/runs/<run>                   one campaign: finalists, workload plan, data needs
  GET  /api/runs/<run>/dossiers/<n>      one finalist's dossier
  POST /api/runs/<run>/tasks/<resolver>/script   write the task's SLURM script (never submitted)
  GET  /api/engine/catalog               kernel-benchmark use cases and this machine's resources
  POST /api/engine/decide                routes, estimates and the decision for a request
  POST /api/engine/runs                  run the chosen route (or an emulated QPU demonstration)
  GET  /api/engine/runs | /api/engine/runs/<id>
  GET  /api/fabric/catalog               packs, workloads, backends, posture, audit status
  POST /api/fabric/plan                  a workload's execution plan (classical, hybrid, benchmark)
  POST /api/fabric/runs                  run a workload plan; GET /api/fabric/runs[/<id>]
  GET  /api/fabric/requirements          hardware requirements registry
  GET  /api/fabric/audit                 audit chain verification and the latest entries
"""

from __future__ import annotations

import hmac
import json
import math
import os
import re
import secrets
import shlex
import threading
import webbrowser
from dataclasses import asdict
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from pathlib import Path
from typing import Any
from urllib.parse import urlsplit

from pydantic import ValidationError

from alphaqchip.campaign.planner import RESOLVERS, Representation, Resource
from alphaqchip.config import REPO_CONFIG_DIR, compose, load_config
from alphaqchip.core.enums import OptimizationTarget
from alphaqchip.core.redaction import redact_environment
from alphaqchip.engine.core import Environment, RequestError, calibrations, make_decision, probe
from alphaqchip.engine.core import runnable as runnable_route
from alphaqchip.engine.fabric import MODES, FabricRuns, posture
from alphaqchip.engine.fabric import plan as fabric_plan
from alphaqchip.engine.packs import PACKS, WORKLOADS
from alphaqchip.engine.providers import capabilities
from alphaqchip.engine.runs import EngineBusyError, EngineRuns
from alphaqchip.engine.usecases import USECASES
from alphaqchip.ui import runs
from alphaqchip.ui.intake import (
    PRESETS,
    Intake,
    IntakeError,
    campaign_argv,
    campaign_overrides,
    display_command,
)
from alphaqchip.ui.jobs import BusyError, Job, JobManager

LOOPBACK = ("127.0.0.1", "localhost", "::1")
MAX_BODY = 64 * 1024
SECONDS_PER_DESIGN = 0.04  # measured screen cost per design and core (docs/discovery.md)
STATIC = {"app.js": "text/javascript; charset=utf-8", "app.css": "text/css; charset=utf-8"}
CSP = (
    "default-src 'none'; script-src 'self'; style-src 'self'; img-src 'self' data:; "
    "connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'"
)


def _finite(obj: Any) -> Any:
    """JSON-safe copy: NaN and infinities become null."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _finite(v) for k, v in obj.items()}
    if isinstance(obj, list | tuple):
        return [_finite(v) for v in obj]
    return obj


class HttpError(Exception):
    def __init__(self, status: HTTPStatus, message: str) -> None:
        super().__init__(message)
        self.status = status
        self.message = message


class App:
    """State shared by the request handlers."""

    def __init__(
        self,
        results: Path,
        *,
        profile: str = "local",
        config_dir: str | None = None,
        jobs: JobManager | None = None,
        token: str | None = None,
    ) -> None:
        self.results = results.expanduser().resolve()
        self.profile = profile
        self.config_dir = config_dir
        self.token = token or secrets.token_urlsafe(24)
        self.jobs = jobs or JobManager(self.results / "ui")
        self.engine_runs = EngineRuns(self.results / "engine" / "runs")
        self.fabric_runs = FabricRuns(self.results / "fabric")
        self.port = 0
        self._options: dict[str, Any] | None = None
        self._environment: Environment | None = None
        self._probing = threading.Lock()
        self.repo_root = REPO_CONFIG_DIR.parent

    # ------------------------------------------------------------ options
    def _preset(self, name: str) -> dict[str, Any]:
        cfg, _ = load_config([f"campaign={name}"], self.profile, self.config_dir)
        assert cfg.campaign is not None
        cc = cfg.campaign
        search_cfg, _ = load_config(
            [f"search={cc.screen.search}", *cc.screen.overrides], self.profile, self.config_dir
        )
        s = search_cfg.search
        return {
            "name": name,
            "description": cc.description,
            "search": cc.screen.search,
            "screen_overrides": list(cc.screen.overrides),
            "defaults": {
                "target": s.target.value,
                "temperature_k": s.scenario_temperature,
                "population": s.population_size,
                "generations": s.generations,
                "n_samples": s.n_samples or search_cfg.sampling.n_samples,
                "workers": 2,
                "top_k": cc.select.top_k,
                "per_class": cc.select.per_class,
                "mode": cc.select.mode,
                "platforms": list(cc.select.platforms),
                "gpu": cc.resources.gpu,
                "hpc": cc.resources.hpc,
                "escalate_samples": cc.escalate.n_samples,
            },
        }

    def _platforms(self) -> list[dict[str, Any]]:
        raw = compose(
            ["architecture=heterogeneous/discovery_library"], self.profile, self.config_dir
        )
        platforms = raw["architecture"]["params"]["platforms"]
        return [
            {
                "key": key,
                "name": spec.get("name", key),
                "sourced": "literature" in (spec.get("tags") or []),
            }
            for key, spec in platforms.items()
        ]

    def options(self) -> dict[str, Any]:
        if self._options is None:
            self._options = {
                "presets": [self._preset(name) for name in PRESETS],
                "targets": [t.value for t in OptimizationTarget],
                "platforms": self._platforms(),
                "representations": [r.value for r in Representation],
                "resources": [r.value for r in Resource],
                "seconds_per_design": SECONDS_PER_DESIGN,
            }
        return {**self._options, "search_runs": runs.search_runs(self.results)}

    # ------------------------------------------------------------ campaigns
    def _intake(self, body: Any) -> tuple[Intake, list[str]]:
        try:
            intake = Intake.model_validate(body)
        except ValidationError as exc:
            errors = "; ".join(
                f"{'.'.join(map(str, e['loc'])) or 'form'}: {e['msg']}" for e in exc.errors()
            )
            raise HttpError(HTTPStatus.BAD_REQUEST, errors) from exc
        preset = next(p for p in self.options()["presets"] if p["name"] == intake.preset)
        try:
            overrides = campaign_overrides(
                intake,
                results=self.results,
                platforms=[p["key"] for p in self.options()["platforms"]],
                preset_screen=preset["screen_overrides"],
            )
        except IntakeError as exc:
            raise HttpError(HTTPStatus.BAD_REQUEST, str(exc)) from exc
        return intake, campaign_argv(intake, overrides, self.profile)

    def preview(self, body: Any) -> dict[str, Any]:
        intake, argv = self._intake(body)
        designs = (intake.population or 0) * ((intake.generations or 0) + 1)
        return {"command": display_command(argv), "designs": designs}

    def start(self, body: Any) -> Job:
        intake, argv = self._intake(body)
        env = {**os.environ, "ALPHAQCHIP_RESULTS": str(self.results), "PYTHONUNBUFFERED": "1"}
        try:
            return self.jobs.start(
                argv,
                display_command(argv),
                intake.model_dump(mode="json"),
                cwd=self.repo_root,
                env=env,
            )
        except BusyError as exc:
            raise HttpError(HTTPStatus.CONFLICT, str(exc)) from exc

    def job(self, job: Job) -> dict[str, Any]:
        data = asdict(job)
        data.pop("argv", None)
        data["log"] = self.jobs.log_tail(job.id)
        data["log"]["lines"] = [redact_environment(line) for line in data["log"]["lines"]]
        return data

    # ------------------------------------------------------------ decision engine
    @property
    def environment(self) -> Environment:
        with self._probing:
            if self._environment is None:
                self._environment = probe()
            return self._environment

    def prewarm(self) -> None:
        """Probe this machine and run the planner's micro-benchmarks before the first page
        asks for them (about 3 s on a laptop), so the first view opens with its plan."""
        try:
            for workload in WORKLOADS.values():
                fabric_plan(workload, None, self.environment, "classical")
        except Exception:  # best effort: the first request measures instead
            pass

    def engine_catalog(self) -> dict[str, Any]:
        return {
            "usecases": [u.spec() for u in USECASES.values()],
            "environment": self.environment.to_dict(),
            "representations": [r.value for r in Representation],
            "resources": [r.value for r in Resource],
            "calibrations": calibrations(),
        }

    def _usecase(self, body: Any) -> Any:
        if not isinstance(body, dict):
            raise HttpError(HTTPStatus.BAD_REQUEST, "body must be an object")
        usecase = USECASES.get(str(body.get("usecase", "")))
        if usecase is None:
            raise HttpError(HTTPStatus.NOT_FOUND, "unknown use case")
        params = body.get("params") or {}
        if not isinstance(params, dict):
            raise HttpError(HTTPStatus.BAD_REQUEST, "params must be an object")
        return usecase, params

    def engine_decide(self, body: Any) -> dict[str, Any]:
        usecase, params = self._usecase(body)
        try:
            return make_decision(usecase, params, self.environment).to_dict()
        except RequestError as exc:
            raise HttpError(HTTPStatus.BAD_REQUEST, str(exc)) from exc

    def engine_run(self, body: Any) -> dict[str, Any]:
        usecase, params = self._usecase(body)
        route_id = body.get("route")
        if route_id is not None and not isinstance(route_id, str):
            raise HttpError(HTTPStatus.BAD_REQUEST, "route must be a string")
        try:
            decision = make_decision(usecase, params, self.environment)
            route = runnable_route(decision, route_id)
            run = self.engine_runs.start(usecase, decision, route, self.environment)
        except RequestError as exc:
            raise HttpError(HTTPStatus.BAD_REQUEST, str(exc)) from exc
        except EngineBusyError as exc:
            raise HttpError(HTTPStatus.CONFLICT, str(exc)) from exc
        return asdict(run)

    # ------------------------------------------------------------ TSGP Fabric
    def fabric_catalog(self) -> dict[str, Any]:
        return {
            "packs": PACKS,
            "workloads": [w.spec() for w in WORKLOADS.values()],
            "kernel_benchmarks": [u.spec() for u in USECASES.values() if u.domain == "compute"],
            "capabilities": [c.to_dict() for c in capabilities(self.environment)],
            "posture": posture(self.fabric_runs),
            "audit": self.fabric_runs.audit.verify(),
            "requirements": len(self.fabric_runs.requirements.all()),
            "modes": list(MODES),
        }

    def _workload(self, body: Any) -> tuple[Any, dict[str, Any], str]:
        if not isinstance(body, dict):
            raise HttpError(HTTPStatus.BAD_REQUEST, "body must be an object")
        workload = WORKLOADS.get(str(body.get("workload", "")))
        if workload is None:
            raise HttpError(HTTPStatus.NOT_FOUND, "unknown workload")
        params = body.get("params") or {}
        if not isinstance(params, dict):
            raise HttpError(HTTPStatus.BAD_REQUEST, "params must be an object")
        return workload, params, str(body.get("mode", "classical"))

    def fabric_plan(self, body: Any) -> dict[str, Any]:
        workload, params, mode = self._workload(body)
        try:
            return fabric_plan(workload, params, self.environment, mode).to_dict()
        except RequestError as exc:
            raise HttpError(HTTPStatus.BAD_REQUEST, str(exc)) from exc

    def fabric_run(self, body: Any) -> dict[str, Any]:
        workload, params, mode = self._workload(body)
        try:
            execution_plan = fabric_plan(workload, params, self.environment, mode)
            run = self.fabric_runs.start(workload, execution_plan, self.environment)
        except RequestError as exc:
            raise HttpError(HTTPStatus.BAD_REQUEST, str(exc)) from exc
        except RuntimeError as exc:
            raise HttpError(HTTPStatus.CONFLICT, str(exc)) from exc
        return asdict(run)

    # ------------------------------------------------------------ cluster scripts
    def job_script(self, run_id: str, resolver: str) -> dict[str, Any]:
        from alphaqchip.hpc.slurm import render_sbatch

        summary = runs.load_campaign(self.results, run_id)
        task = next((t for t in summary.get("tasks", []) if t.get("resolver") == resolver), None)
        if task is None:
            raise HttpError(HTTPStatus.NOT_FOUND, f"no task {resolver!r} in {run_id}")
        known = {r.name: r.experiment for r in RESOLVERS}
        experiment = task.get("experiment") or known.get(resolver, "")
        if not experiment:
            raise HttpError(HTTPStatus.BAD_REQUEST, f"task {resolver!r} has no cluster job")
        cfg, _ = load_config([f"experiment={experiment}"], self.profile, self.config_dir)
        assert cfg.experiment is not None
        source = f"alphaqchip --profile hpc slurm-generate experiment={experiment}"
        script = render_sbatch(cfg.slurm, source=source)
        path = self.results / "ui" / "scripts" / run_id / f"{experiment}.sbatch"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(script)
        return {
            "experiment": experiment,
            "status": cfg.experiment.status,
            "notes": list(cfg.experiment.notes),
            "path": str(path),
            "script": script,
            "submit": f"sbatch {shlex.quote(str(path))}",
            "submitted": False,
        }


ROUTES: list[tuple[str, re.Pattern[str], str]] = [
    ("GET", re.compile(r"^/api/options$"), "options"),
    ("POST", re.compile(r"^/api/campaigns/preview$"), "preview"),
    ("POST", re.compile(r"^/api/campaigns$"), "start"),
    ("GET", re.compile(r"^/api/campaigns$"), "campaigns"),
    ("GET", re.compile(r"^/api/jobs$"), "jobs"),
    ("GET", re.compile(r"^/api/jobs/(?P<job>[0-9TZ-]+-[0-9a-f]+)$"), "job"),
    ("POST", re.compile(r"^/api/jobs/(?P<job>[0-9TZ-]+-[0-9a-f]+)/cancel$"), "cancel"),
    ("GET", re.compile(r"^/api/runs/(?P<run>[A-Za-z0-9_-]+)$"), "run"),
    ("GET", re.compile(r"^/api/runs/(?P<run>[A-Za-z0-9_-]+)/dossiers/(?P<n>\d{1,3})$"), "dossier"),
    (
        "POST",
        re.compile(r"^/api/runs/(?P<run>[A-Za-z0-9_-]+)/tasks/(?P<resolver>[a-z_]+)/script$"),
        "script",
    ),
    ("GET", re.compile(r"^/api/engine/catalog$"), "engine_catalog"),
    ("POST", re.compile(r"^/api/engine/decide$"), "engine_decide"),
    ("POST", re.compile(r"^/api/engine/runs$"), "engine_start"),
    ("GET", re.compile(r"^/api/engine/runs$"), "engine_runs"),
    ("GET", re.compile(r"^/api/engine/runs/(?P<run>\d{8}T\d{6}Z-[0-9a-f]{6})$"), "engine_run"),
    ("GET", re.compile(r"^/api/fabric/catalog$"), "fabric_catalog"),
    ("POST", re.compile(r"^/api/fabric/plan$"), "fabric_plan"),
    ("POST", re.compile(r"^/api/fabric/runs$"), "fabric_start"),
    ("GET", re.compile(r"^/api/fabric/runs$"), "fabric_runs"),
    ("GET", re.compile(r"^/api/fabric/runs/(?P<run>\d{8}T\d{6}Z-[0-9a-f]{6})$"), "fabric_run"),
    ("GET", re.compile(r"^/api/fabric/requirements$"), "fabric_requirements"),
    ("GET", re.compile(r"^/api/fabric/audit$"), "fabric_audit"),
]


class UiServer(ThreadingHTTPServer):
    daemon_threads = True

    def __init__(self, address: tuple[str, int], app: App) -> None:
        super().__init__(address, Handler)
        self.app = app
        app.port = self.server_address[1]


class Handler(BaseHTTPRequestHandler):
    server: UiServer
    server_version = "AlphaQChipUI"
    sys_version = ""

    def log_message(self, format: str, *args: Any) -> None:  # stdlib signature
        return  # quiet: the page shows what matters

    # ------------------------------------------------------------ plumbing
    def _allowed_hosts(self) -> set[str]:
        port = self.server.app.port
        return {f"127.0.0.1:{port}", f"localhost:{port}", f"[::1]:{port}"}

    def _send(self, status: HTTPStatus, body: bytes, content_type: str) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Security-Policy", CSP)
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Frame-Options", "DENY")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, status: HTTPStatus, obj: Any) -> None:
        body = json.dumps(_finite(obj), allow_nan=False).encode()
        self._send(status, body, "application/json")

    def _body(self) -> Any:
        try:
            length = int(self.headers.get("Content-Length", "0"))
        except ValueError as exc:
            raise HttpError(HTTPStatus.BAD_REQUEST, "bad Content-Length") from exc
        if length > MAX_BODY:
            raise HttpError(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, "request too large")
        raw = self.rfile.read(length) if length else b"{}"
        try:
            return json.loads(raw or b"{}")
        except json.JSONDecodeError as exc:
            raise HttpError(HTTPStatus.BAD_REQUEST, "body is not JSON") from exc

    def do_GET(self) -> None:
        self._dispatch("GET")

    def do_POST(self) -> None:
        self._dispatch("POST")

    def _dispatch(self, method: str) -> None:
        app = self.server.app
        try:
            if self.headers.get("Host", "") not in self._allowed_hosts():
                raise HttpError(HTTPStatus.FORBIDDEN, "host not allowed")
            path = urlsplit(self.path).path
            if method == "GET" and path in ("/", "/index.html"):
                return self._index()
            if method == "GET" and path.startswith("/static/"):
                return self._static(path.removeprefix("/static/"))
            if not path.startswith("/api/"):
                raise HttpError(HTTPStatus.NOT_FOUND, "not found")
            token = self.headers.get("X-AQC-Token", "")
            if not hmac.compare_digest(token.encode(), app.token.encode()):
                raise HttpError(HTTPStatus.FORBIDDEN, "missing or wrong token")
            origin = self.headers.get("Origin")
            origins = {f"http://{h}" for h in self._allowed_hosts()}
            if method == "POST" and origin is not None and origin not in origins:
                raise HttpError(HTTPStatus.FORBIDDEN, "foreign origin")
            for verb, pattern, name in ROUTES:
                match = pattern.match(path)
                if verb == method and match:
                    status, payload = getattr(self, f"_api_{name}")(**match.groupdict())
                    return self._json(status, payload)
            raise HttpError(HTTPStatus.NOT_FOUND, "no such endpoint")
        except HttpError as exc:
            self._json(exc.status, {"error": exc.message})
        except runs.NotFoundError as exc:
            self._json(HTTPStatus.NOT_FOUND, {"error": str(exc)})
        except Exception as exc:  # the page shows the error; secrets are redacted
            message = redact_environment(f"{type(exc).__name__}: {exc}")[:500]
            self._json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": message})

    # ------------------------------------------------------------ static
    def _index(self) -> None:
        page = resources.files("alphaqchip.ui").joinpath("static/index.html").read_text()
        body = page.replace("__AQC_TOKEN__", self.server.app.token).encode()
        self._send(HTTPStatus.OK, body, "text/html; charset=utf-8")

    def _static(self, name: str) -> None:
        if name not in STATIC:
            raise HttpError(HTTPStatus.NOT_FOUND, "not found")
        body = resources.files("alphaqchip.ui").joinpath(f"static/{name}").read_bytes()
        self._send(HTTPStatus.OK, body, STATIC[name])

    # ------------------------------------------------------------ api
    def _api_options(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, self.server.app.options()

    def _api_preview(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, self.server.app.preview(self._body())

    def _api_start(self) -> tuple[HTTPStatus, Any]:
        app = self.server.app
        return HTTPStatus.CREATED, app.job(app.start(self._body()))

    def _api_campaigns(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, runs.list_campaigns(self.server.app.results)

    def _api_jobs(self) -> tuple[HTTPStatus, Any]:
        app = self.server.app
        return HTTPStatus.OK, [app.job(j) for j in app.jobs.recent()]

    def _api_job(self, job: str) -> tuple[HTTPStatus, Any]:
        app = self.server.app
        found = app.jobs.get(job)
        if found is None:
            raise HttpError(HTTPStatus.NOT_FOUND, f"no job {job}")
        return HTTPStatus.OK, app.job(found)

    def _api_cancel(self, job: str) -> tuple[HTTPStatus, Any]:
        app = self.server.app
        try:
            return HTTPStatus.OK, app.job(app.jobs.cancel(job))
        except KeyError as exc:
            raise HttpError(HTTPStatus.NOT_FOUND, f"no job {job}") from exc

    def _api_run(self, run: str) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, runs.load_campaign(self.server.app.results, run)

    def _api_dossier(self, run: str, n: str) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, runs.load_dossier(self.server.app.results, run, int(n))

    def _api_script(self, run: str, resolver: str) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.CREATED, self.server.app.job_script(run, resolver)

    def _api_engine_catalog(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, self.server.app.engine_catalog()

    def _api_engine_decide(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, self.server.app.engine_decide(self._body())

    def _api_engine_start(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.CREATED, self.server.app.engine_run(self._body())

    def _api_engine_runs(self) -> tuple[HTTPStatus, Any]:
        recent = self.server.app.engine_runs.recent()
        return HTTPStatus.OK, [
            {k: v for k, v in asdict(r).items() if k != "decision"} for r in recent
        ]

    def _api_fabric_catalog(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, self.server.app.fabric_catalog()

    def _api_fabric_plan(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, self.server.app.fabric_plan(self._body())

    def _api_fabric_start(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.CREATED, self.server.app.fabric_run(self._body())

    def _api_fabric_runs(self) -> tuple[HTTPStatus, Any]:
        recent = self.server.app.fabric_runs.recent()
        return HTTPStatus.OK, [
            {
                **{k: v for k, v in asdict(r).items() if k not in ("plan", "result")},
                "verdict": r.result.get("verdict"),
                "metrics": r.result.get("metrics", {}),
            }
            for r in recent
        ]

    def _api_fabric_run(self, run: str) -> tuple[HTTPStatus, Any]:
        found = self.server.app.fabric_runs.get(run)
        if found is None:
            raise HttpError(HTTPStatus.NOT_FOUND, f"no workload run {run}")
        return HTTPStatus.OK, asdict(found)

    def _api_fabric_requirements(self) -> tuple[HTTPStatus, Any]:
        return HTTPStatus.OK, self.server.app.fabric_runs.requirements.all()

    def _api_fabric_audit(self) -> tuple[HTTPStatus, Any]:
        audit = self.server.app.fabric_runs.audit
        entries = []
        if audit.path.is_file():
            for line in audit.path.read_text().splitlines()[-20:]:
                try:
                    entries.append(json.loads(line))
                except json.JSONDecodeError:  # a damaged line: verification reports it
                    entries.append({"event": "unreadable entry"})
        return HTTPStatus.OK, {"verification": audit.verify(), "latest": entries[::-1]}

    def _api_engine_run(self, run: str) -> tuple[HTTPStatus, Any]:
        found = self.server.app.engine_runs.get(run)
        if found is None:
            raise HttpError(HTTPStatus.NOT_FOUND, f"no engine run {run}")
        return HTTPStatus.OK, asdict(found)


def make_server(app: App, host: str = "127.0.0.1", port: int = 8765) -> UiServer:
    if host not in LOOPBACK:
        raise ValueError(f"the UI serves this machine only (host must be one of {LOOPBACK})")
    return UiServer((host, port), app)


def serve(
    results: Path,
    *,
    port: int = 8765,
    host: str = "127.0.0.1",
    open_browser: bool = True,
    profile: str = "local",
    config_dir: str | None = None,
) -> None:
    app = App(results, profile=profile, config_dir=config_dir)
    server = make_server(app, host, port)
    shown = "localhost" if host == "localhost" else host
    url = f"http://{shown}:{app.port}/"
    print(f"AlphaQChip UI on {url} (results: {app.results}); Ctrl+C stops it", flush=True)
    threading.Thread(target=app.prewarm, name="prewarm", daemon=True).start()
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
