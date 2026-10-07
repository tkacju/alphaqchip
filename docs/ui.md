# Local UI: campaign intake, workload plan, evidence

```bash
alphaqchip ui                      # http://127.0.0.1:8765/ opens in the browser; Ctrl+C stops it
alphaqchip ui --port 0 --no-browser
```

The UI is a thin layer over `alphaqchip campaign` (`docs/discovery.md`). Every
campaign it starts is an ordinary CLI run with an ordinary run directory, so a
laptop, a cluster and the UI all produce the same records.

## Views

**TSGP Fabric** (the first view, `docs/fabric.md`) is built for analysts and decision
makers. A header names the workload and shows trust badges from the live posture checks.
Three tabs follow.

- **Analysis**:
  - a one-row scenario: users, log window, and compute (*Classical*, *+ Quantum test* or
    *CPU vs GPU*), with one *Analyse* button and a one-line plan;
  - a step tracker while the run executes;
  - then the briefing: the number of incidents, one card per incident with ATT&CK chips
    and a plain-language timeline, exercise scoring with an optional answer key, and
    *Where it ran*;
  - the execution plan, the steps as executed, the quantum path, the recognition
    rules, the hardware requirements and provenance, in a drawer on request;
  - *Print briefing*, which prints without the controls.
- **Platform**:
  - the architecture strip;
  - the workload packs;
  - the compute backends;
  - the security posture;
  - the audit log;
  - the hardware-requirements registry.
- **Run history**: every run; opening one shows its briefing with its scenario.

**Kernel benchmarks** (`docs/engine.md`) shows the resource strip of this machine, a
catalogue of single kernels (processor design, compute), a request form, the decision
with its rationale, the full table of routes (status, estimate, evidence, reason), the
run result and recent runs.

**New campaign (intake)** has five sections and a command preview:

1. **Question**: the preset, the optimisation target and the operating temperature.
   - smoke: a one-minute check of the whole chain;
   - room_temperature: all platforms;
   - real_data: only the platforms with sourced physics.
2. **Screen**: population, generations, Monte Carlo samples, workers. The form
   estimates the number of designs and the time on this machine.
3. **Resources**: what the workload planner may route work to.
   - CPU (always);
   - GPU: auto / yes / no;
   - HPC: when a cluster is available, cluster tasks become job scripts to submit;
   - accelerator and QPUs: shown, but nothing can run there yet;
   - lab / literature: gaps no computation closes are listed as data needs.
4. **Finalists**: how many, how many per role assignment, Pareto fronts or one
   ranking, the samples per finalist, and an optional platform filter that marks
   sourced and toy platforms.
5. **Action**: run (screen, dossiers and local resolvers) or plan only.
   Optionally, an earlier screen can be reused instead of screening again.

The launch bar shows the exact command before anything runs.

**Campaigns** lists the jobs (live log and cancel) and every campaign run in the
results directory: evaluations, unique designs, feasible designs, finalists, the best
circuit threshold scale, and whether the run contains toy inputs.

**One campaign** has three tabs:

- **Workload plan**: the TSGP diagram, live.
  - A flow strip shows data, problem extraction (open aspects of the finalists),
    representation, workload planner (tasks by status) and resources.
  - Below it is a grid of representations (rows) by resources (columns). Each task
    is a card coloured by status:
    - runs here;
    - job to submit;
    - needs a cluster or GPU;
    - needs data;
    - no backend yet;
    - unavailable here.
  - A card opens its details: the gaps it closes, its cost, its command, and the
    result for each design.
  - Cluster tasks offer **Write the job script**. It writes
    `<results>/ui/scripts/<run>/<experiment>.sbatch` and shows the `sbatch` command.
    **Nothing is submitted.**
- **Evidence**: the finalists by Pareto front, with:
  - p_eff / threshold under the toy law;
  - the circuit-level threshold scale;
  - the best-lattice result;
  - the 13C-bath T2;
  - the evidence score.

  A row opens the design's dossier: every aspect by layer, its status (sourced,
  computed, design, heuristic, toy, missing), its value and source, and the
  escalation results. The data needs show how many finalists each gap affects.
- **Report**: `report.md` of the run.

A plan-only campaign offers **Run the escalation on this screen**. It starts a
`campaign run` that reuses the screen.

## Security model

The UI serves one local user, but the browser also visits other sites:

- it binds to 127.0.0.1 only; other hosts are refused at start;
- the Host header must name this server, which blocks DNS rebinding;
- every API call carries a session token. The token is embedded in the page, and
  other origins cannot read the page;
- a POST with a foreign Origin header is rejected;
- a strict Content-Security-Policy applies: no inline script and no external
  resources;
- data reaches the page as text only (`textContent`);
- campaigns run from an argument list built from whitelisted values:
  - presets, targets and platform keys are whitelisted;
  - numbers are bounded;
  - reused runs must be search runs under `<results>/runs`.

  There is no shell and no free-form override;
- run ids are checked against a pattern and resolved inside `<results>/runs`;
- only one campaign runs at a time, because a large screen can take most of a
  laptop's memory. Cancel stops the campaign and its workers.

Tests: `tests/unit/test_ui.py`, `tests/unit/test_fabric.py`.

## Files

| file | role |
|---|---|
| `src/alphaqchip/ui/intake.py` | the form's model, its validation, the CLI call it becomes |
| `src/alphaqchip/ui/jobs.py` | campaign subprocesses: log, status, run directory, cancel, `jobs.json` |
| `src/alphaqchip/ui/runs.py` | the run index and readers for `campaign.json` and `dossiers/NN.json` |
| `src/alphaqchip/ui/server.py` | standard-library HTTP server, JSON API, security checks |
| `src/alphaqchip/ui/static/` | one page (HTML, CSS, JS); no build step, no CDN |

The API is JSON (`GET /api/options`, `POST /api/campaigns`, `GET /api/runs/<id>`, ...;
see the docstring of `server.py`). The vocabulary (representations, resources,
statuses) is the planner's, which is not specific to qubits, so the page can move into
a platform product later (`outputs/2026-10-07_quantum-palantir-scope.md` in the
project folder).
