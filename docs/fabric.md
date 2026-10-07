# TSGP Fabric v0 and the Cyber / intelligence pack

```bash
alphaqchip ui            # TSGP Fabric is the first view: http://127.0.0.1:8765/#/fabric
```

TSGP Fabric is the software layer described in *TSGP Hybrid Compute Fabric: Developer
Architecture & Classiq Integration Strategy* (`TSGP 1.0/` in the project folder). In
its words: real workload, then TSGP decomposition, then the best current compute, then
the quantum partner layer where useful, then the TSGP QPU.

This repository implements the strategy's P0 and P1 scope on one machine:
- the Workload IR;
- the planner v0;
- the provider interface;
- the benchmark harness;
- provenance, an audit log and a hardware-requirements registry.

It ships one workload pack end to end, **Cyber / intelligence**, which provides TSGP's
security services. The Chemistry / materials pack is the AlphaQChip campaign
(`docs/discovery.md`). The Sensors / physics pack is planned.

## From the strategy to the code

| strategy item | here | status |
|---|---|---|
| Workload IR (4.2): objective, inputs, constraints, targets, security | `engine/fabric.py`: `Workload`, `Kernel`, `Criterion`, `Workload.spec()` | done |
| `BackendCapability` (5) | `engine/providers.py`: `capabilities(env)` | done: CPU, GPU, HPC, accelerator, 3 QPU providers |
| `ExecutionPlan` (5) | `fabric.plan()`: per kernel the selected backend, fallback, baseline, every route with its reason, rationale | done |
| Planner v0 (4.3, 14): deterministic, classical first, can decide *do not use quantum* | `fabric.plan()` over `engine/core.decide()` | done |
| Provider interface (4.5, 5): `get_capabilities`, `estimate_resources`, `compile_or_synthesize`, `execute`, `get_result`, `submit_problem` | `providers.QuantumProvider` | done |
| Classiq as the preferred quantum layer (3) | `ClassiqProvider` | stub: says *not configured*; the exchanged artifacts are open decision 14 |
| TSGP QPU backend (4.6, P4) | `TSGPProvider` | stub: *no hardware yet* |
| Graceful fallback (13) | `fabric.execute()`: a failing backend falls back to the CPU; an unavailable or inferior QPU path leaves the classical result in place | done, tested |
| Benchmark harness (4.4), P0 exit: the same workload on two or more classical backends, reproducible | *benchmark* mode; per-kernel output digests | done: CPU and Apple GPU agree (rank ρ = 1.0, top-20 overlap = 1.0); repeated runs give identical digests |
| Provenance (4.7) | input digest, per-kernel output digests, code commit, library versions, device, parameters | done |
| Immutable audit logs (8) | `AuditLog`: append-only JSON lines, each entry carrying the hash of the previous one | partial: tamper-evident, not immutable (unsigned and not anchored outside the machine) |
| Hardware requirements (6, P3) | `Requirements`: rows per run, queryable by the hardware team | done for logical qubits, layers, gate counts, error budget, connectivity; gate set, decoder latency, I/O and control are not derived yet |
| Workload packs (7) | `engine/packs/` | Cyber active; Materials = the AlphaQChip campaign; Sensors planned |
| Sovereign deployment (8) | `fabric.posture()`, shown in the UI | 4 met, 3 partial, 2 not yet (below) |
| Appendix A demo: the same workload routed classical-only and hybrid/quantum | UI modes *classical* and *hybrid* | done |
| Thin UI, deep engine (13) | one static page over a JSON API | done |

## Decision rules

These are the strategy's developer decision rules (section 13), as code:

1. **Classical first.**
   - Every kernel has a classical baseline (the CPU).
   - A QPU route is eligible only after it passes an acceptance test against that
     baseline at a matched budget. None has, so the planner states *do not use quantum*
     and gives each quantum route's reason.
2. **Backend-neutral contracts.**
   - Workloads talk to providers through the six calls.
   - No Classiq-specific detail reaches a workload.
3. **Emulation is labelled.**
   - The local QAOA emulator is a classical statevector simulation of at most 18
     qubits.
   - It runs only in *hybrid* mode, next to the baseline, and is labelled as emulation
     in the plan, the record and the UI.
4. **Measure everything.**
   - CPU and GPU estimates come from micro-benchmarks on this machine, scaled by a
     stated law.
   - Every run records measured time per kernel next to the estimate.
5. **Hardware feedback is a product output.** Every run writes hardware requirements
   for its quantum-candidate kernel.
6. **Graceful fallback.** A failing GPU kernel reruns on the CPU, and the record keeps
   the (redacted) reason. An unavailable provider is recorded as *not run*.
7. **Security is an architecture property.**
   - The server listens on 127.0.0.1 only, with a session token.
   - No outbound calls: a test runs the workload with sockets disabled.
   - Error text is redacted before it reaches records or the audit log: a test plants a
     credential-like environment value and checks every written file.

## The Cyber / intelligence pack: threat detection

**Input.** Synthetic security telemetry (TOY), generated from a seed:
- authentication, process and network logs in three formats, with about 0.2 %
  malformed lines;
- identifier aliases such as `CORP\anna.novak`, `ANNA.NOVAK` and
  `ws-0001.corp.local`;
- a threat feed of known-bad addresses that covers only part of the attack;
- external addresses from the RFC 5737 documentation ranges.

Two campaigns are injected, so detection can be scored against ground truth:
- **A**: password spraying from a rogue workstation, then lateral movement by the
  compromised account with admin tools;
- **B**: beaconing every 60 s to a command-and-control address the feed knows, then
  exfiltration to an address it does not.

**Kernels** (`engine/packs/cyber.py`):

| kernel | representation | backends | method |
|---|---|---|---|
| ingest | data acquisition | CPU | parse the three formats; count malformed lines instead of failing |
| entity resolution | graph / AI | CPU | canonical user, host and IP identities; accuracy against the alias truth |
| behavioural features | linear algebra | CPU | 12 counts per entity and hour (failures, spread, admin tools, remote logons, volume, peers, timing regularity, threat-feed contacts) plus the entity's role |
| anomaly scoring | graph / AI | CPU, GPU | peer-group rarity (−log10 of the empirical tail probability within users, workstations, servers or IPs) and an autoencoder trained on statistically normal rows only; row score = mean of the two percentiles; entity score = its worst hour |
| graph correlation | graph / AI | CPU, GPU | entity graph from the events; personalised PageRank from the anomaly scores; rank = spread + 0.2 × propagation |
| campaign partition | optimisation | CPU; QPU candidate | correlation clustering of the top k entities as a weighted MaxCut (QUBO, weights τ − similarity, τ = 0.2); exact search over all 2^k assignments as the baseline; QAOA through the provider interface in hybrid runs |

**Acceptance criteria**:
- entity resolution ≥ 0.99;
- precision of the k suspicious entities ≥ 0.6;
- every injected technique recovered;
- campaigns separated ≥ 0.9 (pair accuracy);
- end-to-end ≤ 120 s.

**Report.** The run produces:
- two incidents;
- the ranked entities, each with evidence such as "auth failures (as source host): 40
  at hour 10 (1 in 10,865 workstation hours)";
- the techniques found;
- the hardware requirements.

The synthetic truth is shown next to each entity, labelled as such.

### Measured (Apple M3, 8 cores, 8 GB, 2026-10-07; 800 users, 24 h, seed 2026, k = 16)

| mode | verdict | result |
|---|---|---|
| classical | accepted | resolution 1.0; precision 0.81 (13 of 16: the two campaigns have 13 entities, so 0.81 is the ceiling at k = 16); 4 of 4 techniques; separation 1.0; 1.5 s end to end |
| benchmark | accepted | GPU agrees with CPU: anomaly scores and propagation, rank ρ = 1.0, top-20 overlap = 1.0. The planner keeps the CPU: anomaly 256 ms vs 450 ms on the GPU at this size |
| hybrid | accepted, classical result adopted | emulated QAOA, depth 2, 16 qubits: most likely cut 5.58 vs the optimum 5.67, ⟨C⟩/C* = 0.49, P(optimum) = 0.13, 1.7 s; the exact classical search took 37 ms. Acceptance test: *not passed, lower quality* |

Smaller and larger configurations are also accepted:
- 200 users, seeds 1, 2 and 4;
- 300 users, seed 3;
- 1,500 users, seed 5.

Precision is between 0.75 and 0.81 at k = 16. The autoencoder gets a minimum of 150
optimiser steps, so small datasets are not undertrained.

**Hardware requirements** for the partition kernel. Stated model: one ZZ rotation per
edge and one X rotation per qubit per layer; the budget keeps the expected number of
gate errors below one.

| scale | logical qubits | layers | two-qubit gates | error budget per two-qubit gate |
|---|---|---|---|---|
| demo, 16 entities | 16 | 2 | 240 | 4.2e-3 |
| 200 entities (dense) | 200 | 3 | 59,700 | 1.7e-5 |
| 2,000 entities (dense) | 2,000 | 3 | 6.0e6 | 1.7e-7 |

Classical annealing handles these sizes in seconds. A quantum advantage would have to
be shown against it at a matched budget.

## Deployment posture (section 8), checked against the running system

| requirement | status |
|---|---|
| on-prem / local execution; cloud optional | met |
| no mandatory external telemetry; outbound access auditable | met (tested with sockets blocked) |
| offline / local models for AI components | met (trained per run; nothing downloaded) |
| data lineage and result provenance | met |
| immutable audit logs | partial: a hash chain, verified on every catalog request, that shows *broken* with the first bad entry; it is unsigned and not anchored outside the machine, so a writer with file access could rebuild it (next: signed entries or an external anchor) |
| reproducible builds, signed artifacts, SBOM, pinning | partial: versions recorded; no signing or SBOM |
| separate data, orchestration and hardware-control planes | partial: no hardware-control plane exists yet |
| RBAC / ABAC, tenant separation | not yet: one local user with a session token |
| crypto-agile transport and storage | not yet: loopback HTTP; storage unencrypted |

## Demo script (about 10 minutes)

1. **The platform.** Open TSGP Fabric. Walk the strip from left to right:
   - packs;
   - Workload IR;
   - planner;
   - runtime;
   - backends (3 of 7 available);
   - evidence.

   Then show the packs: Cyber is active, Materials opens the qubit campaign, Sensors is
   planned. Kernel benchmarks are the single-kernel routing demos (`docs/engine.md`).
2. **The workload.** *Threat detection on security telemetry*:
   - objective, inputs, targets and security constraints;
   - parameters.

   The plan appears on the right:
   - three kernels have one implementation;
   - anomaly scoring and graph correlation are measured on CPU and GPU;
   - the partition is a quantum candidate, and the planner says *do not use quantum*,
     with one reason per quantum route.
3. **Classical run.** Press *Run the classical plan*. You get:
   - the acceptance tiles;
   - two incidents, each matching one campaign;
   - all 4 techniques found;
   - ranked entities, each with evidence in plain words;
   - the kernels as executed, estimate vs measured;
   - hardware requirements and provenance.
4. **Benchmark run.** Switch to *Benchmark*. Anomaly scoring and propagation also run on
   the GPU, and the agreement column shows rank ρ = 1 and top-20 overlap = 1. The output
   digests are the same as in the classical run.
5. **Hybrid run.** Switch to *Hybrid*. The partition also runs as emulated QAOA through
   the provider interface. A red banner labels it as emulation. The acceptance line
   says why the classical result is kept.
6. **Partners and hardware.** In *Backend capabilities*:
   - Classiq is *not configured*;
   - the TSGP QPU has *no hardware yet*.

   Both sit behind the same six provider calls. When they exist, the same workload
   re-targets without changes to the pack.
7. **Evidence.** Show:
   - the deployment posture (met, partial, not yet), including why the audit log is
     only *partial*;
   - the audit log (chain verified);
   - the hardware-requirements registry that the hardware team would query.

## Adding a workload

A workload is a `Workload` subclass in a pack under `src/alphaqchip/engine/packs/`. It
declares:
- `id`, `pack`, `title`, `objective`, `summary`, `inputs_description`, `targets`,
  `security`;
- `params` (typed and bounded);
- `kernels`, each with a representation, a problem class, its dependencies, the
  backends it implements, and whether it is a quantum candidate;
- `acceptance` criteria over the report's metrics.

It then implements these methods:
- `inputs()`, `input_digest()`;
- `estimate()`: measured, per kernel and backend;
- `run_kernel()`: returns outputs and metrics. Outputs are digested, so keep timings
  out of them;
- `agreement()`: compares two backends' outputs;
- `quantum_problem()`, `quantum_acceptance()`;
- `report()`, `requirements()`.

Register it in `packs/__init__.py` and add tests to `tests/unit/test_fabric.py`.

## API

The API is JSON. Every call needs the UI session token, and the server is on 127.0.0.1
only (`docs/ui.md`):

- `GET /api/fabric/catalog`: packs, workloads, kernel benchmarks, backend capabilities,
  deployment posture, audit-chain status;
- `POST /api/fabric/plan {workload, params, mode}`: the execution plan. Mode is
  `classical`, `hybrid` or `benchmark`;
- `POST /api/fabric/runs {workload, params, mode}`: runs the plan, one run at a time;
- `GET /api/fabric/runs`, `GET /api/fabric/runs/<id>`: run records with the plan and
  the result;
- `GET /api/fabric/requirements`: the hardware-requirements registry;
- `GET /api/fabric/audit`: chain verification and the latest entries.

Records are written under `<results>/fabric/`:
- `runs/<id>.json`;
- `audit.jsonl`;
- `requirements.jsonl`.

## Open decisions (section 14), unchanged by this code

- the Classiq boundary: which artifacts are exchanged;
- Slurm or Kubernetes for HPC;
- the minimum QPU runtime interface;
- the TSGP prototype interface;
- the first customer classification level.

The provider interface here is the minimal one from Appendix A. It is shaped to change
once the Classiq API is mapped during technical diligence.
