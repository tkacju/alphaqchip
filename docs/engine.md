# TSGP decision engine

```bash
alphaqchip ui            # Decision engine is the first view: http://127.0.0.1:8765/#/engine
```

A request goes through the TSGP chain, from data to resources:

```
request -> problem extraction -> representation -> workload planner (routes) -> decision -> run
```

**Problem extraction** works out the size and features of the request.

**Representation** is one of the TSGP diagram's categories:
- AI;
- graph;
- linear algebra;
- optimisation;
- simulation;
- differential equations;
- quantum Hamiltonian;
- data acquisition.

**Routes**: the planner lists one route per method and resource across the full resource
vocabulary:
- CPU, GPU, HPC;
- specialised accelerator;
- external QPU, TSGP QPU;
- lab or literature.

Each route records its status, estimated time and quality, and the evidence behind the
estimate:
- *measured here*: micro-benchmarks on this machine;
- *literature*: with a citation;
- *stated model*: the model is written out.

**Decision**: the engine chooses one route and explains why it rejected the others. The
**run** executes the chosen route and records the full decision with the result under
`<results>/engine/runs/`.

## Rules

1. **Classical first.**
   - A route on a QPU is eligible only after it passes an acceptance test against the
     classical baseline on a matched budget. None has, so none is chosen today.
   - This follows the TSGP rule from the business plan: classical baselines first, and
     quantum only under matched budgets and acceptance tests.
2. **Emulation is labelled.**
   - An emulated QPU route is a classical simulation. It is never chosen automatically.
   - It runs only as a demonstration, under an "Emulation: not a QPU result" banner.
   - It is refused where it would mislead, as with randomness.
3. **Measure, don't assume.**
   - CPU and GPU estimates come from timed runs on this machine plus a stated scaling
     law.
   - On the Apple M3 used here, the CPU wins small problems and the GPU wins large ones,
     at sizes that only measurement reveals.
4. **Estimates are not executions.**
   - Shor and Grover resource estimates carry their hardware assumptions and citations.
   - The crypto service assesses risk; it attacks no keys.
5. **Secrets stay out of records.**
   - Key material is never stored or shown, only a SHA-256 fingerprint and test
     statistics.
6. **Bounded requests.**
   - Every run finishes in seconds on a laptop.
   - Larger work is routed to HPC as a job, or refused with the reason.

## Use cases

| domain | use case | representation | what it demonstrates |
|---|---|---|---|
| processor | room-temperature qubit processor design | simulation | multi-stage routing; opens the AlphaQChip campaign (`docs/discovery.md`) |
| security | quantum-safe crypto assessment | simulation | sourced Shor/Grover estimates, Mosca's test, the NIST transition; executing Shor is infeasible |
| security | key material: entropy source | data acquisition | CSPRNG with SP 800-22 health tests; requiring quantum entropy leads to an honest refusal; an emulated QPU is refused |
| security | anomaly detection on network telemetry | graph / AI | unsupervised autoencoder; routed to the GPU once the model is wide enough |
| compute | MaxCut on a random graph | optimisation | exhaustive search and annealing vs QAOA; an emulated-QPU demonstration with an acceptance test |
| compute | dense linear system | linear algebra | LAPACK vs GPU by measurement; HHL is infeasible |

Inputs marked synthetic are generated for the demonstration (TOY).

## Measured routing (Apple M3, 8 cores, 8 GB, 2026-10-07)

| request | engine's choice | measured |
|---|---|---|
| linear system n = 256 (float32) | CPU (est. 0.3 ms vs GPU 3.5 ms) | GPU launch overhead dominates |
| linear system n = 4096 (float32) | GPU (est. 120 ms vs CPU 442 ms) | GPU 118 ms (387 GFLOP/s), CPU 359 ms (128 GFLOP/s) |
| linear system, float64 | CPU | Metal has no float64 |
| anomaly detection, width 256 | CPU (est. 166 ms vs GPU 258 ms) | small batches favour the CPU |
| anomaly detection, width 1024 | GPU (est. 0.54 s vs CPU 0.76 s) | GPU 0.54 s, CPU 0.74 s, ROC AUC 1.000 on both |
| MaxCut, annealing (n = 128, 4,096 chains) | CPU (est. 1.4 s vs GPU 6.7 s) | per-step launch overhead on the GPU |
| MaxCut n = 16, QAOA depth 2 (emulated) | not eligible (demonstration only) | ⟨C⟩/C* = 0.83, P(optimum) = 1 %; the exhaustive optimum takes milliseconds; acceptance test not passed |

## Demo script (about 10 minutes)

1. **Resources.** Open the Decision engine. The strip shows what exists:
   - CPU and GPU are real;
   - no cluster, no external QPU connector, no TSGP QPU backend;
   - the QPU emulator is marked classical.
2. **Quantum-safe crypto.** Choose RSA-2048 with a shelf life of 10, a migration time
   of 5 and 12 years to a cryptanalytic quantum computer. Run it.
   - The verdict is *at risk*, with Gidney's 2025 estimate (fewer than one million noisy
     qubits, under a week) and its assumptions.
   - Switch to ML-KEM-768: *not broken*.
   - Point at the QPU row: *infeasible: an estimate is not an execution*.
3. **Key material.** Run it: three SP 800-22 tests pass, and only a fingerprint is
   shown.
   - Tick *Require quantum entropy*. The engine refuses: there is no quantum source,
     and the emulated QPU is refused because it would replay a pseudo-random generator.
4. **Anomaly detection.** At width 256 the engine picks the CPU. Change the width to
   1024 and it re-decides for the GPU. Run it: ROC AUC about 1 on the synthetic
   telemetry.
5. **Linear system.** At n = 256 the CPU wins; at n = 4096 the GPU wins. Run it and
   compare the measured time with the estimate.
6. **MaxCut.** At n = 16 a classical route is chosen.
   - Press *Run as demonstration* on the emulated QAOA row.
   - The red banner says it is a classical simulation.
   - The acceptance-test line shows why the engine does not route this problem to a
     QPU today.
7. **Processor design.** Open the campaign intake (real data only), or open an earlier
   campaign: its workload plan is the same diagram, applied to qubit architectures.

## Adding a use case

A use case is a class in `src/alphaqchip/engine/usecases/` with these members:
- `id`, `domain`, `title`, `summary`, `representation`;
- `params` (typed and bounded);
- `profile()`: problem extraction;
- `routes()`: one `Route` per method and resource, with status, estimate, evidence and
  citation;
- `run()`: executes a runnable route and returns a JSON-safe result. Never put secrets
  in it.

Register the class in `usecases/__init__.py`. Then add tests that run the decision and
every runnable route with small parameters (`tests/unit/test_engine.py`).

## API

All endpoints are JSON, require the UI's session token, and serve 127.0.0.1 only
(`docs/ui.md`):

- `GET /api/engine/catalog`: use cases, this machine's resources and the planner
  vocabulary;
- `POST /api/engine/decide {usecase, params}`: the decision (routes, estimates,
  reasons, rationale);
- `POST /api/engine/runs {usecase, params, route?}`: runs the chosen route, another
  eligible route, or an emulated-QPU route as a demonstration. Unavailable, blocked and
  refused routes never run;
- `GET /api/engine/runs`, `GET /api/engine/runs/<id>`: run records with the full
  decision.

One run executes at a time.
