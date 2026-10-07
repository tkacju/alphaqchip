# Software architecture

## Design principles

1. **Every number is an `Estimate`**: value + unit (pint-validated) +
   uncertainty (exact, normal, lognormal, uniform, empirical, *explicitly
   unknown*) + provenance (source type, fidelity, simulator/version, reference,
   measurement basis, conditions).
2. **Toy taint cannot be laundered.** Any output computed from a toy input, or
   by a toy model, is flagged `contains_toy`; reports, Parquet rows and plots
   carry `TOY / NOT EXPERIMENTAL DATA`.
3. **Fidelity is the weakest link.** A derived quantity inherits the lowest
   fidelity of its (non-neutral) inputs. Physical constants and design choices
   are neutral.
4. **Candidates are graphs**, not flat records, so hybrids are first class.
5. **Evaluators are swappable stages** ordered by capability tags; a
   higher-fidelity stage replaces a toy one without touching the rest.
6. **Optional dependencies stay optional**: the base install has no torch, no
   simulators and no GPU requirement.

## Data flow

```
configs/architecture/*.yaml ──► ArchitectureConfig ──► builder ──► Candidate (graph)
                                    ▲ overrides (search genome)
SearchSpace ── Genome ──────────────┘

Candidate ──► Pipeline (DAG of stages, one shared Monte Carlo context)
   prefilter ─► spin_physics ─► couplings ─► gates ─► cell_noise ─► surface_code ─► cost
              ─► scaling (10/100/1000 cells and logical qubits, laws, credible path)
              ▲ inputs sampled once per key (common random numbers per physical design)
   ──► CandidateEvaluation (outputs: Estimates; objectives; constraint outcomes;
                            feasible; P(feasible) per target; contains_toy;
                            min_fidelity; flags; stage diagnostics)

Evaluations ──► objectives (minimisation space) ──► constrained ranks, Pareto,
                P(non-dominated) from joint MC samples ──► reports, Parquet, plots

configs/common/targets.yaml: isolated_qubit | logical_qubit | scalable_architecture
  (objectives + constraint groups; a search optimises one, reports show all three)
```

## The candidate graph

A `Candidate` describes **one unit cell**:

| element | meaning |
|---|---|
| `materials` | what components are made of (`MaterialSpec` union over `kind`) |
| `components` | nodes: electron/nuclear spins, photons, transmons, detectors, couplers; each with optional spin + coherence data, a `max_operating_temperature` and an optional fixed `thermal_stage` |
| `couplings` | edges: hyperfine, dipolar, exchange, optical (heralded), microwave bus; `intercell=True` edges connect to the neighbouring cell |
| `operations` | gates, heralded entanglement, initialisation, readout; explicit numbers win over derived ones |
| `cell` | `QuantumCell`: which component holds the data and which operation sequences realise the QEC primitives (1q gate, 2q gate, measurement, reset) |
| integration, manufacturing, cost inputs, error budget, QEC spec | everything else the evaluators need |

`graph.tile(candidate, nx, ny)` resolves intercell edges into a chip-level
networkx graph (the object a placement/topology agent would act on);
`graph.features.graph_to_arrays` gives GNN-ready arrays; `graph.pyg.to_pyg`
converts to PyTorch Geometric when installed.

Hybrids are built from `Subsystem`s (`candidates.hybrid`). Each part is
namespaced (`f.e`, `v.e`), including references nested in property blocks such
as the spin-bath material, merged with collision checks, and then joined with
interface couplings and operations. The general form is the role-based builder
`heterogeneous_roles` (`docs/heterogeneous.md`): platforms from a library are
assigned to memory, processor, readout, initialisation, coupler and
interconnect roles. Every platform after the first becomes a `PartSpec`, so
yields multiply and costs add.

## Evaluators

Protocol (`evaluation.interfaces.Evaluator`): `name`, `version`, `fidelity`,
`is_toy`, `requires`/`provides` capability tags, `estimated_compute_cost()`,
`run(ctx)` (inside a pipeline) and `evaluate(candidate, upstream)` (stand-alone,
returns an `EvaluationResult` with Estimates).

With `physics.early_stop: true` (HPC profile) the pipeline stops after the
first stage that makes a hard constraint fail, so expensive stages are not run
for candidates already known to be infeasible.

## Search and learning

* `optimization.search_space`: mixed conditional genomes (family + variables
  addressing builder parameters by dotted path, tagged with design levels).
* `optimization.evolutionary.NSGA2`: constrained NSGA-II (Deb's rules),
  checkpointed every generation, exactly resumable. Before evaluation it
  redraws proposals that cannot be built (`search.proposal_tries`).
* Parallel evaluation: `search.workers=N` evaluates each generation in N
  processes (spawn). Each candidate's random draws depend only on its physics
  hash and the seed, so a run gives identical results for any N (tested).
  Scripts that start a search need an `if __name__ == "__main__":` guard.
* `optimization.bayesian.PoolMOBO`: ParEGO-style random Chebyshev
  scalarisation with bootstrap-ensemble surrogates and EI/LCB/uncertainty
  acquisition over a sampled pool.
* `workflows.active_learning`: generic loop with synchronous labellers (toy
  pipeline) and a queue labeller for asynchronous backends (DFT, NequIP data
  generation, experiments).
* `agents`: hierarchical design levels, policy/reward protocols, an episode
  environment and a random baseline policy.
* `layout` (placement level, needs torch): the AlphaChip-style layout agent.
  `netlist` builds a surface-code patch and the physics of a design from its
  evaluation; `proxy` is a batched torch proxy matching the pipeline formulas;
  `env` is the batched placement MDP; `model` holds the Edge-GNN and the conv
  policy; `train` runs PPO, checkpoints and pre-training; `baselines` holds
  the lattice, annealing, greedy and random layouts; `verify` feeds a layout
  back into the pipeline (common random numbers). `workflows.layout` drives
  it (`alphaqchip layout ...`), including designs taken from a search run.
  See `docs/layout_agent.md`.
* `dossier`: the registry of every aspect of an end-to-end evaluation (48 in 11
  layers) and their status for one design, read from the provenance graph,
  with the toy inputs or toy rules behind every gap (`docs/dossier.md`).
* `campaign` (discovery engine, `docs/discovery.md`): screen (a search or merged
  runs) -> selection from constrained Pareto fronts with per-class diversity ->
  dossiers -> `planner` (gaps -> resolvers, each with a representation and a
  resource: CPU, GPU, HPC, accelerator, external / TSGP QPU, lab) -> local
  resolvers run, the rest listed with their commands -> report.
* `engine`: TSGP Fabric and its routing core.
  - `core` (`docs/engine.md`) holds routes, the decision rule (classical first; QPU
    routes need a passed acceptance test; emulated QPU routes are demonstrations), the
    resource probe and the measurement cache; `usecases` are single-kernel plugins;
    `runs` records each decision with its result.
  - `fabric` (`docs/fabric.md`) holds the Workload IR (`Workload`, `Kernel`,
    `Criterion`), planner v0 (`plan` -> `ExecutionPlan`), the runtime (`execute`:
    fallback, benchmark comparisons, the hybrid quantum path), provenance, the
    hash-chained `AuditLog`, the `Requirements` registry and the deployment posture.
  - `providers` holds `BackendCapability` and the six-call quantum provider interface:
    a local QAOA emulator, Classiq (not configured) and the TSGP QPU (no hardware yet).
  - `packs` holds workload packs; `packs/cyber.py` is threat detection on synthetic
    security telemetry.
* `ui` (`docs/ui.md`): a standard-library HTTP server on 127.0.0.1 with one static
  page over campaign records (intake form -> CLI subprocess; workload-plan grid;
  evidence and dossiers); token, Host and Origin checks, strict CSP.

## Performance

Optimisations must not change results. `tests/unit/test_performance_equivalence.py`
compares each fast path with its reference form.
- Search candidates reuse validated parameters (`prepare_params`).
- Overrides re-validate only the branches on their paths; immutable
  sub-models are shared (`apply_overrides`).
- Output summaries are computed once per output, in one vectorised pass per
  stage (`EvaluationContext.estimates`, `to_estimates`).
- Identical derived provenances are reused within an evaluation.
- The optimal photon-count threshold has a closed form
  (`device.readout.optimal_threshold`).
- Scaling-law fits take all medians in one pass.

Laptop measurements (Apple M3, 256 samples):
- About 17 ms per evaluation, about 70 % of it in the scaling stage.
- About 1 ms per candidate build.
- The 64 x 40 heterogeneous search takes 83 s on one process (253 s before
  2026-10-06) and 55 s with 8 workers on a loaded laptop with 4 performance
  cores. On dedicated cluster cores the workers scale further.

## External databases

`databases/` wraps OPTIMADE, the Materials Project API and PubChem behind one
cached HTTP layer (offline mode for compute nodes). Retrieved values become
Estimates whose provenance names the database entry; see `docs/databases.md`.

## Configuration

Hydra compose API inside an argparse CLI (`config.py`): Hydra-style overrides
without Hydra taking over the working directory or argv. Composition order:
base groups → base → profile (`local`/`hpc`) → experiment → command line.
The resolved config is validated into pydantic models and hashed into every
run record.

## Package dependency direction

```
core ◄─ candidates ◄─ architectures ◄─ config ◄─ workflows ◄─ cli
  ▲          ▲              ▲
  │      materials          │
spin, device, control, qec, cost ◄─ evaluation ◄─ optimization, surrogate, agents, layout
```

`core` never imports from higher layers; optional third-party imports happen
inside functions.
