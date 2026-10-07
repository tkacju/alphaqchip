# AlphaQChip

> **AlphaQChip searches for the lowest-cost physical architecture capable of
> supporting a logical qubit at 300 K.**

This repository is research infrastructure, not an answer. It provides the
typed data models, multi-fidelity evaluation interfaces, uncertainty and
provenance tracking, search and active-learning machinery and HPC tooling
needed to *compare* candidate architectures systematically, and to replace
today's toy models with real simulators one stage at a time.

**No material platform is assumed to be optimal.** The search space covers
molecules, crystals and point defects (diamond, SiC), 2D materials, photonics
and electronics. Endohedral fullerenes such as 15N@C60 are one example
platform among these.

**No single technology has to do everything.** Heterogeneous architectures are
first-class candidates. Different platforms can specialise in quantum memory,
processing, two-qubit coupling, initialisation, readout, interconnect and
error-correction ancillas, for example a molecular nuclear-spin memory with an
electron-spin processor, a SiC or diamond optical interface, a photonic
interconnect and on-chip semiconductor electronics. One role-based builder
produces homogeneous and heterogeneous designs alike. For every target, the
optimiser reports whether the non-dominated designs are homogeneous,
heterogeneous or both. See `docs/heterogeneous.md`.

> ⚠️ **Every number produced by the shipped configuration is TOY / NOT
> EXPERIMENTAL DATA.** Seed values are synthetic placeholders, the built-in
> evaluators are fidelity-F0 toy models, and the code propagates a `toy`
> flag to every derived number, report and plot. Nothing here is a finding
> about real hardware. Sourced values are being added one platform at a time:
> `diamond/nv_literature` (NV-) and `fullerene/n15_c60_literature` (15N@C60 in
> crystalline C60) carry published room-temperature physics values. Their 13C-bath
> limits are computed from database crystal structures (CCE). See
> `docs/data_sources.md`.

## The idea

```
materials            molecules, crystals, defects, photonics, electronics
   ↓
physical qubit       spin Hamiltonian, coherence (T1, T2*, T2 Hahn/DD)
   ↓
device               couplings, initialisation, readout, thermal stages
   ↓
control              pulses, gate times and errors
   ↓
QEC                  circuit noise model -> logical error rate
   ↓
logical qubit        code distance, physical cells per logical qubit
   ↓
cost                 cost, power, area, manufacturing complexity
   ↓
scale                tiles -> modules -> 10 / 100 / 1000 logical qubits:
                     channels, crosstalk, calibration, yield, I/O, links, cost
```

**Scalability is a first-class constraint.** The optimiser distinguishes
three targets: the best isolated qubit, the best single logical qubit, and
the best *scalable* logical-qubit architecture, which is the default and the
ultimate target. Every candidate is evaluated at 10 / 100 / 1,000 cells and
10 / 100 / 1,000 logical qubits; control and readout channels, crosstalk,
correlated errors, calibration, power, area, yield, routing, interconnect and
cost are tracked, their scaling laws (O(1) ... O(N²), exponential) are
classified, and designs without a credible path to scale are infeasible. See
`docs/scalability.md`.

For one logical qubit the objective is **cost per useful logical qubit at a
target logical error rate** (10⁻⁶ per QEC round), subject to hard constraints: every thermal
stage at ≥ 250 K (at most thermoelectric cooling), below-threshold operation,
single-shot readout, physical consistency (T2 ≤ 2 T1). Feasibility is a joint
chance constraint: all hard constraints must hold together in ≥ 84 % of the
Monte Carlo draws, so a design is not called feasible on medians alone. It is deliberately
*not* "maximise T2": a qubit with a huge T2 but no initialisation, readout or
entangling gate is useless, and the toy demo shows exactly that. For example,
thermal initialisation of an electron spin at 300 K leaves a ~10⁻³
polarisation (real Boltzmann statistics), so the reset error alone puts such
a design far above threshold.

**AlphaChip-inspired principle.** Search over physical architectures using
learned and simulated reward signals, decomposed into decision levels
(material → unit cell → coupling/readout → topology → placement → control →
QEC → manufacturing/cost). Level 5 (placement) has a learned agent: the
**layout agent** applies the method of Mirhoseini et al. (Chip Placement with
Deep RL, arXiv:2004.10746) to qubit cells. It uses an Edge-GNN encoder, a
convolutional placement policy, PPO on GPUs, encoder pre-training, and
zero-shot transfer to larger codes and other designs. A physics reward covers
couplings, crosstalk, decoherence and the design's surface-code law. Each
layout is verified by the full pipeline, and SLURM jobs train it on a cluster
(`docs/layout_agent.md`). The other levels are searched by NSGA-II / MOBO; the
interfaces for a full hierarchical agent are in `alphaqchip.agents`. *This
repository is not affiliated with Google DeepMind or the AlphaChip project.*

## Quick start (laptop, CPU only)

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e ".[dev,cpu,notebooks]"   # or: make install-cpu
source .venv/bin/activate

alphaqchip evaluate architecture=fullerene/full_15n_c60 temperature=300
alphaqchip demo                                   # toy comparison + Pareto front
alphaqchip search search=toy_room_temperature     # constrained NSGA-II at 300 K
alphaqchip slurm-generate experiment=nequip_fullerene
make check                                        # ruff + mypy + pytest

make install-cce && python scripts/cce_t2.py n_c60   # bath-limited T2 from a database structure (PyCCE)
uv pip install --python .venv/bin/python -e ".[layout]"   # PyTorch (CPU / Apple GPU / CUDA)
alphaqchip layout baselines layout=anisotropic_sic         # regular / best lattice / greedy / annealing
alphaqchip layout train layout=anisotropic_sic             # PPO layout agent, then verification
```

The base install (`pip install -e .`) needs only numpy, scipy, pydantic, pint,
networkx, PyYAML, Hydra/OmegaConf and pyarrow. Optional extras:

| extra | adds | used for |
|---|---|---|
| `analysis` | duckdb, pandas | SQL over all result Parquet files |
| `viz` | matplotlib | trade-off plots |
| `spin` | qutip | open-system spin dynamics checks |
| `qec` | stim, pymatching | circuit-level surface-code Monte Carlo |
| `atomistics` | ase | structures, collision set-up, dataset audits |
| `nequip` / `mace` | NequIP / MACE (+torch) | ML interatomic potentials (GPU cluster) |
| `gnn` | torch, torch-geometric | graph models of architectures |
| `layout` | torch, matplotlib | the layout agent (CPU, Apple GPU or CUDA) |
| `qchem` | pyscf | spin-Hamiltonian parameters (future) |
| `cpu` | analysis+viz+spin+qec+atomistics | everything that runs on a laptop |

## External databases

Public DFT, crystallographic and chemistry databases are reused where they add
information, with full provenance and an offline cache (see
`docs/databases.md`):

```bash
alphaqchip db structure mp:mp-66 --yaml        # Materials Project via OPTIMADE, no key
alphaqchip db structures cod 'elements HAS "C" AND nelements=1'
alphaqchip db molecule ammonia --save-3d nh3.xyz   # PubChem
alphaqchip db datasets --relevance medium          # MLIP / molecular datasets worth reusing
```

The seed configurations take host atom densities from databases instead of
hand derivations: diamond from an experimental COD structure (9008564, which
agrees with Materials Project mp-66 within 0.5 %), 4H-SiC from Materials
Project mp-11714.

## What the commands produce

Each command writes a run directory under `$ALPHAQCHIP_RESULTS/runs/` (default
`./results/runs/`) containing `run_record.json` (resolved config + hash, git
commit, code fingerprint, package/simulator versions, hardware, SLURM
variables, walltime, artifact checksums), `config.yaml`, Parquet tables
(`evaluations.parquet`, `pareto.parquet`), full candidate graphs
(`candidates.jsonl`), `report.txt`, plots and, for NSGA-II, `checkpoint.json`
(resume with `run.resume=<run dir>`).

## Configuration

Hydra-style overrides on `configs/<profile>.yaml` (`--profile local|hpc`):

```bash
alphaqchip evaluate architecture=hybrid/fullerene_sic temperature='77 K' sampling.n_samples=1024
alphaqchip --profile hpc search search=toy_room_temperature seed=7
alphaqchip search search=toy_heterogeneous             # role assignments: homogeneous vs heterogeneous
alphaqchip search search=toy_heterogeneous search.workers=4   # same results, evaluated on 4 processes
alphaqchip evaluate architecture=diamond/nv_literature physics=circuit   # circuit-level QEC (Stim + PyMatching)
alphaqchip search search.target=logical_qubit          # isolated_qubit | logical_qubit | scalable_architecture
alphaqchip layout train layout=default layout.device=mps   # layout agent over the seed designs (Apple GPU)
alphaqchip --profile hpc slurm-generate experiment=layout_train_gpu   # the same on a cluster GPU, resumable
alphaqchip dossier architecture=fullerene/n15_c60_literature physics=circuit  # every aspect, sourced ... toy
alphaqchip campaign run campaign=room_temperature   # discovery: screen thousands, escalate the best by need
alphaqchip campaign run campaign=real_data     # real-data platforms only (NV-, 15N@C60)
alphaqchip ui                                  # local web UI: TSGP Fabric, kernel benchmarks, campaigns (docs/ui.md, docs/fabric.md)
alphaqchip list architectures | searches | experiments | layouts | builders
alphaqchip show-config architecture=sic/sic_vsi
```

## Repository map

```
configs/            base/local/hpc profiles; architecture seeds (TOY); physics, cost, search, experiment
src/alphaqchip/
  core/             units (pint), uncertainty, provenance, Estimate, candidate graph, constraints
  candidates/       material specs (molecule, endohedral fullerene, crystal, defect, photonic, electronic), hybrid composition
  architectures/    family builders (fullerene, diamond, SiC, molecular, photonic, hybrids, cryogenic references)
                    and the role-based heterogeneous builder (platform library + role assignment)
  materials/        isotope data (real, referenced), descriptors, materials-simulation interfaces
  spin/ device/ control/ phonons/   physics building blocks (exact relations, toy inputs)
  evaluation/       Evaluator protocol, Monte Carlo context with toy-taint propagation, DAG pipeline, toy stages
  qec/              circuit noise model, toy analytic surface code, Stim + PyMatching adapters
  cost/             yields, cooling classes (Carnot bound), compute cost
  scaling/          hierarchy roll-up (cells -> tiles -> modules -> logical qubits), credible-path checks, scaling-law classifier
  optimization/     objectives, Pareto (incl. probabilistic), search spaces, NSGA-II, pool MOBO, acquisition
  surrogate/        random-Fourier ridge, bootstrap ensembles, calibration metrics
  atomistics/       CollisionCondition, ASE/NequIP/MACE adapters, ZBL short-range, dataset audits
  databases/        OPTIMADE (Materials Project, COD, Alexandria, ...), MP API, PubChem, dataset catalog
  quantum_chemistry/ ORCA/PySCF spin-parameter interfaces
  graph/            networkx graphs, tiling, GNN features, optional PyG export
  layout/           AlphaChip-style layout agent: qubit netlist, torch physics proxy, placement env,
                    Edge-GNN + conv policy, PPO + pre-training, baselines, pipeline verification
  agents/           hierarchical design-agent interfaces
  workflows/ data/ hpc/ cli/   evaluate, search, active learning; run records; SLURM; CLI
  dossier.py        every aspect of a design end to end, with its status from provenance
  campaign/         discovery engine: screen -> Pareto selection -> dossier gaps -> workload planner
                    (representation x resource: CPU / GPU / HPC / QPU slot / lab) -> report
  engine/           TSGP Fabric (docs/fabric.md): Workload IR, planner v0 (classical first), provider interface
                    (QPU emulator; Classiq and TSGP QPU stubs), runtime with fallback, provenance, audit chain,
                    hardware-requirements registry; packs/cyber.py: threat detection (security services).
                    Single-kernel routing core and kernel benchmarks: anomaly, MaxCut, linear systems (docs/engine.md)
  ui/               local web UI: TSGP Fabric, kernel benchmarks, campaigns (stdlib server on 127.0.0.1, one static page)
tests/              unit + integration (CPU only, ~30 s)
docs/               architecture, physics contracts, scalability, heterogeneous architectures, circuit-level QEC,
                    layout agent, dossier, discovery engine, TSGP Fabric, UI, data sources, candidate schema, databases, HPC,
                    roadmap, spec review
slurm/ scripts/ notebooks/ data/examples/
```

Start with `docs/architecture.md` and `docs/physics_contracts.md`.

## Status

Phase 1–2 (core schemas, configuration, CLI, candidate graphs, toy physics,
multi-objective metrics, Pareto analysis, demo) are implemented and tested.
Phases 3–6 have working interfaces and selected implementations (ZBL,
CollisionCondition set-up, Stim/PyMatching estimator, numpy spin Hamiltonian
with QuTiP cross-check, SLURM generation, checkpointing); expensive simulators
are not integrated yet. The layout agent (placement level) trains on CPU,
Apple GPU and CUDA and is ready for GPU-cluster runs (`docs/hpc.md`). The
discovery engine (`alphaqchip campaign`, `docs/discovery.md`) screens thousands of
designs (SLURM array), selects finalists from constrained Pareto fronts and
escalates each one by need: circuit-level QEC, CCE bath limits, layout, hyperfine
DFT, and the data no computation can supply; `alphaqchip ui` puts intake, the
workload plan and the evidence in the browser (`docs/ui.md`). TSGP Fabric
(`docs/fabric.md`) plans workloads kernel by kernel across CPU, GPU, HPC and QPU
backends, classical first, with QPU paths gated by acceptance tests against classical
baselines; its first pack, Cyber / intelligence, detects two injected attack campaigns
in synthetic telemetry with evidence, provenance and a hash-chained audit log. See
`docs/roadmap.md`.

## Development

Private repository: `github.com/tkacju/alphaqchip`. CI runs `make check` on
every push to `main` and on every pull request. Working rules (branches, no
secrets in files, provenance of data) are in `CONTRIBUTING.md`.

Licence: proprietary, all rights reserved (see `LICENSE`).
