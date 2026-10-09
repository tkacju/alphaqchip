# Roadmap

## Fidelity ladder

Fidelity is attached to each *estimate*, not to the project: different rungs
compute different quantities. Accuracy is carried by the uncertainty; a derived
quantity inherits the lowest fidelity of its inputs.

| level | method class | typical quantities | integrations (planned unless marked) |
|---|---|---|---|
| F0 | empirical / literature / heuristic / toy | anything, as placeholder | built-in toy pipeline (**implemented**) |
| F1 | ML surrogate | any scalar target | bootstrap ensembles (**implemented**), GNN on architecture graphs (PyG) |
| F2 | ML interatomic potential | structures, MD, phonons, implantation trajectories | **NequIP**, **MACE** (adapters implemented), ASE (**implemented**) |
| F3 | DFT | defect energetics, hyperfine/g tensors (DFT level), force labels | **CP2K**, **Quantum ESPRESSO**, **ORCA** (input generation implemented), **PySCF** |
| F4 | high-level electronic structure | ZFS, multiplet structure, accurate hyperfine | ORCA CASSCF/NEVPT2, PySCF CASSCF |
| F5 | open-system / spin-bath / device simulation | T2 from spin baths, gate fidelities, logical error rates | **PyCCE**, **QuTiP** (cross-check implemented), **Spinach**, **EasySpin**, **GRAPE**, **Stim + PyMatching** (estimator implemented) |
| F6 | experiment | anything measured | `QueueLabeler` for lab work orders (**interface implemented**) |

## Integrations and where they plug in

| tool | role | entry point |
|---|---|---|
| NequIP | equivariant MLIP for C60/N@C60 MD and N+ + C60 implantation | `atomistics.nequip_adapter`, `experiment=nequip_fullerene` |
| MACE | MLIP / foundation model (MACE-MP) for pre-screening and MD | `atomistics.mace_adapter` |
| ORCA | g, A, D tensors (DFT and CASSCF/NEVPT2) | `quantum_chemistry.orca_adapter` (parser TODO) |
| PySCF | open-source spin-property calculations | `quantum_chemistry.pyscf_adapter` |
| CP2K | periodic DFT (hybrid functionals, AIMD) for defects and labels | `materials.interfaces.MaterialsSimulator` (TODO) |
| Quantum ESPRESSO | periodic DFT, phonons (DFPT) | `materials.interfaces`, `phonons.interfaces` (TODO) |
| phonopy | harmonic phonons from DFT/MLIP force constants | `phonons.interfaces.PhononProvider` (TODO) |
| EasySpin | spectral simulation to fit spin Hamiltonians to measured EPR | F6 → F0 data curation (MATLAB; TODO) |
| Spinach | large-scale spin dynamics, relaxation theory | F5 coherence stage (TODO) |
| PyCCE | cluster-correlation expansion for T2 from nuclear spin baths | replaces the toy `SpinBathSensitivity` hook |
| QuTiP | small open-system dynamics, Lindblad cross-checks | `spin.hamiltonian.to_qutip`, `lindblad_ramsey_qutip` |
| GRAPE / optimal control | gate times and fidelities under realistic Hamiltonians | `control.interfaces.ControlOptimizer` (stub) |
| Stim | circuit-level QEC sampling | `qec.stim_adapter` |
| PyMatching | MWPM decoding | `qec.pymatching_adapter`, `calibrate_toy_model` |
| OPTIMADE (MP, Alexandria, COD, CMR, JARVIS, ...) | structures, densities, stability, experimental geometries | `databases.optimade` (**implemented**) |
| Materials Project API | band gaps, symmetry, thermodynamics | `databases.materials_project` (needs key) |
| PubChem | molecule identity, small-molecule 3D conformers | `databases.pubchem` (**implemented**) |
| MPtrj, OMat24, OMol25, tmQM | MLIP pre-training, molecular candidate pools | `databases.catalog`, `atomistics.datasets` subset tools |

## Phases

1. ✅ Package, typed schemas, configuration, CLI, tests.
2. ✅ Candidate graphs, toy physics, Pareto (incl. probabilistic), demo, search.
3. 🟡 Atomistics: CollisionCondition, ASE set-up, ZBL, dataset audits ✅;
   NequIP/MACE adapters (import-guarded) ✅; implantation simulator ⛔ (stub).
4. 🟡 Spin: numpy Hamiltonian, transitions, conditional phase ✅; QuTiP
   cross-check ✅; dephasing of nuclear spins by electron T1 flips (exact
   Kubo-Anderson telegraph model, checked against simulation) ✅; nuclear-bath
   T2 from database structures by CCE (PyCCE in a pinned environment, validated
   on NV) and the Orbach T1 law with measured gaps ✅; electron jumps during
   ancilla reset and readout, electron-spin baths and first-principles
   spin-phonon T1 ⛔.
5. 🟡 QEC: circuit-level stage `circuit.surface_code` (`physics=circuit`) ✅.
   Stim + PyMatching calibrate the surface-code law for each design's own
   noise mix, with separate 1q/2q gate noise; validated on uniform noise
   (threshold ~1 %); used by the surface-code and scaling stages
   (`docs/qec.md`). Next: logical operations (lattice surgery, magic
   states), erasure- and leakage-aware circuits, code families beyond the
   rotated surface code, and compiling each architecture's cell sequence
   into the syndrome circuit ⛔.
6. ✅ SLURM generation, HPC profile, run records, checkpoint/resume.
7. 🟡 Scalability (requirement 2026-10-04): hierarchy roll-up, 10/100/1000
   physical and logical sweeps, scaling-law classification, credible-path
   checks, three optimisation targets ✅ (toy rates); next: sourced
   per-channel/link data, Stim circuits with crosstalk / correlated faults /
   module links, multi-logical-qubit operations (lattice-surgery schedules,
   magic-state factories) ⛔.
8. 🟡 Heterogeneous architectures (requirement 2026-10-04): role-based builder
   (memory, processor, readout, initialisation, coupler, interconnect across a
   platform library of fullerene, molecular spin, SiC and diamond seeds),
   chip-composition rules, multi-part cells, rejection reasons, and a
   homogeneous-vs-heterogeneous comparison per target ✅ (toy; see
   `docs/heterogeneous.md`). NSGA-II redraws unbuildable proposals before
   evaluation, and `scripts/heterogeneous_sensitivity.py` sweeps the library's
   assumptions ✅. Next: interface physics in the error model (spectral
   selectivity, always-on coupling to neighbouring cells), surface noise for
   near-surface defects, and photonic, superconducting and semiconductor cells
   in the role library ⛔.
9. 🟡 Sourced data (`docs/data_sources.md`): NV- at room temperature with
   published physics values (T1, T2, T2*, D, g, 14N hyperfine, gate
   fidelities, single-shot readout, NV-NV coupling, charge state) ✅; 15N@C60
   in crystalline C60 (g, hyperfine, T1 and T2 at 300 K, Orbach gap, nuclear
   T2, transfer fidelity, pulses, thermal stability; 13C-bath limit computed
   from the Materials Project structure) ✅. Next: SiC V_Si, molecular spins,
   P@C60 and matrices for endohedral fullerenes; sourced fabrication and cost
   data ⛔.

10. 🟡 Layout agent (request 2026-10-06, AlphaChip, arXiv:2004.10746):
   qubit netlist (rotated surface-code patch, checked against Stim); a
   torch physics proxy that matches the pipeline formulas (couplings,
   crosstalk with a TOY decoupling residual, decoherence, the design's
   surface-code law); a batched placement environment; Edge-GNN encoder with
   a convolutional policy; PPO with checkpoints, resume and requeue;
   reward-prediction pre-training; baselines (regular and best affine
   lattice, greedy, annealing, random); verification by the full pipeline;
   SLURM jobs ✅ (`docs/layout_agent.md`). Next: frequency
   crowding/addressability and control wiring in the reward; fabrication
   placement errors; several patches with lattice-surgery seams; interface
   sites of heterogeneous cells as separate nodes; co-design with the
   architecture search (layout inside the NSGA-II loop) ⛔.

11. 🟡 Discovery engine (request 2026-10-07): `alphaqchip campaign` screens the
   room-temperature space (discovery role library with NV- and 15N@C60 sourced
   physics), selects finalists from constrained Pareto fronts, escalates each by
   its dossier gaps through a workload planner (representation x resource, QPU
   slot included) and reports the data needs; SLURM array + campaign + DFT jobs;
   hyperfine DFT with free-atom calibration ✅ (`docs/discovery.md`). Next:
   sourced near-surface NV data (depth, T2 vs depth) so NV-molecule hybrids can be
   built (the placeholder NV depth of 20 nm rules them out), a
   surrogate pre-screen for 10^5-10^6 designs (GPU), DFT recipes for more spin
   centres (P@C60, V_Si), CCE presets for more hosts, re-ranking the screen with
   escalated results (multi-fidelity), automatic job submission behind an explicit
   switch, and faster proposal validation (lazy parameter serialisation, categorical
   pre-checks: validation in the main process caps the speed-up of `search.workers`
   at ~2x) ⛔.

12. ✅ Lean UI (request 2026-10-07, `docs/ui.md`): `alphaqchip ui` serves campaign
   intake, the workload plan as the TSGP representation x resource grid (job
   scripts written, never submitted) and the evidence (finalists, dossiers, data
   needs) on 127.0.0.1. Next, if a platform product follows: accounts, shared
   runs, connectors and an object model (outputs/2026-10-07_quantum-palantir-scope.md).

13. ✅ TSGP decision engine (request 2026-10-07, `docs/engine.md`): requests are
   profiled, given a representation and routed across CPU, GPU, HPC, accelerator,
   external and TSGP QPU by measured estimates; QPU routes need a passed acceptance
   test against the classical baseline, emulated QPU routes are labelled
   demonstrations. Use cases: processor design, anomaly scoring, MaxCut, linear
   systems (now the kernel benchmarks of item 14; the quantum-safe crypto and key
   material use cases were removed on 2026-10-07 as outside the Fabric strategy and are
   restorable from git history). Next: a real QPU connector behind the same route
   interface, acceptance tests run automatically on emulators at growing sizes, and job
   submission for HPC routes behind an explicit switch ⛔.

14. ✅ TSGP Fabric v0 and the Cyber / intelligence pack (request 2026-10-07,
   `docs/fabric.md`), built from the TSGP Hybrid Compute Fabric developer strategy:
   Workload IR, planner v0 (classical first; states *do not use quantum*), the six-call
   provider interface (QPU emulator; Classiq and TSGP QPU stubs), runtime with graceful
   fallback, benchmark mode (P0 exit met: CPU and GPU agree, digests reproducible),
   provenance, a hash-chained (tamper-evident, not yet signed) audit log, a
   hardware-requirements registry (P3) and the section 8 posture. Threat detection on synthetic telemetry is accepted in classical,
   hybrid and benchmark modes. Next: the Classiq adapter once its artifacts are agreed
   (P2), a design-partner dataset in place of synthetic telemetry (P1 exit), RBAC and
   signed artifacts, and the Sensors / physics pack.

15. ✅ Demo-ready Fabric view (request 2026-10-07: less data, demo-ready for security
   services and military). It has a briefing-first Analysis tab: incidents with timelines
   and ATT&CK chips from transparent rules (never from the answer key), scoring, and
   *Where it ran*. Technical detail sits in a drawer, with Platform and Run history tabs.
   Detection is robust across 57 scenarios: the PageRank lift fixes hub bias, and a
   phantom-host bug in ingest is fixed. A Metal crash under concurrent GPU use, present
   in the merged PR #3, is fixed with one compute lock and cached warm-ups. The server
   measures the machine on start. Next: evaluate on an independent labelled dataset
   before quoting detection numbers externally.

16. 🟡 ¹⁵N@C₆₀ environment study (request 2026-10-08, `docs/nc60_environment.md`).
   Circuit-level scenarios and requirement sweeps for the real-data platform at ≥ 250 K:
   - thermoelectric cooling alone moves the gap from 13.9× to 13.1×;
   - a shallow-NV partner for reset (`fullerene/n15_c60_nv_reset`; sourced inputs, transfer
     HYPOTHETICAL) halves it, to ~7×;
   - reaching threshold needs an electron-nuclear gate of ≤ 0.1 % (today 3 %), a reset of
     ≤ 5 %, a nuclear drive of ≥ 150 kHz and readout ≤ 5 %. Even then the scale is ~0.8 at
     250 K, because the electron T₁ (Orbach, 32 meV cage mode) dephases the memory.
   Next: ESR of N@C₆₀:C₆₀ across the 260 K orientational transition; a host that suppresses
   the Hg(1) relaxation pathway; NV-to-N@C₆₀ transfer at room temperature.

17. 🟡 Strict evaluation and the ¹⁵N@C₆₀ material-combination search (request 2026-10-09,
   `docs/strict_mode.md`, `docs/nc60_combinations.md`).
   - `alphaqchip.strict`: a placeholder-free evaluation mode. Unknown inputs become explicit
     bounds or requirements, and an audit plus tests enforce that no TOY or heuristic value
     reaches a reported number.
   - Real-data library for N@C₆₀, NV⁻, V_Si⁻, V_B⁻ and pentacene
     (`configs/strict/nc60_library.yaml`).
   - Database screen of 1,521 COD and MP structures: 137 pristine C₆₀ host compounds, with CCE
     bath limits for 24.
   - NSGA-II (1,908 combinations) plus a grid over 84 design classes.
   - New physics in strict mode: partner-flip and neighbour-flip dephasing, secular-coupling
     and selectivity rules, partner re-pumping.
   - **Result.** On measured data no combination reaches threshold at ≥ 250 K. The only region
     above threshold needs a ~6 mT/nm field gradient, sub-µs V_B⁻ initialisation and N@C₆₀
     readout, and every unknown ≤ 0.2 %.
   - Next: measure the N@C₆₀ electron T₁ in solid hosts at 250–300 K; isolate single V_B⁻ (or
     another polarisable spin) with long T₁ near a surface; a detuning scheme for identical
     molecules.

## Exact next step: NequIP for N + C60

The existing data in `simulation/nequip/training_data` (parent project) must
not be used as is. `alphaqchip audit-dataset ... --require-species N
--close-contact 1.0` reports: `C60_mace_train.xyz` 135 frames, carbon only,
labels from MACE-MP-0 (an ML potential, not DFT), minimum interatomic distance
1.09 Å; `C60_val.xyz` one frame at +662 eV/atom with a 2801 eV/Å maximum force
(inconsistent labels/units); `C60_train.xyz` empty.

**Pipeline smoke test passed (2026-10-04, TOY).** `scripts/nequip_smoke_test.py`
runs the whole chain on a laptop CPU in about a minute: TOY N + C60 frames
labelled with ASE EMT (`atomistics.toy_nc60`; endohedral, exohedral and
0.8-1.4 Å contacts in a 20 Å periodic box), audit, training config written
for the installed NequIP (`nequip_adapter.write_training_config`),
`nequip-train`, the checkpoint as an ASE calculator, NVE MD, `nequip-compile`
(AOTInductor) and the compiled model. With nequip 0.19.1 / torch 2.14 on an
Apple M3: 40 epochs in 16 s; test errors 0.006 eV/atom and 0.018 eV/Å against
trivial baselines of 0.018 eV/atom and 0.25 eV/Å; NVE drift 0.003 eV over
200 × 0.5 fs. These numbers only show that the machinery works. Lessons
for the real run:

* A ZBL prior must match the labels. On EMT labels (soft at short range) it
  made the model *worse* than the baselines; with DFT labels that include
  close contacts it remains the intended short-range term. Check a dimer scan
  against DFT before relying on it (step 7).
* TorchScript compilation is unsupported with torch >= 2.10: compile with
  `--mode aotinductor` to `.nequip.pt2` (needs a C++ toolchain).
* Compiled models for ASE output stress; isolated molecules need a periodic
  vacuum box (as in plane-wave DFT) or the compile check fails on NaN stress.
* On the M3 CPU the compiled model ran ~6x slower per MD step than the eager
  checkpoint (proxy-executor fallback for `linalg_det`); benchmark compiled
  vs eager on the cluster GPU before production MD.

**Status 2026-10-04 (laptop part done; cluster part ready to submit):**
`scripts/nc60_dataset.py` covers steps 2-5 (two-bond-length C60 from Hedberg
1991, cross-checked against mp-667273; 264 site-resolved frames >= 0.8 A N-C;
Quantum ESPRESSO inputs; collector with DFT manifest; stratified splits and
NequIP config). Step 3 runs as `experiment=dft_label_nc60` (array). Step 7:
`scripts/short_range_check.py` (PySCF UKS PBE/def2-TZVP) shows ZBL within 5 %
of DFT only below 0.50 A (N-C) / 0.55 A (C-C), so the potential uses a
*switched* ZBL (0.5 -> 0.8 A) at inference and NequIP's built-in ZBL is off;
`atomistics.implantation` (ASE MD, adaptive step, outcome classification,
validated on elastic two-body kinematics) and `experiment=implant_nc60`
(45-point scan) wait for the trained model.

**PySCF open-shell pilot (2026-10-05, stopped at the 2 h laptop limit).**
`scripts/nc60_pyscf_pilot.py` used UKS PBE/def2-SVP with density fitting,
grid level 2, the rigid Hedberg cage and no counterpoise correction. It
converged with plain DIIS from the fragment guess, without the Newton fallback.
- N at the centre: E_int = -0.152 eV, <S^2> = 3.752. The quartet is kept and
  the atom is nearly unbound, within the expected basis-set superposition error.
- N in the hexagon plane: +16.23 eV, a rigid-cage upper bound.
- Pentagon-plane and 2 A-outside points: not finished.

Results are in `results/pilots/nc60_pyscf/`. Before the cluster labelling
run, finish these points with OpenMP-enabled PySCF or CP2K, add a relaxed-cage
barrier, and use the fragment guess for open-shell frames.

0. **Reuse before generating.** Start from a foundation model pre-trained on
   MPtrj/OMat24 (e.g. a MACE-MP family model; check which NequIP foundation
   models exist for the installed version) and fine-tune, instead of training
   from scratch. Take C60 starting geometries from Materials Project
   (`alphaqchip db structure mp:mp-667273 --save ...`; also mp-680372,
   mp-630227) or experimental COD structures rather than the idealised
   template. Extract C/N subsets of OMat24/MPtrj with
   `atomistics.datasets.subset_extxyz` only for pre-training: their labels use
   other DFT settings and must not be merged into the fine-tuning set
   (`check_label_consistency` enforces this).
1. **Decide the physics scope** of the first potential: neutral N + C60
   ground-state surface (spin-polarised), explicitly *not* N⁺ charge dynamics
   (an MLIP cannot represent charge transfer; see `atomistics/interfaces.py`).
2. **Generate configurations** with `atomistics.interfaces.collision_grid` and
   `ase_adapter.collision_system`: (a) N@C60 thermal snapshots 300–1500 K;
   (b) exohedral approaches over hexagon/pentagon/bond/atom sites, 1–6 Å;
   (c) close contacts down to ~0.6–0.8 Å N–C for the ZBL switching region;
   (d) frames from short high-energy trajectories run with a cheap potential and
   then relabelled (active learning via `QueueLabeler`, uncertainty from a
   NequIP/MACE committee).
3. **Label with DFT** on CPU nodes (CP2K or Quantum ESPRESSO, spin-polarised
   PBE-D3 as baseline; spot-check with a hybrid functional); record a
   `DatasetManifest` (`LabelSource`: code, version, functional, cutoff, spin,
   charge).
4. **Write splits** to `$ALPHAQCHIP_DATA/atomistics/nc60/{train,val,test}.extxyz`
   (`datasets.split_indices`), then audit:
   `alphaqchip audit-dataset <file> --require-species N C --close-contact 1.0`
   must report no missing species and close contacts present.
5. **Write the NequIP training config** with
   `nequip_adapter.write_training_config(..., species=["C", "N"],
   cutoff_angstrom=5.0, zbl=True, max_epochs=..., num_layers=..., num_features=...)`
   (format of nequip 0.19.1; energy + force loss, ZBL pair term) to
   `$ALPHAQCHIP_DATA/atomistics/nc60/nequip_config.yaml`.
6. **Submit**: `alphaqchip --profile hpc slurm-generate
   experiment=nequip_fullerene && sbatch $ALPHAQCHIP_RESULTS/slurm/nequip_fullerene.sbatch`.
7. **Validate before use**: N–C dimer scan vs DFT and vs
   `short_range.zbl_energy`; energy conservation in NVE MD at the target
   impact energies; then implement `ImplantationSimulator` (ASE MD with the
   blended calculator) and label `CollisionResult` outcomes.

## Hierarchical design agent

Interfaces exist (`agents/`): design levels 1–8, `LevelPolicy`,
`RewardFunction`, `HierarchicalDesignEnvironment`, random baseline. Level 5
(placement) has a trained agent, the layout agent (`alphaqchip.layout`,
`docs/layout_agent.md`). Its reward is a fast physics proxy, so it can learn
before the rest of the pipeline is non-toy; its layouts go back into the
pipeline for verification. Learned policies for the other levels are deferred
until the evaluation pipeline is at least partly non-toy; until then NSGA-II
and pool MOBO search them.
