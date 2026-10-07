# Discovery engine: screen thousands, escalate by need

`alphaqchip campaign run|plan` looks for the best room-temperature logical-qubit
architectures. It screens thousands of designs with the fast pipeline. It then takes
the best of them, with diversity, up the fidelity ladder, running each computation
that a finalist's evidence lacks. It finally reports what no computation can close.
It never names a single winner: the finalists come from Pareto fronts, and each one
carries its dossier (`docs/dossier.md`).

> TOY / NOT EXPERIMENTAL DATA: the toy platforms of the role library rest on
> placeholders, and every design still has toy aspects (readout, control errors,
> cost). The report says so, and each finalist's dossier score shows how much of
> its critical evidence is sourced or computed.

## The chain

The engine follows the TSGP workload chain:
data, then problem, then representation, then workload plan, then resource.

```
DATA             database structures (Materials Project, COD via OPTIMADE), literature values
                 (docs/data_sources.md), toy placeholders - every number with its provenance
   ↓
problem          per design: the dossier gaps = critical aspects that are toy, missing or heuristic
   ↓
representation   simulation | quantum Hamiltonian | optimization | graph / AI | data acquisition
                 (linear algebra, differential equations: reserved for later resolvers)
   ↓
workload plan    per gap, the first resolver that can run; tasks merged across designs
   ↓
resource         CPU (here) | GPU | HPC | specialized accelerator | external QPU | TSGP QPU | lab
```

The vocabulary (`Representation`, `Resource`, `Resolver`, `Task`) is in
`alphaqchip.campaign.planner`. It is independent of qubits, so the planner can serve
other problem domains later.

| resolver | closes | representation | resource | status today | cost |
|---|---|---|---|---|---|
| `circuit_qec` | `qec.noise_model`, `qec.logical_error` | simulation (Stim + PyMatching) | CPU | runs in the campaign | ~2 s per design |
| `cce_bath` | `coh.bath` | quantum Hamiltonian (CCE, PyCCE) | CPU | runs in the campaign (NV-, N@C60 hosts) | ~20 s per host, cached |
| `layout` | `link.geometry`, `gate.crosstalk` | optimization (lattice search + pipeline verification) | CPU; GPU for agent training | runs in the campaign; training is a job | ~5 s per design |
| `dft_hyperfine` | `spin.hyperfine` | quantum Hamiltonian (UKS DFT, PySCF) | HPC | job to submit (`experiment=dft_hyperfine_nc60`) | ~1 h per molecule per core |
| `qpu_chemistry` | `spin.hyperfine`, `spin.zfs`, `coh.electron_bath` | quantum Hamiltonian | TSGP QPU | slot only: no backend | - |
| `measurement` | everything else | data acquisition | lab / literature | listed as data needs | - |

Nothing is submitted automatically. A job appears in the plan with its command. A
QPU route stays visible in the plan as an option, even though nothing can run on a
QPU yet.

## Steps

1. **Screen**: NSGA-II over the discovery role library
   (`configs/architecture/heterogeneous/discovery_library.yaml`). It covers four toy
   platforms plus NV- in diamond and 15N@C60 with sourced physics, every role
   assignment (memory, processor, readout, initialisation, interconnect), interface
   and link distances, tile size and I/O demultiplexing, all at 300 K
   (`configs/search/room_temperature_discovery.yaml`: 128 x 30 = 3,840 evaluations
   per run). Alternatively, `campaign.screen.runs=[...]` merges existing runs, for
   example the shards of a SLURM array.
2. **Select**:
   - one row per physics (deduplicated);
   - constrained Pareto fronts over the search's primary objectives: feasible designs
     first, then infeasible designs with their total violation as one more objective
     (a cheap design far from feasibility competes with an expensive one close to it);
   - within a front, ordered by `select.rank_by` (default `out.qec.p_eff_over_threshold`);
   - at most `select.per_class` finalists per role assignment;
   - `select.platforms=[diamond_lit,fullerene_lit]` limits the selection to designs
     built only from those platforms (`campaign=real_data`);
   - `select.mode=rank` ranks by `rank_by` alone.
3. **Escalate**: each finalist is rebuilt exactly from its genome, evaluated, and
   given a dossier. The planner turns the critical gaps into tasks. Local resolvers
   run; the rest are listed.
4. **Report** (`report.md`, `campaign.json`, `dossiers/NN.md` in the run directory),
   in five sections:
   - the screen summary;
   - finalists with their front;
   - the toy-law and circuit-level threshold distances, the best-lattice result, the
     bath limit and the dossier score;
   - the workload plan;
   - the resolver results and the data needs.

## Running it

Laptop:

```bash
alphaqchip campaign run campaign=smoke                       # whole chain, ~1 min
alphaqchip campaign run campaign=room_temperature "campaign.screen.overrides=['search.workers=2']"
alphaqchip campaign plan campaign=room_temperature "campaign.screen.runs=[results/runs/*-search-*]"
alphaqchip campaign run campaign=real_data "campaign.screen.runs=[results/runs/*-search-*]"
python scripts/dft_hyperfine.py n_atom --xc bhandhlyp && python scripts/dft_hyperfine.py n_c60 --xc bhandhlyp
```

Cluster (`docs/hpc.md` for the one-time setup; the CCE resolver needs
`make install-cce` or `ALPHAQCHIP_CCE_PYTHON`, the DFT job needs PySCF):

```bash
export DISCOVERY_TAG=disc$(date +%Y%m%d%H%M)
alphaqchip --profile hpc slurm-generate experiment=discovery_screen_array    # 32 shards x 3,840 designs
alphaqchip --profile hpc slurm-generate experiment=discovery_campaign_cpu    # merge + escalate
jid=$(sbatch --parsable "$ALPHAQCHIP_RESULTS/slurm/discovery_screen_array.sbatch")
sbatch --dependency=afterok:$jid "$ALPHAQCHIP_RESULTS/slurm/discovery_campaign_cpu.sbatch"
alphaqchip --profile hpc slurm-generate experiment=dft_hyperfine_nc60        # independent, one node
```

The tag connects the shards to the campaign that merges them. Both jobs fail fast
when `DISCOVERY_TAG` is unset. DFT results land in `$ALPHAQCHIP_RESULTS/dft`, and
later campaigns report them, calibrated against the free atom.

## Adding a platform

1. Describe it with sourced values: `configs/architecture/<family>/<name>_literature.yaml`,
   following the conventions in `docs/data_sources.md` (every number with a unit,
   source, conditions and uncertainty; toy values only where marked).
2. Put it in the discovery library under `params.platforms.<key>`
   (`configs/architecture/heterogeneous/discovery_library.yaml`), with an absolute
   defaults path (`/architecture/...@params.platforms.<key>`).
3. Offer it to the search: add `<key>` to the role choices (and `<key>.nuclear` /
   `<key>.electron` to the memory choices), plus a link-distance knob, in
   `configs/search/room_temperature_discovery.yaml`. Seed it as a homogeneous design.
4. Let the resolvers reach it:
   - for the bath limit, a host structure from a database
     (`databases/hosts.py`, OPTIMADE) and a preset in `alphaqchip.spin.cce_presets`;
   - for the hyperfine, a recipe in `scripts/dft_hyperfine.py`.

   Gaps without a resolver show up as data needs.
5. Check it with `alphaqchip dossier architecture=<family>/<name>_literature
   physics=circuit`, then run `campaign=smoke`.

## Where GPUs, HPC and QPUs come in

- The screen is CPU work: vectorised Monte Carlo per design, embarrassingly parallel
  over designs (`search.workers`) and over array tasks. A GPU would not speed it up
  much at today's model cost. Screening millions of designs would need a learned
  surrogate first (`alphaqchip.surrogate`), and the surrogate could train on a GPU.
- GPUs pay off in three places:
  - the layout agent (PPO training, `experiment=layout_train_gpu`, `docs/layout_agent.md`);
  - ML interatomic potentials (`experiment=nequip_fullerene`, MACE);
  - later, surrogate training.
- HPC CPU nodes run the electronic-structure jobs (`experiment=dft_hyperfine_nc60`)
  and the array screen.
- QPUs: `qpu_chemistry` is the slot for electronic-structure calculations of spin
  centres on a quantum processor (an external QPU or TSGP's own). It shows up in
  the plan wherever it could close a gap, but it has no backend.

## Hyperfine DFT, calibrated

`alphaqchip.quantum_chemistry.hyperfine` computes the Fermi-contact coupling
A_iso = (2/3) mu0 g_e muB gamma_N hbar rho_s(R_N) / (2 S h) from an unrestricted
Kohn-Sham density. A core-valence basis (cc-pCVTZ) is used on the nucleus. The
formula is tested on hydrogen (1s density: 1420 MHz, the 21 cm line). For
nitrogen, the contact density comes from core polarisation, which functionals get
wrong in absolute terms. Free 14N atom, measured 10.4509 MHz:

| functional | computed A_iso (MHz) |
|---|---|
| B3LYP | 7.02 |
| TPSSh | 10.68 |
| BHandHLYP | 10.89 |

The campaign therefore reports the molecule calibrated on the free atom
computed with the same method: A(N@C60) x 10.4509 MHz / A(atom). The measured
N@C60 value, 15.8 MHz (about 1.5 x the atom), is the validation target.

**Validation result (2026-10-07): not met.**

- Run: UKS BHandHLYP, cc-pCVTZ on N, def2-SVP on the cage (mp-667273), density
  fitting; 17 min on one laptop core with `--max-memory 2000`.
- Raw result: 11.90 MHz. The quartet is clean (<S^2> = 3.754).
- Calibrated result: 11.4 MHz, 28 % below the measured 15.8 MHz.
- The cage enhancement comes out at x1.09; the measured enhancement is x1.51.
- Density fitting is not the cause: the free atom gives 10.893 MHz without it and
  10.890 MHz with it.

The literature attributes the enhancement to compression of the nitrogen orbitals by
the cage; it grows linearly with pressure and is about 5 % smaller in the larger C70.
All-electron Gaussian-basis DFT is reported to be insufficient for the contact
density, while plane-wave PAW and confinement models reach quantitative agreement.

The resolver therefore stays **not validated for endohedral environments**. The
campaign prints the deviation and keeps measured hyperfines. Next, on a cluster:
- a larger cage basis (def2-TZVP) and the TPSSh run of `experiment=dft_hyperfine_nc60`;
- a plane-wave PAW/GIPAW calculation of the contact term;
- the pressure (cage-radius) dependence as a second check.

## Measured scale (laptop, 2026-10-07)

- Screen: about 40 ms per design and core (128 Monte Carlo samples; 1,079 designs in
  45 s on one core), so a 3,840-design run takes a few minutes. The array's 32
  shards cover 122,880 designs.
- Workers: each generation's proposals are validated (built) in the main process,
  about 7 builds per accepted design at 1.7 ms each. A shard therefore gains little
  beyond 2 workers (4 workers: 20 s instead of 22 s for 4 generations). Scale with
  more shards instead.
- Memory: a design leaving the NSGA-II population keeps only its table row and the
  outputs the reports read (the whole evaluation is ~0.9 MB). A 1,079-design run
  peaked at 570 MB. Results are identical to keeping everything (tested). The
  campaign reads only the columns that selection needs from the merged tables.
- Escalation: 4 real-data finalists in 17 s (64 samples; circuit-level QEC, layout,
  dossiers).
- Whole chain, one command (`campaign=room_temperature`, 2 workers): 168 s at an
  890 MB peak. That covers 3,884 evaluations (2,972 unique designs), Pareto
  selection, and 12 finalists with dossiers, circuit-level QEC, CCE bath limits,
  layout verification and the workload plan.

## What the first screens show (TOY + real data)

- No design meets every hard constraint at 300 K (0 of 188 in a 191-evaluation
  screen). The binding constraints, violated by every design, are:
  - threshold at scale;
  - distance reachable at scale;
  - calibration at scale;
  - the joint chance constraint.
- Because nothing reaches the threshold, the at-scale objectives (qubits, cost, power
  and area per logical qubit) are undefined for every design. Pareto fronts are then
  formed by total violation, manufacturing complexity and credible-path probability,
  with `p_eff / threshold` ordering each front.
- Real-data designs at the circuit level (Stim + PyMatching, each design's own noise
  mix):
  - 15N@C60 has a threshold scale of 0.070-0.076: every error rate must shrink ~13-14x;
  - NV- has 0.046-0.047: ~21-22x.
- The real-data screen (`campaign=real_data`, search `room_temperature_real_data`)
  ran 1,226 evaluations (336 unique designs, 55 s with dossiers and escalation). Its
  finalists are all homogeneous:
  - 15N@C60 has threshold scales 0.067-0.080 (errors must shrink ~12.5-15x);
  - NV- has 0.044-0.051 (~20-23x).

  No NV- + 15N@C60 hybrid could be built. The NV- sits 20 +- 10 nm below the surface
  (a placeholder from `diamond/nv_like`), deeper than any dipolar interface allows
  (<= 8 nm). Hybrids of these two platforms need sourced near-surface NV data (depth
  <= ~5 nm, with its shorter T2): a data gap, not a computation.
- In the mixed screen, the 12 finalists use toy platforms (dossier scores ~3 %):
  their placeholder values are optimistic, so they crowd out the sourced ones.
  Circuit threshold scales range from 0.027 to 0.20. Conclusions about real
  platforms come from `campaign=real_data` (or from replacing toy platforms with
  sourced ones), never from the mixed ranking.
- Layout crosstalk (TOY decoupling residual 1e-3) raises p_eff / threshold of dense
  N@C60 lattices from ~17 to ~65 on a regular lattice. The best lattice brings the
  electron-memory design back to 23; the nuclear-memory design does not improve.
