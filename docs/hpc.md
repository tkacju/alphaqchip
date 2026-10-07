# Running on a SLURM supercomputer

Assumptions: no Docker on compute nodes; Python venv / uv / conda, optionally
Apptainer/Singularity; no assumed GPU model; all paths from environment
variables.

## One-time setup (login node)

```bash
module load python/3.12            # or your site's equivalent; uv also works without modules
git clone <repo> alphaqchip && cd alphaqchip
python -m venv "$ALPHAQCHIP_VENV" && source "$ALPHAQCHIP_VENV/bin/activate"
pip install -e ".[cpu]"            # CPU tools
pip install -e ".[nequip]"         # on GPU partitions: NequIP (+torch matching the cluster CUDA)

export ALPHAQCHIP_DATA=/project/<alloc>/alphaqchip/data
export ALPHAQCHIP_SCRATCH=/scratch/$USER/alphaqchip
export ALPHAQCHIP_RESULTS=/project/<alloc>/alphaqchip/results
export ALPHAQCHIP_VENV=/project/<alloc>/envs/alphaqchip
export ALPHAQCHIP_SLURM_PARTITION=<gpu-partition>   # optional
export ALPHAQCHIP_SLURM_ACCOUNT=<allocation>        # optional
alphaqchip --profile hpc info                        # verifies environment + versions
```

Install torch per the cluster's CUDA version *before* `.[nequip]`/`.[mace]`.
Then check the installation with the TOY smoke test (about a minute on a CPU;
data -> training -> ASE calculator -> MD -> AOTInductor compile):
`python scripts/nequip_smoke_test.py --out "$ALPHAQCHIP_SCRATCH/nequip_smoke"`.
The `nequip_fullerene` job runs it (without compiling) before training.

## N + C60 potential campaign (order of jobs)

All steps write under `$ALPHAQCHIP_DATA/atomistics/nc60`; run the `python`
steps on a login node, submit the `experiment=` jobs with
`alphaqchip --profile hpc slurm-generate experiment=<name>`.

1. `python scripts/nc60_dataset.py configs` - 264 unlabelled frames.
2. `python scripts/nc60_dataset.py verify-pseudo` - SSSP C/N files and MD5
   sums in `$ESPRESSO_PSEUDO` (every DFT job repeats this check).
3. `python scripts/qe_dimer_validation.py write --out .../qe_dimers`, then
   `experiment=qe_dimer_check` and `qe_dimer_validation.py compare` against
   the all-electron curve (`scripts/short_range_check.py`): plane-wave labels
   must agree at >= 0.8 A N-C before the large run.
4. `python scripts/nc60_dataset.py qe-inputs` (prints the array range), time a
   few tasks, then `experiment=dft_label_nc60` with that range.
5. `python scripts/nc60_dataset.py collect`, then `train-config`.
6. `experiment=nequip_fullerene` (runs the smoke test first), then
   `nequip-compile --mode aotinductor --target ase` to
   `.../model/nc60.nequip.pt2`.
7. `experiment=implant_nc60` (45 collisions; DFT manifest makes the results
   non-toy).

## Layout agent on GPUs (order of jobs)

The AlphaChip-style layout agent (`docs/layout_agent.md`) trains a placement
policy for qubit cells with PPO on one GPU per job. Everything below is TOY
while the designs are.

**Install once** (login node, inside `$ALPHAQCHIP_VENV`): PyTorch for the
site's CUDA first, then the extras. Stim and PyMatching (`qec`) are only needed
for circuit-level evaluation.

```bash
pip install torch --index-url https://download.pytorch.org/whl/cu124   # match the cluster's CUDA
pip install -e ".[layout,qec]"
python -c "import torch; print(torch.__version__, torch.cuda.is_available())"   # on a GPU node
```

**Jobs, in order** (`alphaqchip --profile hpc slurm-generate experiment=<name>`,
then `sbatch "$ALPHAQCHIP_RESULTS/slurm/<name>.sbatch"`):

| step | experiment | resources | what it does |
|---|---|---|---|
| 0 | `layout_smoke_cpu` | 4 CPUs, 20 min | every stage with tiny budgets (environment check) |
| 1 | `layout_pretrain_gpu` | 1 GPU, 4 h | encoder pre-training -> `$ALPHAQCHIP_SCRATCH/layout/cluster/encoder.pt` (optional) |
| 2 | `layout_train_gpu` | 1 GPU, 24 h, resumable | PPO (`layout=cluster`: d = 3 and 5, 256 parallel episodes, 4,000 iterations), then evaluation against the baselines and verification by the full pipeline |
| 2' | `layout_seeds_array` | 4 x 1 GPU | the same with 4 seeds (spread of the learned layouts) |
| 3 | `layout_evaluate_circuit` | 1 GPU, 8 h | the trained policy with circuit-level QEC (`physics=circuit`) |

Chain them with dependencies, e.g.
`sbatch --dependency=afterok:<pretrain job id> .../layout_train_gpu.sbatch`.
Step 2 uses the encoder from step 1 when it exists.

**From the architecture search to the layout.** Run the search on CPU nodes
first (e.g. `experiment=toy_search_array`, or
`alphaqchip --profile hpc search search=toy_heterogeneous physics=circuit`).
Then lay out its best designs on a GPU by adding
`layout.search_run=$ALPHAQCHIP_RESULTS/runs/<search run> layout.search_top=5`
to step 2 or 3 (`slurm.command` or a copy of the experiment). Add
`layout.search_train=true` to also train on them. The designs are rebuilt
exactly from their genomes.

**Time limits and pre-emption.** Training checkpoints every 25 iterations to
`$ALPHAQCHIP_SCRATCH/layout/<layout.name>/latest.pt`. SLURM sends `USR1` ten
minutes before the limit (`--signal=USR1@600`); training then stops with a
checkpoint and exits with code 4, and the job requeues itself
(`scontrol requeue`) and continues with `layout.resume=auto`. A new job with
the same `layout.name` also resumes. `ppo.iterations` is the total, so resumed
runs stop at the same point. Start from scratch with another `layout.name`
or by deleting the scratch directory.

**Monitoring.** One line per iteration in the job log (netlist, mean and best
cost, regular-lattice cost, KL, entropy, seconds);
`$ALPHAQCHIP_SCRATCH/layout/<name>/metrics.jsonl` holds every iteration across
restarts. The run directory (`$ALPHAQCHIP_RESULTS/runs/*-layout-train-*`) gets
`report.md` (agent vs baselines per netlist, then the full-pipeline check),
`layouts/<netlist>/<method>.json` (positions in metres, metrics),
`plots/<netlist>.png`, `results.json`, `metrics.jsonl` and
`checkpoints/policy.pt`.

**Sizing.** GPU memory in updates is about `layout.ppo.max_forward_batch`
(default 512 samples per forward/backward pass) times the activation memory
per sample: 5 MB at d = 3 (68 x 68 canvas), 12 MB at d = 5 (104 x 104) and
19 MB at d = 7 (128 x 128), measured from the saved tensors of the backward
pass. That is about 3, 6 and 10 GB, plus under 2 GB of replayed observations
with the `cluster` settings. If a GPU runs out of memory, lower
`max_forward_batch`; `ppo.envs` mostly affects speed and gradient noise.
On CPU-only nodes use `layout.device=cpu` (correct, much slower).

**Reproducibility.** `layout.seed` (default: the global `seed`) fixes the
policy initialisation and sampling; the checkpoint stores the random states.
GPU kernels are not bitwise deterministic, so two runs with the same seed can
differ slightly.

## Discovery campaign (order of jobs)

The discovery engine (`docs/discovery.md`) screens the room-temperature design
space on a CPU array and escalates the best designs in one follow-up job. A tag
ties the shards to the campaign that merges them:

```bash
make install-cce                                   # once: PyCCE environment for the bath limits
export DISCOVERY_TAG=disc$(date +%Y%m%d%H%M)
alphaqchip --profile hpc slurm-generate experiment=discovery_screen_array   # 16 x 3,840 designs
alphaqchip --profile hpc slurm-generate experiment=discovery_campaign_cpu   # merge + escalate
jid=$(sbatch --parsable "$ALPHAQCHIP_RESULTS/slurm/discovery_screen_array.sbatch")
sbatch --dependency=afterok:$jid "$ALPHAQCHIP_RESULTS/slurm/discovery_campaign_cpu.sbatch"
alphaqchip --profile hpc slurm-generate experiment=dft_hyperfine_nc60       # N@C60 hyperfine (PySCF)
```

The campaign lists the jobs it cannot run itself (DFT, GPU layout training) with
their commands; it never submits anything.

## Generating jobs

```bash
alphaqchip --profile hpc slurm-generate experiment=toy_demo_cpu       # 1 CPU job
alphaqchip --profile hpc slurm-generate experiment=toy_search_array   # CPU job array (10 seeds)
alphaqchip --profile hpc slurm-generate experiment=nequip_fullerene   # 1 node, 1 GPU
alphaqchip --profile hpc slurm-generate experiment=mace_multi_gpu_md  # 1 node, 4 GPUs (template)
alphaqchip --profile hpc slurm-generate experiment=layout_train_gpu   # 1 GPU, resumable PPO (layout agent)
alphaqchip --profile hpc slurm-generate experiment=discovery_screen_array  # CPU array: discovery screen
alphaqchip --profile hpc slurm-generate experiment=discovery_campaign_cpu  # campaign over the shards
alphaqchip --profile hpc slurm-generate experiment=dft_hyperfine_nc60      # hyperfine DFT (PySCF)
sbatch "$ALPHAQCHIP_RESULTS/slurm/toy_search_array.sbatch"
```

Override resources on the command line, e.g.
`slurm.cpus_per_task=16 slurm.mem=128G slurm.time=48:00:00 slurm.gpu_type=a100`
(only set `gpu_type` if the site requires it). Containers:
`slurm.container='{image: /path/aqc.sif, binds: [/project, /scratch]}'`
(rendered as `apptainer exec [--nv] ...`).

Searches use every allocated core: the hpc profile sets
`search.workers` from `SLURM_CPUS_PER_TASK`. The results do not depend on the
worker count.

Every script: `set -euo pipefail`, checks `ALPHAQCHIP_*` variables, activates
the environment, logs job id / host / GPUs, then runs the payload. Examples
generated from the configs are committed in `slurm/` and syntax-checked by the
test suite.

## External databases on clusters

Compute nodes usually have no internet access. Fetch database records on a
login node (they are cached under `$ALPHAQCHIP_DATA/cache/databases`), then
run jobs with `ALPHAQCHIP_OFFLINE=1`:

```bash
alphaqchip db structure mp:mp-667273 --save "$ALPHAQCHIP_DATA/atomistics/c60_fcc.extxyz"   # login node
export ALPHAQCHIP_OFFLINE=1                                                               # in job scripts
```

Uncached queries then fail immediately with exit code 3 instead of hanging.

## Reproducibility

* `run_record.json` per run: resolved config + hash, git commit + dirty flag,
  code fingerprint (hash of the package sources, works without `.git`),
  package/simulator versions, hardware (CPU, memory, `nvidia-smi` GPUs), all
  `SLURM_*` variables, walltime, artifact SHA-256.
* Seeds: `seed=` sets the global seed; Monte Carlo draws are keyed by the
  physical design's hash (common random numbers), so evaluation results do not
  depend on evaluation order or parallelisation.
* Checkpoints: NSGA-II writes `checkpoint.json` atomically after every
  generation (RNG state, population, evaluated archive). Resume after
  pre-emption with `run.resume=<run directory>`; tests verify a resumed run
  equals an uninterrupted one.

## Results

```python
import os
from alphaqchip.data.store import ResultsDatabase
db = ResultsDatabase(os.environ["ALPHAQCHIP_RESULTS"])    # pip install -e ".[analysis]"
db.query("SELECT family, min(\"out.noise.p_eff\") FROM evaluations GROUP BY family")
```
