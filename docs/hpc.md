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

## Generating jobs

```bash
alphaqchip --profile hpc slurm-generate experiment=toy_demo_cpu       # 1 CPU job
alphaqchip --profile hpc slurm-generate experiment=toy_search_array   # CPU job array (10 seeds)
alphaqchip --profile hpc slurm-generate experiment=nequip_fullerene   # 1 node, 1 GPU
alphaqchip --profile hpc slurm-generate experiment=mace_multi_gpu_md  # 1 node, 4 GPUs (template)
sbatch "$ALPHAQCHIP_RESULTS/slurm/toy_search_array.sbatch"
```

Override resources on the command line, e.g.
`slurm.cpus_per_task=16 slurm.mem=128G slurm.time=48:00:00 slurm.gpu_type=a100`
(only set `gpu_type` if the site requires it). Containers:
`slurm.container='{image: /path/aqc.sif, binds: [/project, /scratch]}'`
(rendered as `apptainer exec [--nv] ...`).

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
