# Convenience targets. Every target is a thin wrapper around a documented command.
PY ?= .venv/bin/python
CLI ?= .venv/bin/alphaqchip

.PHONY: install install-cpu install-layout install-cce lint format typecheck test test-all test-network check demo search layout-smoke layout-demo slurm-examples clean-results

install:            ## base + dev tools
	uv pip install --python $(PY) -e ".[dev]"

install-cpu:        ## everything that runs on a laptop (QuTiP, Stim, PyMatching, ASE, DuckDB, plots)
	uv pip install --python $(PY) -e ".[dev,cpu,notebooks]"

install-layout:     ## layout agent (PyTorch; CPU / Apple GPU locally; on clusters see docs/hpc.md)
	uv pip install --python $(PY) -e ".[dev,layout]"

install-cce:        ## pinned PyCCE environment (.venv-cce) for bath-limited T2 (scripts/cce_t2.py)
	uv venv --python 3.11 .venv-cce
	uv pip install --python .venv-cce/bin/python "pycce==1.1.1" "numpy==1.26.4" "scipy==1.11.4" "pandas==2.0.3" "numba==0.59.1" "ase==3.23.0"

lint:
	$(PY) -m ruff check src tests scripts

format:
	$(PY) -m ruff format src tests scripts

typecheck:
	$(PY) -m mypy

test:               ## fast suite (CPU only, no notebooks)
	$(PY) -m pytest -q

test-all:           ## fast suite + notebook execution (no network)
	$(PY) -m pytest -q -m "not network"

test-network:       ## live checks against external databases
	$(PY) -m pytest -q -m network

check: lint typecheck test

demo:               ## toy comparison of seed architectures (TOY / NOT EXPERIMENTAL DATA)
	$(CLI) demo

search:             ## toy NSGA-II search at 300 K
	$(CLI) search search=toy_room_temperature

layout-smoke:       ## layout agent end to end in about a minute (CPU, TOY)
	$(CLI) layout train layout=smoke

layout-demo:        ## layout agent demo: SiC with in-plane fields (~30 min on an Apple GPU, TOY)
	$(CLI) layout train layout=anisotropic_sic

slurm-examples:     ## regenerate the committed example job scripts
	$(CLI) slurm-generate experiment=nequip_fullerene --output slurm/example_gpu_job.sh
	$(CLI) slurm-generate experiment=toy_demo_cpu --output slurm/example_cpu_job.sh
	$(CLI) slurm-generate experiment=toy_search_array --output slurm/example_array_job.sh
	$(CLI) slurm-generate experiment=mace_multi_gpu_md --output slurm/example_multi_gpu_job.sh
	$(CLI) slurm-generate experiment=layout_train_gpu --output slurm/example_layout_gpu_job.sh

clean-results:
	rm -rf results/runs
