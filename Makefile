# Convenience targets. Every target is a thin wrapper around a documented command.
PY ?= .venv/bin/python
CLI ?= .venv/bin/alphaqchip

.PHONY: install install-cpu lint format typecheck test test-all test-network check demo search slurm-examples clean-results

install:            ## base + dev tools
	uv pip install --python $(PY) -e ".[dev]"

install-cpu:        ## everything that runs on a laptop (QuTiP, Stim, PyMatching, ASE, DuckDB, plots)
	uv pip install --python $(PY) -e ".[dev,cpu,notebooks]"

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

slurm-examples:     ## regenerate the committed example job scripts
	$(CLI) slurm-generate experiment=nequip_fullerene --output slurm/example_gpu_job.sh
	$(CLI) slurm-generate experiment=toy_demo_cpu --output slurm/example_cpu_job.sh
	$(CLI) slurm-generate experiment=toy_search_array --output slurm/example_array_job.sh
	$(CLI) slurm-generate experiment=mace_multi_gpu_md --output slurm/example_multi_gpu_job.sh

clean-results:
	rm -rf results/runs
