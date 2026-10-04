#!/usr/bin/env python
"""Render an sbatch script for an experiment (same as ``alphaqchip slurm-generate``).

Examples:
    python scripts/generate_slurm.py experiment=nequip_fullerene
    python scripts/generate_slurm.py experiment=toy_search_array slurm.partition=cpu --output job.sh
"""

import sys

from alphaqchip.cli.main import main

if __name__ == "__main__":
    raise SystemExit(main(["slurm-generate", *sys.argv[1:]]))
