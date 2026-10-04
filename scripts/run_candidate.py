#!/usr/bin/env python
"""Evaluate one architecture config (same as ``alphaqchip evaluate``).

Example:
    python scripts/run_candidate.py architecture=fullerene/full_15n_c60 temperature=300
"""

import sys

from alphaqchip.cli.main import main

if __name__ == "__main__":
    raise SystemExit(main(["evaluate", *sys.argv[1:]]))
