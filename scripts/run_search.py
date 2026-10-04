#!/usr/bin/env python
"""Run a search (same as ``alphaqchip search``).

Examples:
    python scripts/run_search.py search=toy_room_temperature
    python scripts/run_search.py search=toy_comparison
    python scripts/run_search.py search=toy_room_temperature run.resume=results/runs/<run-id>
"""

import sys

from alphaqchip.cli.main import main

if __name__ == "__main__":
    raise SystemExit(main(["search", *sys.argv[1:]]))
