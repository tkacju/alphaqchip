"""Phase II, step 0: reproduce the PR #12 and PR #13 benchmark numbers from their own commits.

**Method.** Each PR head is exported with ``git archive`` into a scratch directory (no worktree,
no checkout, nothing tracked is touched). The PR's own scripts run there with that tree's
``src`` on PYTHONPATH. Every number in each regenerated JSON is compared with the snapshot
committed at that head. Comparison: relative tolerance 1e-9 plus absolute 1e-12; keys naming
wall time or runtime are skipped.

**Prerequisites.** Some PR #12 scripts read git-ignored outputs of earlier scripts:
- rt_phase0_audit.py reads results/verification/verification.json, written by PR #9's
  verify_best_results.py;
- rt_platform_slices.py reads the phase-0 output.

``PREREQUISITES`` runs such scripts first, once per exported tree. The job order runs the
phase-0 audit before the slices.

Output: docs/phase2/data/reproduction.json (per script: status, compared numbers, maximum
deviation, first mismatches, runtime, prerequisites run).

    python scripts/phase2_reproduce.py --scratch <dir> [--skip-slow]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import tarfile
import time
from io import BytesIO
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "phase2" / "data"
SKIP = ("wall", "runtime", "elapsed", "time_s", "generated")
RTOL, ATOL = 1e-9, 1e-12

#: (label, commit, script, produced file (relative to the tree), committed reference, slow)
JOBS = [
    ("PR12 phase-0 audit", "rt-logical-qubit", "scripts/rt_phase0_audit.py",
     "results/baseline_2026-10-11/phase0_audit.json", "docs/rt_program/data/phase0_audit.json",
     False),
    ("PR12 platform slices", "rt-logical-qubit", "scripts/rt_platform_slices.py",
     "results/rt_program/platform_slices.json", "docs/rt_program/data/platform_slices.json",
     False),
    ("PR12 C9H8O update", "rt-logical-qubit", "scripts/rt_c9h8o_update.py",
     "results/rt_program/c9h8o_update.json", "docs/rt_program/data/c9h8o_update.json", False),
    ("PR12 NV slice", "rt-logical-qubit", "scripts/rt_nv_slice.py",
     "results/rt_program/nv_slice.json", "docs/rt_program/data/nv_slice.json", True),
    ("PR13 stage 1", "architecture-breakthrough", "scripts/arch_stage1.py",
     "docs/arch_program/data/stage1.json", "docs/arch_program/data/stage1.json", False),
    ("PR13 stage 2", "architecture-breakthrough", "scripts/arch_stage2.py",
     "docs/arch_program/data/stage2.json", "docs/arch_program/data/stage2.json", False),
    ("PR13 stage 3", "architecture-breakthrough", "scripts/arch_stage3.py",
     "docs/arch_program/data/stage3.json", "docs/arch_program/data/stage3.json", False),
    ("PR13 search", "architecture-breakthrough", "scripts/arch_search.py",
     "docs/arch_program/data/pareto.json", "docs/arch_program/data/pareto.json", False),
    ("PR13 adversarial", "architecture-breakthrough", "scripts/arch_adversarial.py",
     "docs/arch_program/data/adversarial.json", "docs/arch_program/data/adversarial.json",
     False),
    ("PR13 coherence opportunity", "architecture-breakthrough",
     "scripts/arch_coherence_opportunity.py", "docs/arch_program/data/coherence_opportunity.json",
     "docs/arch_program/data/coherence_opportunity.json", False),
]


#: scripts that must run first in a tree (once), because the job reads their git-ignored output
PREREQUISITES: dict[str, tuple[str, ...]] = {
    "PR12 phase-0 audit": ("scripts/verify_best_results.py",),
}


def git(*args: str) -> bytes:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True).stdout


def export(commit: str, dest: Path) -> str:
    sha = git("rev-parse", commit).decode().strip()
    if not (dest / ".exported").exists():
        dest.mkdir(parents=True, exist_ok=True)
        data = git("archive", "--format=tar", sha)
        with tarfile.open(fileobj=BytesIO(data)) as tf:
            tf.extractall(dest, filter="data")
        (dest / ".exported").write_text(sha)
    return sha


def compare(a: Any, b: Any, path: str = "") -> tuple[int, float, list[str]]:
    """(numbers compared, max relative deviation, mismatch descriptions)."""
    if isinstance(a, dict) and isinstance(b, dict):
        n, dev, bad = 0, 0.0, []
        for k in sorted(set(a) | set(b)):
            if any(s in k.lower() for s in SKIP):
                continue
            if k not in a or k not in b:
                bad.append(f"{path}/{k}: key only in {'new' if k in a else 'reference'}")
                continue
            n2, d2, b2 = compare(a[k], b[k], f"{path}/{k}")
            n, dev, bad = n + n2, max(dev, d2), bad + b2
        return n, dev, bad
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return 0, math.inf, [f"{path}: length {len(a)} vs {len(b)}"]
        n, dev, bad = 0, 0.0, []
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            n2, d2, b2 = compare(x, y, f"{path}[{i}]")
            n, dev, bad = n + n2, max(dev, d2), bad + b2
        return n, dev, bad
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        fa, fb = float(a), float(b)
        if math.isnan(fa) and math.isnan(fb):
            return 1, 0.0, []
        if math.isinf(fa) or math.isinf(fb):
            ok = fa == fb
            return 1, (0.0 if ok else math.inf), ([] if ok else [f"{path}: {fa} vs {fb}"])
        diff = abs(fa - fb)
        rel = diff / max(abs(fb), 1e-300)
        ok = diff <= ATOL + RTOL * abs(fb)
        return 1, (0.0 if diff <= ATOL else rel), ([] if ok else [f"{path}: {fa!r} vs {fb!r}"])
    if a != b:
        return 0, 0.0, [f"{path}: {str(a)[:60]!r} vs {str(b)[:60]!r}"]
    return 0, 0.0, []


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", required=True)
    ap.add_argument("--skip-slow", action="store_true")
    ap.add_argument("--python", default=sys.executable)
    args = ap.parse_args()
    scratch = Path(args.scratch)
    results: list[dict[str, Any]] = []
    done: set[tuple[str, str]] = set()
    for label, commit, script, produced, reference, slow in JOBS:
        tree = scratch / commit
        sha = export(commit, tree)
        ref = json.loads(git("show", f"{sha}:{reference}"))
        row: dict[str, Any] = {"label": label, "commit": sha, "script": script}
        if slow and args.skip_slow:
            row["status"] = "skipped (slow)"
            results.append(row)
            continue
        env = dict(os.environ, PYTHONPATH=str(tree / "src"), PYTHONHASHSEED="0")
        pre_rows = []
        for pre in PREREQUISITES.get(label, ()):
            if (commit, pre) in done:
                continue
            t0 = time.time()
            proc = subprocess.run([args.python, pre], cwd=tree, env=env, capture_output=True,
                                  text=True)
            pre_rows.append({"script": pre, "returncode": proc.returncode,
                             "runtime_s": time.time() - t0})
            done.add((commit, pre))
        if pre_rows:
            row["prerequisites"] = pre_rows
        if any(r["returncode"] != 0 for r in pre_rows):
            row["status"] = "prerequisite failed"
            results.append(row)
            continue
        t0 = time.time()
        proc = subprocess.run([args.python, script], cwd=tree, env=env, capture_output=True,
                              text=True)
        row["runtime_s"] = time.time() - t0
        if proc.returncode != 0:
            row["status"] = "script failed"
            row["stderr_tail"] = proc.stderr[-1500:]
            results.append(row)
            continue
        new = json.loads((tree / produced).read_text())
        n, dev, bad = compare(new, ref)
        row.update({"numbers_compared": n, "max_relative_deviation": dev,
                    "mismatches": len(bad), "first_mismatches": bad[:8],
                    "status": "reproduced" if not bad else "differs"})
        results.append(row)
        print(f"{label}: {row['status']} ({n} numbers, max rel dev {dev:.1e}, "
              f"{row['runtime_s']:.0f} s)", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    meta = {"tolerance": {"rtol": RTOL, "atol": ATOL, "skipped_keys": SKIP},
            "python": sys.version.split()[0]}
    try:
        import numpy
        import pymatching
        import scipy
        import stim

        meta["packages"] = {"numpy": numpy.__version__, "scipy": scipy.__version__,
                            "stim": stim.__version__, "pymatching": pymatching.__version__}
    except ImportError:
        pass
    (OUT / "reproduction.json").write_text(json.dumps({"meta": meta, "jobs": results},
                                                      indent=1, default=float))


if __name__ == "__main__":
    main()
