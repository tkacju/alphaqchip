"""Experimental Gate 0, WS1: numerical reproducibility of PRs #12-#16 on the current code.

**Method.**
- The current tree (tracked files plus untracked, not ignored) is copied twice into a
  scratch directory, one copy per decoder mode: ``ALPHAQCHIP_DECODER=legacy`` and ``ml``.
- Fast, deterministic scripts from each PR are rerun there. Groups run in parallel; the
  scripts within a group run in order, because later scripts read earlier outputs.
- Every number in each regenerated JSON is compared with the snapshot committed at HEAD.
  The comparison is ``phase2_reproduce.compare``: relative tolerance 1e-9 plus absolute 1e-12,
  with wall-time keys skipped.

**What a pass means.**
- **Legacy mode:** the current code reproduces the committed numbers exactly, so the Gate 0
  changes alter nothing else.
- **ML mode:** only outputs with d = 3 points under the ZZ channel may differ. The mismatch
  paths are listed so this can be checked (``docs/experimental_gate0/decoder_correction.md``).

The slow scripts (island and flag-channel runs of 10-70 min each) are not rerun here. Their
reproduction is documented in the phase that produced them.

Output: docs/experimental_gate0/data/reproduction.json.
Usage: python scripts/gate0_reproduce.py --scratch <dir> [--workers 6]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

from phase2_reproduce import ATOL, RTOL, SKIP, compare

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "experimental_gate0" / "data"

#: group -> [(PR, script with arguments, produced file, committed reference)]; in order
GROUPS: dict[str, list[tuple[str, str, str, str]]] = {
    "rt": [
        ("PR #12 (prerequisite, PR #9)", "scripts/verify_best_results.py", "", ""),
        ("PR #12", "scripts/rt_phase0_audit.py", "results/baseline_2026-10-11/phase0_audit.json",
         "docs/rt_program/data/phase0_audit.json"),
        ("PR #12", "scripts/rt_c9h8o_update.py", "results/rt_program/c9h8o_update.json",
         "docs/rt_program/data/c9h8o_update.json"),
    ],
    "arch": [
        ("PR #13", f"scripts/arch_{s}.py", f"docs/arch_program/data/{o}.json",
         f"docs/arch_program/data/{o}.json")
        for s, o in (("stage1", "stage1"), ("stage2", "stage2"), ("stage3", "stage3"),
                     ("search", "pareto"), ("adversarial", "adversarial"),
                     ("coherence_opportunity", "coherence_opportunity"))
    ],
    "phase2": [
        ("PR #14", f"scripts/phase2_{s}.py", f"docs/phase2/data/{s}.json",
         f"docs/phase2/data/{s}.json")
        for s in ("candidates_ab", "sic_benchmark", "backaction_whatif", "qec_metrics")
    ],
    "phase3": [
        ("PR #15", f"scripts/phase3_{s}.py", f"docs/phase3/data/{o}.json",
         f"docs/phase3/data/{o}.json")
        for s, o in (("optics_validation", "optics_validation"), ("pair_gates", "pair_gates"),
                     ("pair_qec", "pair_qec"), ("e1_protocol", "e1_protocol"))
    ],
    "phase4": [
        ("PR #16", "scripts/phase4_nv_control.py part1", "docs/phase4/data/nv_control_part1.json",
         "docs/phase4/data/nv_control_part1.json"),
        ("PR #16", "scripts/phase4_nv_control.py part2 part3 part4",
         "docs/phase4/data/nv_control_part2_part3_part4.json",
         "docs/phase4/data/nv_control_part2_part3_part4.json"),
        ("PR #16", "scripts/phase4_e1.py", "docs/phase4/data/e1.json", "docs/phase4/data/e1.json"),
        ("PR #16", "scripts/phase4_m4a.py", "docs/phase4/data/m4a.json",
         "docs/phase4/data/m4a.json"),
    ],
}


def git(*args: str) -> bytes:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True).stdout


def copy_tree(dest: Path) -> None:
    """Tracked files plus untracked, not-ignored files of the working tree."""
    if dest.exists():
        shutil.rmtree(dest)
    files = git("ls-files", "-z", "-c", "-o", "--exclude-standard").decode().split("\0")
    for f in files:
        if not f:
            continue
        src = ROOT / f
        if not src.is_file():
            continue
        (dest / f).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest / f)


def run_group(args: tuple[str, str, Path, str]) -> list[dict[str, Any]]:
    group, mode, tree, python = args
    env = dict(os.environ, PYTHONPATH=str(tree / "src"), PYTHONHASHSEED="0",
               ALPHAQCHIP_DECODER=mode)
    rows = []
    for pr, script, produced, reference in GROUPS[group]:
        row: dict[str, Any] = {"group": group, "mode": mode, "pr": pr, "script": script}
        t0 = time.time()
        proc = subprocess.run([python, *script.split()], cwd=tree, env=env, capture_output=True,
                              text=True)
        row["runtime_s"] = time.time() - t0
        if proc.returncode != 0:
            row.update({"status": "script failed", "stderr_tail": proc.stderr[-1500:]})
            rows.append(row)
            break
        if not produced:
            row["status"] = "prerequisite ran"
            rows.append(row)
            continue
        ref = json.loads(git("show", f"HEAD:{reference}"))
        new = json.loads((tree / produced).read_text())
        n, dev, bad = compare(new, ref)
        row.update({"reference": reference, "numbers_compared": n,
                    "max_relative_deviation": dev, "mismatches": len(bad),
                    "first_mismatches": bad[:12],
                    "status": "reproduced" if not bad else "differs"})
        rows.append(row)
        print(f"{mode:6s} {pr} {script}: {row['status']} ({n} numbers, {len(bad)} mismatches, "
              f"{row['runtime_s']:.0f} s)", flush=True)
    return rows


#: a mismatch path that belongs to a d = 3 point or to a ratio involving d = 3
D3_PATH = re.compile(r"(points\[0\]|surface\[0\]|repetition\[0\]|Lambda\[0\]|/3:|/3/|3->5|/3$)")


def classify(rows: list[dict[str, Any]], scratch: Path) -> None:
    """For every job that differs, compare in full and count the mismatches that are not at
    d = 3 (the decoder correction may only change d = 3 points and Lambda 3->5)."""
    for row in rows:
        if row.get("status") != "differs":
            continue
        script = row["script"]
        job = next(j for g in GROUPS.values() for j in g if j[1] == script)
        new = json.loads((scratch / row["mode"] / job[2]).read_text())
        ref = json.loads(git("show", f"HEAD:{job[3]}"))
        _, _, bad = compare(new, ref)
        other = [b for b in bad if not D3_PATH.search(b.split(": ")[0])]
        row["mismatches_total"] = len(bad)
        row["mismatches_not_d3"] = len(other)
        row["first_not_d3"] = other[:12]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", required=True)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--groups", default=",".join(GROUPS))
    ap.add_argument("--classify-only", action="store_true",
                    help="re-classify the mismatches of an existing run (no reruns)")
    args = ap.parse_args()
    scratch = Path(args.scratch).resolve()
    if args.classify_only:
        rep = json.loads((OUT / "reproduction.json").read_text())
        classify(rep["jobs"], scratch)
        (OUT / "reproduction.json").write_text(json.dumps(rep, indent=1, default=float))
        print([(r["mode"], r["script"], r.get("mismatches_not_d3")) for r in rep["jobs"]
               if r["status"] == "differs"])
        return
    t0 = time.time()
    jobs = []
    for mode in ("legacy", "ml"):
        tree = scratch / mode
        copy_tree(tree)
        jobs += [(g, mode, tree, args.python) for g in args.groups.split(",")]
    with ProcessPoolExecutor(args.workers) as ex:
        rows = [r for res in ex.map(run_group, jobs) for r in res]
    head = git("rev-parse", "HEAD").decode().strip()
    dirty = bool(git("status", "--porcelain", "--untracked-files=no").strip())
    meta = {"head": head, "working_tree_modified": dirty,
            "tolerance": {"rtol": RTOL, "atol": ATOL, "skipped_keys": SKIP},
            "python": sys.version.split()[0], "wall_s": time.time() - t0}
    try:
        import numpy
        import pymatching
        import scipy
        import stim

        meta["packages"] = {"numpy": numpy.__version__, "scipy": scipy.__version__,
                            "stim": stim.__version__, "pymatching": pymatching.__version__}
    except ImportError:
        pass
    classify(rows, scratch)
    summary = {mode: {s: sum(1 for r in rows if r["mode"] == mode and r["status"] == s)
                      for s in ("reproduced", "differs", "script failed", "prerequisite ran")}
               for mode in ("legacy", "ml")}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "reproduction.json").write_text(json.dumps(
        {"meta": meta, "summary": summary, "jobs": rows}, indent=1, default=float))
    print(json.dumps(summary), f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
