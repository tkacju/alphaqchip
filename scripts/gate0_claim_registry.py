"""Experimental Gate 0, WS1: validate and render the claim registry.

**Modes:**
- ``--fill-commits``: set each claim's ``commit`` to the last commit that wrote its first
  output, from git history. The edit is textual, so the YAML keeps its comments and layout.
  Outputs that are not yet committed are left as they are.
- **Default:** validate the registry, run the evidence-coverage check and the commit check,
  list orphan references, and write:
  - ``docs/experimental_gate0/claim_registry.md``;
  - ``docs/experimental_gate0/data/claim_registry_checks.json``.

Exits non-zero if validation or coverage fails.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

from alphaqchip import registry as rg

OUT = Path("docs/experimental_gate0")


def last_commit(path: str) -> str | None:
    p = path.split("#")[0]
    res = subprocess.run(["git", "log", "-1", "--format=%h", "--abbrev=7", "--", p],
                         capture_output=True, text=True)
    sha = res.stdout.strip()
    if not sha:
        return None
    dirty = subprocess.run(["git", "status", "--porcelain", "--", p], capture_output=True,
                           text=True).stdout.strip()
    return None if dirty else sha


def fill_commits() -> int:
    reg = rg.load()
    text = rg.REGISTRY.read_text()
    changed = 0
    for c in reg.claims:
        if not c.outputs:
            continue
        sha = last_commit(c.outputs[0])
        if sha is None or c.commit == sha:
            continue
        start = text.index(f"  - id: {c.id}\n")
        end = text.find("\n  - id: ", start + 1)
        end = len(text) if end < 0 else end
        block = text[start:end]
        if re.search(r"^    commit: .*$", block, flags=re.M):
            block = re.sub(r"^    commit: .*$", f'    commit: "{sha}"', block, flags=re.M)
        else:
            block = re.sub(r"^(    outputs: .*)$", rf'\1\n    commit: "{sha}"', block, count=1,
                           flags=re.M)
        text = text[:start] + block + text[end:]
        changed += 1
    rg.REGISTRY.write_text(text)
    return changed


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fill-commits", action="store_true")
    args = ap.parse_args()
    if args.fill_commits:
        print(f"commits filled: {fill_commits()}")
        return
    reg = rg.load()
    errors = rg.validate(reg)
    index = rg.evidence_index()
    cov = rg.coverage(reg.parameters, index)
    commits = rg.commit_mismatches(reg)
    orphans = rg.orphan_references(reg, index)
    (OUT / "claim_registry.md").write_text(rg.render(reg, cov))
    (OUT / "data").mkdir(parents=True, exist_ok=True)
    (OUT / "data" / "claim_registry_checks.json").write_text(json.dumps({
        "claims": len(reg.claims), "parameters": len(reg.parameters),
        "evidence_records": len(index), "validation_errors": errors,
        "coverage_unacknowledged": [vars(f) for f in cov["unacknowledged"]],
        "coverage_missing_evidence": cov["missing_evidence"],
        "coverage_matches": cov["matched"], "commit_mismatches": commits,
        "orphan_references": orphans,
        "status_counts": {s: sum(1 for c in reg.claims if c.status == s)
                          for s in sorted({c.status for c in reg.claims})},
    }, indent=1, default=str))
    print(f"{len(reg.claims)} claims, {len(reg.parameters)} parameters, {len(index)} evidence "
          f"records; validation errors {len(errors)}; unacknowledged coverage "
          f"{len(cov['unacknowledged'])}; commit mismatches "
          f"{'n/a' if commits is None else len(commits)}; orphan references {len(orphans)}")
    for e in errors + [str(vars(f)) for f in cov["unacknowledged"]] + (commits or []):
        print("  ", e)
    sys.exit(1 if errors or cov["unacknowledged"] or cov["missing_evidence"] or commits else 0)


if __name__ == "__main__":
    main()
