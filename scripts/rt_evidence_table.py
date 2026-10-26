"""Render the evidence database (configs/evidence/*.yaml) as a comparative markdown table
(deliverable 1): one section per platform, every record with value, conditions, method,
single/ensemble basis, provenance, verification level and primary reference.

    PYTHONPATH=src python scripts/rt_evidence_table.py > docs/rt_program/evidence_table.md
"""

from __future__ import annotations

from collections import defaultdict

from alphaqchip.evidence import load_evidence


def fmt(v: object) -> str:
    return "" if v is None else str(v).replace("|", "/")


def main() -> None:
    db = load_evidence()
    by = defaultdict(list)
    for r in db.records:
        by[r.platform].append(r)
    usable = sum(r.usable_as_parameter for r in db.records)
    print("# AlphaQChip evidence database: room-temperature program\n")
    print(
        f"{len(db.records)} records, {usable} usable as simulator parameters "
        "(measured/transferred/computed "
        "and verified from the full text or the 2026-10-09 library). Abstract-only and unknown "
        "records are "
        "kept to document what is missing; they never enter a simulation.\n"
    )
    for plat in sorted(by):
        rs = by[plat]
        print(f"## {plat} ({len(rs)} records, {sum(r.usable_as_parameter for r in rs)} usable)\n")
        print(
            "| id | quantity | value | T (K) | B (T) | basis | method | provenance | verified | "
            "usable | reference |"
        )
        print("|---|---|---|---|---|---|---|---|---|---|---|")
        for r in rs:
            val = "" if r.value is None else f"{r.value:g} {r.unit or ''}".strip()
            if r.uncertainty is not None:
                val += f" ± {r.uncertainty:g}"
            ref = (
                r.reference
                + (f", doi:{r.doi}" if r.doi else "")
                + (f", arXiv:{r.arxiv}" if r.arxiv else "")
            )
            print(
                f"| {r.id} | {r.quantity} | {fmt(val)} | {fmt(r.temperature_K)} | "
                f"{fmt(r.field_T)} | {r.basis} | "
                f"{fmt(r.method)[:90]} | {r.provenance} | {r.verified_from} | "
                f"{'yes' if r.usable_as_parameter else 'no'} | "
                f"{fmt(ref)} |"
            )
        print()


if __name__ == "__main__":
    main()
