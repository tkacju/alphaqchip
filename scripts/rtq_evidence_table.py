#!/usr/bin/env python
"""Render docs/rt_ququart/evidence_matrix.yaml as a cited markdown evidence matrix.

    python scripts/rtq_evidence_table.py

Writes docs/rt_ququart/evidence_matrix.md (generated; edit the YAML, not the markdown).
"""

from __future__ import annotations

from pathlib import Path

import yaml

DOC = Path("docs/rt_ququart")
FIELDS = [
    ("status", "Status / version"),
    ("access", "What was read"),
    ("group", "Author group"),
    ("material", "Material"),
    ("isotope", "Isotope"),
    ("host", "Host / concentration"),
    ("orientation", "Orientation"),
    ("temperature_K", "Temperature (K)"),
    ("field", "Field / band"),
    ("measurement", "Ensemble or single"),
    ("manifold", "Computational manifold"),
    ("spin_hamiltonian", "Spin Hamiltonian"),
    ("T1", "T1"),
    ("T2star", "T2*"),
    ("T2_echo", "Echo T2"),
    ("protected_coherence", "Protected coherence"),
    ("state_lifetime", "State lifetime"),
    ("detectability", "Signal detectability (not a T2)"),
    ("coherence_orders", "Transitions / coherence orders"),
    ("coupling", "Coupling"),
    ("encoded_dimension", "Encoded dimension"),
    ("storage_time", "Storage time"),
    ("transfer_fidelity", "Transfer fidelity"),
    ("initialisation", "Initialisation"),
    ("readout", "Readout"),
    ("averaging_uncertainty", "Averaging / uncertainty"),
    ("demonstrated", "Demonstrated (measured)"),
    ("simulated", "Simulated"),
    ("proposed", "Proposed (untested)"),
    ("negative", "Negative result"),
    ("not_reported", "Not reported"),
    ("missing", "Missing for this study"),
    ("exposure_degradation", "Optical / thermal exposure"),
    ("caveats", "Caveats"),
    ("caveat", "Caveat"),
    ("relevance", "Relevance here"),
    ("related", "Related"),
    ("role", "Role"),
    ("preprint", "Preprint / versions"),
]


def fmt(v: object) -> str:
    if isinstance(v, list):
        return "; ".join(str(x) for x in v)
    return str(v)


def main() -> None:
    ev = yaml.safe_load((DOC / "evidence_matrix.yaml").read_text())
    out = ["# Evidence matrix: room-temperature ququart study (2026-10-20)", "",
           "Generated from `evidence_matrix.yaml` by `scripts/rtq_evidence_table.py`; edit the "
           "YAML.", "",
           "**How to read the matrix:**",
           "- Values are as read in the source, with the conditions stated there.",
           "- **What was read** says whether this is the full text, the supplied text, the "
           "abstract or a secondary description.",
           "- Measured, simulated and proposed results are listed separately.",
           "- A preprint and its published version are one entry.",
           "- *n.r.* means not reported in the material read.", ""]
    out += ["## Summary table", "",
            "| id | source | read | system and conditions | room-temperature relevance |",
            "|---|---|---|---|---|"]
    def cell(text: str, n: int) -> str:
        text = text.replace("|", "\\|")
        return text if len(text) <= n else text[: n - 1] + "..."

    for s in ev["sources"]:
        cond = ", ".join(fmt(s[k]) for k in ("material", "temperature_K") if k in s)
        key = next((k for k in ("demonstrated", "negative", "simulated", "transfer_fidelity")
                    if k in s), None)
        rt = fmt(s[key]) if key else ""
        first = s["citation"].split(",")[0].replace(" et al.", "")
        out.append(f"| `{s['id']}` | {first} et al., doi {s.get('doi', '')} | "
                   f"{cell(fmt(s.get('access', '')), 90)} | {cell(cond, 180)} | "
                   f"{cell(rt, 260)} |")
    out += ["", "## Full entries", ""]
    for s in ev["sources"]:
        out += [f"### `{s['id']}`", "", f"{s['citation']}. doi: {s.get('doi', '')}", ""]
        for key, label in FIELDS:
            if key in s:
                out.append(f"- **{label}:** {fmt(s[key])}")
        if "used_in" in s:
            out.append(f"- **Used in:** {fmt(s['used_in'])}")
        out.append("")
    out += ["## Parameters taken from the literature", "", "| parameter | value | source |",
            "|---|---|---|"]
    for p in ev["parameters"]:
        out.append(f"| {p['name']} | {p.get('value', '')} | {p['source']} |")
    out += ["", "## Recorded absences (searched, not found)", ""]
    out += [f"- {a}" for a in ev["absences"]]
    out.append("")
    (DOC / "evidence_matrix.md").write_text("\n".join(out))
    print("written", len(out), "lines")


if __name__ == "__main__":
    main()
