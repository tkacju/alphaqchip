"""Canonical claim registry and evidence-coverage check (Experimental Gate 0, WS1).

**The registry** (``configs/registry/claims.yaml``) records every headline physical claim of
the room-temperature program (PR #12), the architecture program (PR #13), Phases II-IV
(PRs #14-#16) and Gate 0. Each claim links to:
- its publication and specimen;
- its temperature and host;
- whether it is a measurement (literature only: the project has made none), a simulation, a
  derivation, an assumption or a decision;
- the code, the output and the commit that produced it;
- its limitations;
- its current validity, and the result that supersedes it.

Historical claims are never edited away. They are marked superseded, refuted or artefact and
point to what replaced them.

**The parameters** (same file) are the physical quantities the claims depend on, each declared
measured, assumed or missing.

**The coverage check** searches the repository's evidence library (every YAML record under
``configs/`` with a value and a reference) for each assumed or missing parameter. Every
matching record must be acknowledged, with a reason why it does not settle the parameter.
Phases II-III declared the nitrogen T2 unmeasured, yet the library held the 15N@C60
measurement (135 ms at 10 K, Brown 2011); this check fails on such an omission.

**Rules enforced** (``validate``):
- a project claim cannot be a measurement;
- an "external review" check needs a review file;
- superseded, refuted or artefact claims name an existing successor, with no cycles;
- every linked path exists, and JSON key paths resolve.
"""

from __future__ import annotations

import json
import re
import subprocess
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "configs" / "registry" / "claims.yaml"
REVIEWS = "docs/experimental_gate0/reviews/"

Program = Literal["literature", "strict_program", "rt_program", "arch_program", "phase2",
                  "phase3", "phase4", "gate0", "real_physics", "rt_ququart"]
Kind = Literal["measurement", "simulation", "derivation", "assumption", "decision"]
Status = Literal["valid", "conditional", "refined", "superseded", "refuted", "artefact",
                 "open"]
Check = Literal["none", "internal_cross_check", "published_measurement", "external_review"]
REPLACED: tuple[str, ...] = ("superseded", "refuted", "artefact")


class Publication(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    reference: str
    doi: str | None = None
    arxiv: str | None = None
    locator: str | None = None  # page, figure, table or section of the quoted number


class Claim(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    id: str = Field(pattern=r"^[A-Z0-9]+(-[A-Z0-9]+)+$")
    statement: str
    program: Program
    pr: int | None = None
    kind: Kind
    quantity: str | None = None
    value: str | None = None
    specimen: str
    temperature_K: str | None = None
    host: str | None = None
    publications: tuple[Publication, ...] = ()
    code: tuple[str, ...] = ()
    outputs: tuple[str, ...] = ()  # "path" or "path#key.path" (JSON)
    documents: tuple[str, ...] = ()
    commit: str | None = None  # the commit that last wrote the first output
    limitations: tuple[str, ...] = ()
    depends_on: tuple[str, ...] = ()  # parameter ids
    status: Status
    superseded_by: tuple[str, ...] = ()
    independent_check: Check = "none"
    review_files: tuple[str, ...] = ()
    notes: str | None = None


class Ack(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    record: str  # evidence record id, or "file#key.path"
    why_not_sufficient: str


class Parameter(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    id: str = Field(pattern=r"^P-[A-Z0-9-]+$")
    quantity: str
    system: str
    status: Literal["measured", "assumed", "missing"]
    search: tuple[tuple[str, ...], ...]  # any term set whose terms all occur in a record
    exclude: tuple[str, ...] = ()  # a record containing any of these is not a match
    evidence: tuple[str, ...] = ()  # records that measure it (status "measured")
    acknowledged: tuple[Ack, ...] = ()  # related records that do not settle it
    note: str | None = None


class Registry(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    version: int
    updated: str
    claims: tuple[Claim, ...]
    parameters: tuple[Parameter, ...]


def load(path: Path = REGISTRY) -> Registry:
    return Registry.model_validate(yaml.safe_load(path.read_text()))


# ---------------------------------------------------------------- validation of the links


def _split(link: str) -> tuple[str, str | None]:
    path, _, key = link.partition("#")
    return path.split(" §")[0].strip(), (key or None)


def _resolve(obj: Any, key: str) -> bool:
    for part in key.split("."):
        if isinstance(obj, dict) and part in obj:
            obj = obj[part]
        elif (isinstance(obj, list) and part.lstrip("-").isdigit()
              and -len(obj) <= int(part) < len(obj)):
            obj = obj[int(part)]
        else:
            return False
    return True


def validate(reg: Registry, root: Path = ROOT) -> list[str]:
    """Every rule violation, as text (empty: the registry is consistent)."""
    errors: list[str] = []
    ids = [c.id for c in reg.claims]
    pids = {p.id for p in reg.parameters}
    for dup in sorted({i for i in ids if ids.count(i) > 1}):
        errors.append(f"duplicate claim id {dup}")
    by_id = {c.id: c for c in reg.claims}
    json_cache: dict[str, Any] = {}
    for c in reg.claims:
        if c.kind == "measurement" and c.program != "literature":
            errors.append(f"{c.id}: a project claim cannot be a measurement (none was made)")
        if c.kind == "measurement" and not c.publications:
            errors.append(f"{c.id}: a measurement needs a publication")
        if c.program == "literature" and c.kind != "measurement":
            errors.append(f"{c.id}: literature records are measurements")
        if c.kind in ("simulation", "derivation") and not (c.code and c.outputs):
            errors.append(f"{c.id}: a {c.kind} needs code and an output")
        if c.status in REPLACED and not c.superseded_by:
            errors.append(f"{c.id}: status {c.status} needs superseded_by")
        if c.status in ("valid", "open") and c.superseded_by:
            errors.append(f"{c.id}: status {c.status} cannot have superseded_by")
        for s in c.superseded_by:
            if s not in by_id:
                errors.append(f"{c.id}: superseded_by {s} is not a claim")
        for d in c.depends_on:
            if d not in pids:
                errors.append(f"{c.id}: depends_on {d} is not a parameter")
        if c.independent_check == "external_review":
            if not c.review_files:
                errors.append(f"{c.id}: an external review needs review_files")
            for f in c.review_files:
                if not f.startswith(REVIEWS) or not (root / f).is_file():
                    errors.append(f"{c.id}: review file {f} missing (must be under {REVIEWS})")
        if c.independent_check == "published_measurement" and not c.publications:
            errors.append(f"{c.id}: a published-measurement check needs a publication")
        for link in (*c.code, *c.outputs, *c.documents):
            path, key = _split(link)
            if not (root / path).exists():
                errors.append(f"{c.id}: {path} does not exist")
                continue
            if key and path.endswith(".json"):
                if path not in json_cache:
                    json_cache[path] = json.loads((root / path).read_text())
                if not _resolve(json_cache[path], key):
                    errors.append(f"{c.id}: key {key} not found in {path}")
    for c in reg.claims:  # successor chains must end (no cycles)
        seen, todo = {c.id}, list(c.superseded_by)
        while todo:
            s = todo.pop()
            if s in seen:
                errors.append(f"{c.id}: supersession cycle through {s}")
                break
            seen.add(s)
            todo += list(by_id[s].superseded_by) if s in by_id else []
    return errors


def commit_mismatches(reg: Registry, root: Path = ROOT) -> list[str] | None:
    """Claims whose ``commit`` is not the last commit that wrote their first output. None if
    git history is unavailable (e.g. a shallow CI checkout)."""
    try:
        shallow = subprocess.run(["git", "rev-parse", "--is-shallow-repository"], cwd=root,
                                 capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None
    if shallow == "true":
        return None
    out = []
    for c in reg.claims:
        if not (c.commit and c.outputs):
            continue
        path, _ = _split(c.outputs[0])
        last = subprocess.run(["git", "log", "-1", "--format=%h", "--abbrev=7", "--", path],
                              cwd=root, capture_output=True, text=True).stdout.strip()
        if last and not last.startswith(c.commit[:7]) and not c.commit.startswith(last):
            out.append(f"{c.id}: commit {c.commit} but {path} last written in {last}")
    return out


# --------------------------------------------------------------------- evidence coverage


@dataclass(frozen=True)
class EvidenceRecord:
    rid: str
    file: str
    value: Any
    unit: str | None
    reference: str | None
    text: str = field(repr=False)


def _records_in(obj: Any, path: list[str]) -> Iterator[tuple[list[str], dict[str, Any]]]:
    if isinstance(obj, dict):
        # a quantitative record (value + reference) or a qualitative one (id + reference:
        # e.g. a negative observation or an abstract-level result without a number)
        if "reference" in obj and ("value" in obj or "id" in obj):
            yield path, obj
        for k, v in obj.items():
            yield from _records_in(v, [*path, str(k)])
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _records_in(v, [*path, str(i)])


def evidence_index(root: Path = ROOT) -> list[EvidenceRecord]:
    """Every record under configs/ with a reference and a value or an id. Records with an
    ``id`` keep it; nested ones are named ``file#key.path``."""
    out = []
    for f in sorted((root / "configs").rglob("*.yaml")):
        rel = f.relative_to(root).as_posix()
        data = yaml.safe_load(f.read_text())
        for path, rec in _records_in(data, []):
            rid = str(rec["id"]) if "id" in rec else f"{rel}#{'.'.join(path)}"
            text = " ".join([rel, ".".join(path), *(str(v) for v in rec.values()
                                                    if not isinstance(v, (dict, list)))])
            out.append(EvidenceRecord(rid, rel, rec.get("value"), rec.get("unit"),
                                      rec.get("reference"), text.lower()))
    return out


def _matches(p: Parameter, rec: EvidenceRecord) -> bool:
    words = set(re.findall(r"[a-z0-9_@]+", rec.text))
    text = rec.text

    def has(term: str) -> bool:
        t = term.lower()
        return t in words if re.fullmatch(r"[a-z0-9_@]+", t) else t in text

    if any(has(x) for x in p.exclude):
        return False
    return any(all(has(t) for t in terms) for terms in p.search)


@dataclass(frozen=True)
class CoverageFinding:
    parameter: str
    status: str
    record: str
    reference: str | None
    value: Any
    unit: str | None


def coverage(params: tuple[Parameter, ...] | list[Parameter],
             index: list[EvidenceRecord] | None = None) -> dict[str, Any]:
    """Unacknowledged evidence for assumed or missing parameters (``unacknowledged``), and
    measured parameters whose cited records are not in the library (``missing_evidence``)."""
    index = evidence_index() if index is None else index
    ids = {r.rid for r in index}
    unack: list[CoverageFinding] = []
    matched: dict[str, list[str]] = {}
    missing: list[str] = []
    for p in params:
        hits = [r for r in index if _matches(p, r)]
        matched[p.id] = [r.rid for r in hits]
        if p.status == "measured":
            missing += [f"{p.id}: {e}" for e in p.evidence if e not in ids]
            if not p.evidence:
                missing.append(f"{p.id}: status measured without evidence records")
            continue
        acked = {a.record for a in p.acknowledged}
        unack += [CoverageFinding(p.id, p.status, r.rid, r.reference, r.value, r.unit)
                  for r in hits if r.rid not in acked]
    return {"unacknowledged": unack, "missing_evidence": missing, "matched": matched}


def orphan_references(reg: Registry, index: list[EvidenceRecord]) -> list[str]:
    """References in the evidence library that no claim cites and no parameter matches or
    acknowledges (informational: candidates for a blind spot)."""
    cited = " ".join(p.reference + " " + (p.doi or "") + " " + (p.arxiv or "")
                     for c in reg.claims for p in c.publications).lower()
    used: set[str] = set()
    for p in reg.parameters:
        used |= set(p.evidence) | {a.record for a in p.acknowledged}
    refs: dict[str, list[str]] = {}
    for r in index:
        if r.reference and r.rid not in used:
            refs.setdefault(r.reference, []).append(r.rid)
    out = []
    for ref, rids in sorted(refs.items()):
        first = ref.split(",")[0].split("(")[0].strip().lower()
        if first and first not in cited:
            out.append(f"{ref} ({len(rids)} records)")
    return out


# ----------------------------------------------------------------------------- rendering


def render(reg: Registry, cov: dict[str, Any] | None = None) -> str:
    """The registry as markdown: status counts, the claims by program, the parameters."""
    lines = ["# Claim registry", "",
             f"Generated from `configs/registry/claims.yaml` (version {reg.version}, updated "
             f"{reg.updated}) by `scripts/gate0_claim_registry.py`. Do not edit by hand.", "",
             "**Status:**",
             "- **valid**: stands as stated;",
             "- **conditional**: stands under the stated hypotheses;",
             "- **refined**: stands, sharpened by a later result;",
             "- **superseded**: replaced by a later result;",
             "- **refuted**: shown false;",
             "- **artefact**: a numerical artefact;",
             "- **open**: a prediction awaiting measurement.", "",
             "**Kinds:** measurement (literature only; the project has made none), simulation,"
             " derivation, assumption, decision.", "",
             "**Independent check:** none, internal cross-check (a second implementation by the"
             " same author), published measurement, external review (none exists yet).", ""]
    counts: dict[str, int] = {}
    for c in reg.claims:
        counts[c.status] = counts.get(c.status, 0) + 1
    lines += ["| status | claims |", "|---|---|"]
    lines += [f"| {s} | {n} |" for s, n in sorted(counts.items())]
    order = ("literature", "strict_program", "rt_program", "arch_program", "phase2", "phase3",
             "phase4", "gate0")
    titles = {"literature": "Published measurements the project relies on",
              "strict_program": "Strict evaluation program (PRs #6-#11)",
              "rt_program": "Room-temperature program (PR #12)",
              "arch_program": "Architecture program (PR #13)",
              "phase2": "Phase II (PR #14)", "phase3": "Phase III (PR #15)",
              "phase4": "Phase IV (PR #16)", "gate0": "Experimental Gate 0"}
    for prog in order:
        cs = [c for c in reg.claims if c.program == prog]
        if not cs:
            continue
        lines += ["", f"## {titles[prog]}", "",
                  "| id | claim | value | specimen | T (K) | kind | status | superseded by |"
                  " independent check |", "|---|---|---|---|---|---|---|---|---|"]
        for c in cs:
            lines.append(f"| {c.id} | {c.statement} | {c.value or ''} | {c.specimen} | "
                         f"{c.temperature_K or ''} | {c.kind} | **{c.status}** | "
                         f"{', '.join(c.superseded_by)} | {c.independent_check} |")
    lines += ["", "## Provenance of each claim", ""]
    for c in reg.claims:
        lines += [f"### {c.id}", ""]
        if c.publications:
            lines.append("- **Publications:** " + "; ".join(
                p.reference + (f" (doi:{p.doi})" if p.doi else "")
                + (f", arXiv:{p.arxiv}" if p.arxiv else "")
                + (f" [{p.locator}]" if p.locator else "") for p in c.publications))
        if c.host:
            lines.append(f"- **Host:** {c.host}")
        if c.code:
            lines.append("- **Code:** " + ", ".join(f"`{x}`" for x in c.code))
        if c.outputs:
            lines.append("- **Outputs:** " + ", ".join(f"`{x}`" for x in c.outputs)
                         + (f" (commit {c.commit})" if c.commit else ""))
        if c.documents:
            lines.append("- **Documents:** " + ", ".join(f"`{x}`" for x in c.documents))
        if c.depends_on:
            lines.append("- **Depends on:** " + ", ".join(c.depends_on))
        for lim in c.limitations:
            lines.append(f"- **Limitation:** {lim}")
        if c.notes:
            lines.append(f"- **Note:** {c.notes}")
        lines.append("")
    lines += ["## Parameters and evidence coverage", "",
              "| parameter | system | status | evidence | related records acknowledged |",
              "|---|---|---|---|---|"]
    for p in reg.parameters:
        lines.append(f"| {p.id}: {p.quantity} | {p.system} | **{p.status}** | "
                     f"{', '.join(p.evidence)} | {len(p.acknowledged)} |")
    if cov is not None:
        lines += ["", f"**Coverage check:** {len(cov['unacknowledged'])} unacknowledged "
                  f"records, {len(cov['missing_evidence'])} missing evidence links."]
        for f_ in cov["unacknowledged"]:
            lines.append(f"- {f_.parameter} ({f_.status}): {f_.record}, {f_.reference}")
        lines += ["", "**Acknowledged related evidence** (why each record does not settle the "
                  "parameter):", ""]
        for p in reg.parameters:
            for a in p.acknowledged:
                lines.append(f"- {p.id} / `{a.record}`: {a.why_not_sufficient}")
    return "\n".join(lines) + "\n"
