"""Frozen pre-registered criteria and their hash.

The criteria file (``criteria/e1_criteria_v1.json``) is written before any data exist. Its
SHA-256 is computed on a canonical serialisation (sorted keys, no whitespace), so formatting
changes do not alter it but any change of content does.

The hash is recorded in two places:
- next to the file (``e1_criteria_v1.sha256``);
- in every dataset's ``manifest.json`` (``criteria_sha256``).

The analysis reports a mismatch as **not the pre-registered analysis** and never silently
proceeds.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent / "criteria"
DEFAULT = HERE / "e1_criteria_v1.json"


def canonical(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def sha256_of(obj: Any) -> str:
    return hashlib.sha256(canonical(obj)).hexdigest()


def load(path: str | Path = DEFAULT) -> tuple[dict[str, Any], str]:
    """(criteria, canonical sha256)."""
    obj = json.loads(Path(path).read_text())
    return obj, sha256_of(obj)


def frozen_hash(path: str | Path = DEFAULT) -> str | None:
    side = Path(path).with_suffix(".sha256")
    return side.read_text().split()[0] if side.exists() else None


def verify(path: str | Path = DEFAULT) -> dict[str, Any]:
    obj, h = load(path)
    side = frozen_hash(path)
    return {"file": str(path), "sha256": h, "sidecar": side, "matches_sidecar": side == h,
            "version": obj.get("version")}
