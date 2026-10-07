"""Local result store: one directory per run under ``$ALPHAQCHIP_RESULTS/runs``.

No database server: JSON/YAML for records, Parquet for tables, DuckDB (optional,
``pip install -e ".[analysis]"``) for cross-run SQL over the Parquet files.
"""

from __future__ import annotations

import hashlib
import json
import math
import secrets
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
import yaml
from pydantic import BaseModel

from alphaqchip.data.schemas import ArtifactRef, RunRecord


def _json_default(obj: Any) -> Any:
    if isinstance(obj, BaseModel):
        return obj.model_dump(mode="json")
    if isinstance(obj, datetime):
        return obj.isoformat()
    if isinstance(obj, Path):
        return str(obj)
    if hasattr(obj, "tolist"):
        return obj.tolist()
    raise TypeError(f"not JSON serialisable: {type(obj).__name__}")


def _clean(value: Any) -> Any:
    """Replace non-finite floats by None so JSON stays standard."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {k: _clean(v) for k, v in value.items()}
    if isinstance(value, list | tuple):
        return [_clean(v) for v in value]
    return value


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


class RunStore:
    def __init__(self, results_root: str | Path, command: str, name: str | None = None) -> None:
        stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
        label = f"{command}-{name}" if name else command
        safe = "".join(ch if ch.isalnum() or ch in "-_" else "-" for ch in label)
        self.run_id = f"{stamp}-{safe}-{secrets.token_hex(3)}"
        self.root = Path(results_root).expanduser().resolve()
        self.path = self.root / "runs" / self.run_id
        self.path.mkdir(parents=True, exist_ok=False)
        self.artifacts: list[ArtifactRef] = []

    @classmethod
    def reopen(cls, run_dir: str | Path) -> RunStore:
        store = cls.__new__(cls)
        store.path = Path(run_dir).expanduser().resolve()
        if not store.path.is_dir():
            raise FileNotFoundError(f"run directory {store.path} not found")
        store.root = store.path.parent.parent
        store.run_id = store.path.name
        store.artifacts = []
        return store

    def _register(self, path: Path, kind: str) -> Path:
        ref = ArtifactRef(
            name=path.name,
            path=str(path.relative_to(self.path)),
            kind=kind,
            sha256=_sha256(path),
            bytes=path.stat().st_size,
        )
        self.artifacts = [a for a in self.artifacts if a.path != ref.path] + [ref]
        return path

    def _target(self, name: str) -> Path:
        """Path of artifact ``name`` (may contain sub-directories, created here)."""
        path = self.path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        return path

    def write_json(self, name: str, obj: Any, kind: str = "json") -> Path:
        path = self._target(name)
        payload = obj.model_dump(mode="json") if isinstance(obj, BaseModel) else obj
        path.write_text(
            json.dumps(_clean(payload), indent=2, default=_json_default, allow_nan=False)
        )
        return self._register(path, kind)

    def write_jsonl(self, name: str, items: Sequence[Any], kind: str = "jsonl") -> Path:
        path = self._target(name)
        with path.open("w") as fh:
            for item in items:
                payload = item.model_dump(mode="json") if isinstance(item, BaseModel) else item
                fh.write(json.dumps(_clean(payload), default=_json_default, allow_nan=False) + "\n")
        return self._register(path, kind)

    def write_yaml(self, name: str, obj: Any, kind: str = "yaml") -> Path:
        path = self._target(name)
        path.write_text(yaml.safe_dump(_clean(obj), sort_keys=False))
        return self._register(path, kind)

    def write_text(self, name: str, text: str, kind: str = "text") -> Path:
        path = self._target(name)
        path.write_text(text)
        return self._register(path, kind)

    def write_table(self, name: str, rows: Sequence[dict[str, Any]], kind: str = "parquet") -> Path:
        path = self._target(name)
        table = pa.Table.from_pylist([_clean(r) for r in rows]) if rows else pa.table({})
        pq.write_table(table, path)
        return self._register(path, kind)

    def register_file(self, path: Path, kind: str) -> Path:
        return self._register(path, kind)

    def finalize(self, record: RunRecord) -> Path:
        record = record.model_copy(update={"artifacts": list(self.artifacts)})
        path = self.path / "run_record.json"
        path.write_text(
            json.dumps(_clean(record.model_dump(mode="json")), indent=2, allow_nan=False)
        )
        return path


def read_table(path: str | Path, columns: Sequence[str] | None = None) -> list[dict[str, Any]]:
    """Rows of a Parquet file; ``columns`` (names, or prefixes ending in ".") limits the
    columns read, for tables with thousands of rows and hundreds of columns."""
    if columns is None:
        return pq.read_table(path).to_pylist()
    names = pq.read_schema(path).names
    wanted = [
        n for n in names if any(n == c or (c.endswith(".") and n.startswith(c)) for c in columns)
    ]
    return pq.read_table(path, columns=wanted).to_pylist()


class ResultsDatabase:
    """SQL over all runs' ``evaluations.parquet`` (view ``evaluations``) with DuckDB."""

    def __init__(self, results_root: str | Path) -> None:
        try:
            import duckdb
        except ImportError as exc:
            raise ImportError('DuckDB is optional: pip install -e ".[analysis]"') from exc
        self.root = Path(results_root).expanduser().resolve()
        self.con = duckdb.connect()
        pattern = str(self.root / "runs" / "*" / "evaluations.parquet")
        self.con.execute(
            "CREATE VIEW evaluations AS SELECT * FROM "
            f"read_parquet('{pattern}', union_by_name=true, filename=true)"
        )

    def query(self, sql: str) -> list[tuple[Any, ...]]:
        return self.con.execute(sql).fetchall()
