"""Experimental Gate 0, WS2: build the E1 partner package (a tarball).

**Contents:**
- ``e1_analysis/``, the standalone analysis package with its frozen criteria;
- ``example_dataset/``, a SYNTHETIC dataset (scenario "protected");
- ``PROTOCOL.md``, the confidential partner protocol;
- ``RFQ.md``, the draft request for quotation;
- ``MANIFEST.txt``, the SHA-256 of every file.

**Checks before writing:**
- no file of the package imports ``alphaqchip``;
- the criteria hash matches its sidecar.

The package contains no architecture code. It is confidential and is shared only after the
steps in ``docs/experimental_gate0/collaboration_gating.md``.

Usage: PYTHONPATH=src python scripts/gate0_export_e1_package.py --out dist/e1_partner_package.tar.gz
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import io
import tarfile
import tempfile
from pathlib import Path

from e1_analysis import criteria as crit
from e1_analysis.schema import write
from e1_analysis.simulate import default_design_for, scenario, simulate

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "src" / "e1_analysis"
DOCS = ROOT / "docs" / "experimental_gate0"


def imports_alphaqchip(path: Path) -> bool:
    for node in ast.walk(ast.parse(path.read_text())):
        names = ([a.name for a in node.names] if isinstance(node, ast.Import)
                 else [node.module or ""] if isinstance(node, ast.ImportFrom) else [])
        if any(n.split(".")[0] == "alphaqchip" for n in names):
            return True
    return False


def build(out: Path) -> list[str]:
    bad = [p.name for p in PKG.glob("*.py") if imports_alphaqchip(p)]
    if bad:
        raise SystemExit(f"package imports alphaqchip: {bad}")
    ver = crit.verify()
    if not ver["matches_sidecar"]:
        raise SystemExit("criteria hash does not match its sidecar")
    files: dict[str, bytes] = {}
    for p in sorted(PKG.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            files[f"e1_analysis/{p.relative_to(PKG).as_posix()}"] = p.read_bytes()
    files["PROTOCOL.md"] = (DOCS / "e1_partner_protocol.md").read_bytes()
    files["RFQ.md"] = (DOCS / "e1_rfq.md").read_bytes()
    _, h = crit.load()
    gamma = crit.load()[0]["predictions"]["flip"]["gamma_sq_per_rep"]
    ds = simulate(default_design_for("flip", gamma), scenario("protected"), seed=1,
                  criteria_sha256=h, dataset_id="example-synthetic-protected")
    with tempfile.TemporaryDirectory() as tmp:
        write(ds, Path(tmp) / "example_dataset")
        for p in sorted((Path(tmp) / "example_dataset").iterdir()):
            files[f"example_dataset/{p.name}"] = p.read_bytes()
    manifest = "\n".join(f"{hashlib.sha256(b).hexdigest()}  {name}"
                         for name, b in sorted(files.items()))
    files["MANIFEST.txt"] = (f"E1 partner package. CONFIDENTIAL. Criteria sha256 {h}.\n"
                             f"{manifest}\n").encode()
    out.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(out, "w:gz") as tf:
        for name, data in sorted(files.items()):
            info = tarfile.TarInfo(f"e1_partner_package/{name}")
            info.size = len(data)
            info.mtime = 0
            tf.addfile(info, io.BytesIO(data))
    return sorted(files)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "dist" / "e1_partner_package.tar.gz"))
    args = ap.parse_args()
    names = build(Path(args.out))
    print(f"wrote {args.out}: {len(names)} files")


if __name__ == "__main__":
    main()
