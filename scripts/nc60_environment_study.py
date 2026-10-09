"""15N@C60 environment study (docs/nc60_environment.md): scenarios and requirement sweeps.

Every point is an ordinary `alphaqchip evaluate ... physics=circuit` run (circuit-level
surface code, Stim + PyMatching) with 1000 target logical errors per fit point and three
circuit seeds. The threshold scale is the factor by which every error rate of the design's
own noise mix must shrink to reach threshold (>= 1: at or below threshold).

    python scripts/nc60_environment_study.py                   # all scenarios and sweeps
    python scripts/nc60_environment_study.py --quick           # one seed, 200 target errors
    python scripts/nc60_environment_study.py --out results/nc60_environment --workers 4
"""

from __future__ import annotations

import argparse
import json
import re
import statistics
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LIT, NV = "fullerene/n15_c60_literature", "fullerene/n15_c60_nv_reset"
INIT = "architecture.params.initialization.error.value"
EN = "architecture.params.en_gate.control_error.value"
RO = "architecture.params.readout.error"
RABI_N = "architecture.params.nuclear_drive.rabi_frequency.value"
FIELDS = {
    "p_reset": r"p_reset \(init\)",
    "p_idle": r"p_idle / round",
    "p_meas": r"p_meas \(readout\)",
    "p_2q": "p_2q",
    "p_1q": "p_1q",
    "round_us": "round time",
    "p_eff": r"p_eff \(toy collapse\)",
}
REQUIRED = [f"{EN}=0.001", f"{RO}=0.01", f"{RABI_N}=500"]  # the requirement point

SCENARIOS: list[tuple[str, str, int, list[str]]] = [
    ("literature platform, 300 K", LIT, 300, []),
    ("thermoelectric cooling to 250 K", LIT, 250, []),
    ("NV-partner reset, 300 K", NV, 300, []),
    ("NV-partner reset, 250 K", NV, 250, []),
    ("+ e-n gate 0.1 %, readout 1 %, nuclear drive 500 kHz, 250 K", NV, 250, REQUIRED),
    ("+ e-n gate 0.1 %, readout 1 %, nuclear drive 500 kHz, 300 K", NV, 300, REQUIRED),
]
SWEEPS: list[tuple[str, str, int, list[str]]] = [
    *(
        (
            f"e-n gate {en} (reset 1 %, readout 1 %, 500 kHz)",
            NV,
            250,
            [f"{EN}={en}", f"{RO}=0.01", f"{INIT}=0.01", f"{RABI_N}=500"],
        )
        for en in (0.03, 0.01, 0.003, 0.001)
    ),
    *(
        (
            f"reset error {init} (e-n 0.1 %, readout 1 %, 500 kHz)",
            NV,
            250,
            [*REQUIRED, f"{INIT}={init}"],
        )
        for init in (0.24, 0.12, 0.05, 0.02, 0.01)
    ),
    *(
        (
            f"nuclear drive {rabi} kHz (e-n 0.1 %, reset 1 %, readout 1 %)",
            NV,
            250,
            [f"{EN}=0.001", f"{RO}=0.01", f"{INIT}=0.01", f"{RABI_N}={rabi}"],
        )
        for rabi in (50, 150, 500)
    ),
    *(
        (f"temperature {t} K (all requirements, reset 1 %)", NV, t, [*REQUIRED, f"{INIT}=0.01"])
        for t in (300, 250, 200)
    ),
]


def evaluate(
    label: str,
    arch: str,
    temperature: int,
    overrides: list[str],
    seed: int,
    target_errors: int,
    logs: Path,
) -> dict[str, object]:
    cmd = [
        str(REPO / ".venv" / "bin" / "alphaqchip"),
        "evaluate",
        f"architecture={arch}",
        "physics=circuit",
        f"temperature={temperature}",
        f"physics.circuit_qec.seed={seed}",
        f"physics.circuit_qec.target_errors={target_errors}",
        *overrides,
    ]
    proc = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True, timeout=3600)
    text = proc.stdout + proc.stderr
    slug = re.sub(r"[^a-z0-9]+", "-", label.lower()).strip("-")[:60]
    (logs / f"{slug}-s{seed}.log").write_text(text)
    row: dict[str, object] = {"label": label, "seed": seed, "exit": proc.returncode}
    for key, pattern in FIELDS.items():
        found = re.search(rf"^{pattern}\s+([0-9.e+-]+)", text, re.M)
        row[key] = float(found.group(1)) if found else None
    found = re.search(r"threshold_margin = ([0-9.e+-]+)", text)
    row["threshold_scale"] = float(found.group(1)) if found else None
    row["reset_saturated"] = "reset error saturated" in text
    return row


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=REPO / "results" / "nc60_environment")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--quick", action="store_true", help="one seed, 200 target errors")
    args = parser.parse_args(argv)
    seeds, target = ((1,), 200) if args.quick else ((1, 2, 3), 1000)
    logs = args.out / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    points = [*SCENARIOS, *SWEEPS]
    jobs = [(label, arch, t, ov, seed) for label, arch, t, ov in points for seed in seeds]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(lambda j: evaluate(*j, target_errors=target, logs=logs), jobs))
    (args.out / "results.json").write_text(json.dumps(rows, indent=1))

    lines = [
        "| point | threshold scale | gap | reset | idle | readout | 2q | 1q | round (us) |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for label, *_ in points:
        sel = [r for r in rows if r["label"] == label]
        scales = [float(r["threshold_scale"]) for r in sel if r["threshold_scale"] is not None]
        first = sel[0]
        mean = statistics.mean(scales) if scales else float("nan")
        spread = f" ({min(scales):.2f}-{max(scales):.2f})" if len(scales) > 1 else ""
        note = " (reset saturated)" if first["reset_saturated"] else ""
        lines.append(
            f"| {label}{note} | {mean:.3f}{spread} | {1 / mean:.1f}x | {first['p_reset']} | "
            f"{first['p_idle']} | {first['p_meas']} | {first['p_2q']} | {first['p_1q']} | "
            f"{first['round_us']} |"
        )
    table = "\n".join(lines)
    (args.out / "results.md").write_text(table + "\n")
    print(table)
    return 0 if all(r["exit"] == 0 for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
