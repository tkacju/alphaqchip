#!/usr/bin/env python
"""What partner material would bring the leading N@C60 designs to threshold?

The leading partner designs of the strict search are N@C60 processors with an hBN
partner below the molecule that initialises it through a swap
(results/nc60_class_grid). Here the partner keeps V_B-'s spin Hamiltonian and
geometry, and its T1, Hahn-echo T2 and initialisation time are set to target values
(SourceType.REQUIREMENT: targets, never data). The strict bound on that grid maps
the region a partner material must reach. Two designs:

* measured detuning: 3 nm pitch, partner in the second hBN layer (the best design
  that uses only measured detuning between neighbouring molecules);
* field gradient: 1.5 nm pitch, third layer (the best design overall, which needs a
  field gradient between neighbouring molecules).

Measured partners are evaluated at the same points for comparison, including V_B-
with the shortest measured room-temperature T2 (Haykal et al. 2022) and the carbon
defects with a target initialisation time (0.1 us) next to their measured one. Writes
results/nc60_partner_targets/{targets.json,targets.md}.

    python scripts/nc60_partner_targets.py --workers 6
    python scripts/nc60_partner_targets.py --measured-only   # keep the target grid
"""

from __future__ import annotations

import argparse
import itertools
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from alphaqchip.core.enums import SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.provenance import Provenance
from alphaqchip.strict.nc60 import Combination, CombinationError, Library, RouteData, build
from alphaqchip.strict.search import SearchSettings, library_for, result_row

ROOT = Path(__file__).resolve().parents[1]
T1_US = (18.0, 50.0, 100.0, 200.0, 500.0, 2000.0)
T2_US = (0.06, 0.23, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0)
INIT_US = (None, 1.0, 10.0)  # None: not measured (bound 0)
DESIGNS = {
    "measured detuning": {
        "pitch_nm": 3.0,
        "partner_distance": 1.0,
        "coupler_detuning": "hyperfine",
    },
    "field gradient": {"pitch_nm": 1.5, "partner_distance": 2.0, "coupler_detuning": "gradient"},
}
BASE = {
    "design": "mol_proc",
    "data": "electron",
    "readout": "direct",
    "field_T": 0.35,
    "temperature_K": 250.0,
}
#: measured alternative to the library's V_B- Hahn-echo T2 (the shortest room-temperature one)
HAYKAL_T2 = Estimate.model_validate(
    {
        "value": 62.0,
        "unit": "ns",
        "std": 3.0,
        "source": "experiment",
        "basis": "ensemble",
        "reference": "Haykal et al., Nat. Commun. 13, 4347 (2022), arXiv:2112.10176",
        "notes": "V_B- Hahn echo in h10BN, ambient conditions, 15 mT along c (46(3) ns in h11BN)",
    }
)


def target(value: float, unit: str, what: str) -> Estimate:
    prov = Provenance(source_type=SourceType.REQUIREMENT, notes=f"partner target: {what}")
    return Estimate.exact(value, unit, prov)


def target_library(lib: Library, t1_us: float, t2_us: float, init_us: float | None) -> Library:
    """V_B-'s spin Hamiltonian and geometry with target T1, T2 and initialisation time."""
    p = lib.partners["v_b_hbn"]
    update: dict[str, Any] = {
        "label": "target partner (V_B- spin Hamiltonian and geometry) in hBN",
        "T1": target(t1_us, "us", f"T1 = {t1_us:g} us"),
        "T2_hahn": target(t2_us, "us", f"Hahn-echo T2 = {t2_us:g} us"),
    }
    if init_us is not None:
        route = RouteData(
            label="optical initialisation (target time)",
            duration=target(init_us, "us", f"initialisation in {init_us:g} us"),
        )
        update["init"] = {"target": route}
    partners = {**lib.partners, "target": p.model_copy(update=update)}
    return lib.model_copy(update={"partners": partners})


def haykal_library(lib: Library) -> Library:
    p = lib.partners["v_b_hbn"]
    partners = {**lib.partners, "v_b_hbn": p.model_copy(update={"T2_hahn": HAYKAL_T2})}
    return lib.model_copy(update={"partners": partners})


#: initialisation time given to the measured carbon defects in the "fast" variants (a target)
FAST_INIT_US = 0.1


def fast_init_library(lib: Library, partner: str) -> Library:
    """The partner's measured initialisation route with a target time of FAST_INIT_US."""
    p = lib.partners[partner]
    routes = {
        name: route.model_copy(
            update={
                "duration": target(
                    FAST_INIT_US, "us", f"{partner} initialisation in {FAST_INIT_US:g} us"
                )
            }
        )
        for name, route in p.init.items()
    }
    partners = {**lib.partners, partner: p.model_copy(update={"init": routes})}
    return lib.model_copy(update={"partners": partners})


def hahn_only_library(lib: Library, partner: str) -> Library:
    """The partner without its dynamically decoupled T2: gates see the Hahn-echo T2."""
    p = lib.partners[partner]
    partners = {**lib.partners, partner: p.model_copy(update={"T2_DD": None})}
    return lib.model_copy(update={"partners": partners})


def _run(job: dict[str, Any]) -> dict[str, Any]:
    from alphaqchip.strict.evaluate import evaluate_strict

    settings = SearchSettings(target_errors=300)
    lib = library_for(settings)
    if job["kind"] == "target":
        lib = target_library(lib, job["T1_us"], job["T2_us"], job["init_us"])
    elif job["kind"] == "v_b_hbn (T2 Haykal 2022)":
        lib = haykal_library(lib)
    elif job["kind"].endswith("(fast init target)"):
        lib = fast_init_library(lib, job["combination"]["partner"])
    elif job["kind"].endswith("(fast init target, Hahn T2)"):
        lib = hahn_only_library(fast_init_library(lib, job["combination"]["partner"]), "c_hbn")
    combo = Combination.model_validate(job["combination"])
    try:
        cand = build(combo, lib)
    except CombinationError as exc:
        return {**job, "valid": False, "reason": str(exc)}
    result = evaluate_strict(cand, settings.strict(), requirement=job.get("requirement", False))
    return {**job, **result_row(combo, result, 0.0, lib)}


def jobs() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for name, geo in DESIGNS.items():
        for t1, t2, init in itertools.product(T1_US, T2_US, INIT_US):
            combo = {
                **BASE,
                **geo,
                "partner": "target",
                "init": "native" if init is None else "target",
            }
            out.append(
                {
                    "design_name": name,
                    "kind": "target",
                    "T1_us": t1,
                    "T2_us": t2,
                    "init_us": init,
                    "combination": combo,
                }
            )
        for kind, partner, route, dist in (
            ("v_b_hbn", "v_b_hbn", "native", geo["partner_distance"]),
            ("v_b_hbn (T2 Haykal 2022)", "v_b_hbn", "native", geo["partner_distance"]),
            ("c_hbn", "c_hbn", "optical", 2.0),
            ("c_hbn (fast init target)", "c_hbn", "optical", 2.0),
            ("c_hbn (fast init target, Hahn T2)", "c_hbn", "optical", 2.0),
            ("c_hbn_13c", "c_hbn_13c", "optical", 4.0),
            ("c_hbn_13c (fast init target)", "c_hbn_13c", "optical", 4.0),
        ):
            combo = {**BASE, **geo, "partner": partner, "init": route, "partner_distance": dist}
            out.append(
                {
                    "design_name": name,
                    "kind": kind,
                    "combination": combo,
                    "requirement": True,
                }
            )
    return out


def _fmt(x: float | None) -> str:
    return "-" if x is None else f"{x:.2f}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "nc60_partner_targets")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument(
        "--measured-only",
        action="store_true",
        help="re-evaluate only the measured partners; keep the target grid of targets.json",
    )
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    work = jobs()
    kept: list[dict[str, Any]] = []
    if args.measured_only:
        old = json.loads((args.out / "targets.json").read_text())
        kept = [r for r in old if r["kind"] == "target"]
        work = [j for j in work if j["kind"] != "target"]
    print(f"{len(work)} evaluations", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = kept + list(pool.map(_run, work, chunksize=2))
    (args.out / "targets.json").write_text(json.dumps(rows, indent=1, default=str))

    lines = [
        "# Partner targets: strict bound of the leading hBN-partner designs",
        "",
        "Partner = V_B-'s spin Hamiltonian and geometry with target T1, Hahn-echo T2 and",
        "initialisation time (targets, not data). Every other unknown at its optimistic",
        "limit. 1 = threshold.",
    ]
    for name, geo in DESIGNS.items():
        for init in INIT_US:
            init_txt = "not measured (bound 0)" if init is None else f"{init:g} us"
            lines += [
                "",
                f"## {name} ({geo['pitch_nm']:g} nm pitch, layer {geo['partner_distance']:g}), "
                f"initialisation {init_txt}",
                "",
                "| T2 \\ T1 (us) | " + " | ".join(f"{t:g}" for t in T1_US) + " |",
                "|---|" + "---|" * len(T1_US),
            ]
            for t2 in T2_US:
                cells = []
                for t1 in T1_US:
                    row = next(
                        r
                        for r in rows
                        if r["design_name"] == name
                        and r["kind"] == "target"
                        and r["T1_us"] == t1
                        and r["T2_us"] == t2
                        and r["init_us"] == init
                    )
                    cells.append(_fmt(row.get("bound")) if row.get("valid", True) else "invalid")
                lines.append(f"| {t2:g} | " + " | ".join(cells) + " |")
        lines += [
            "",
            f"### Measured partners, {name}",
            "",
            "| partner | bound | requirement | verdict |",
            "|---|---|---|---|",
        ]
        for r in rows:
            if r["design_name"] != name or r["kind"] == "target":
                continue
            req = r.get("requirement")
            lines.append(
                f"| {r['kind']} | {_fmt(r.get('bound'))} | "
                f"{'-' if not isinstance(req, float) else f'{req:.3g}'} | "
                f"{r.get('verdict', r.get('reason', ''))} |"
            )
    (args.out / "targets.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
