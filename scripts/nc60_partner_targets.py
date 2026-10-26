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
    python scripts/nc60_partner_targets.py --distance        # partner distance sweep
    python scripts/nc60_partner_targets.py --conditional     # screened candidates near N@C60
    python scripts/nc60_partner_targets.py --near-surface    # near-surface SiC divacancy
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
from alphaqchip.strict.nc60 import (
    Combination,
    CombinationError,
    GeometryData,
    Library,
    PartnerData,
    RouteData,
    build,
)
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


def target_library(
    lib: Library, t1_us: float, t2_us: float, init_us: float | None, max_layers: int | None = None
) -> Library:
    """V_B-'s spin Hamiltonian and geometry with target T1, T2 and initialisation time
    (``max_layers``: allow the partner deeper than V_B-'s library geometry)."""
    p = lib.partners["v_b_hbn"]
    update: dict[str, Any] = {
        "label": "target partner (V_B- spin Hamiltonian and geometry) in hBN",
        "T1": target(t1_us, "us", f"T1 = {t1_us:g} us"),
        "T2_hahn": target(t2_us, "us", f"Hahn-echo T2 = {t2_us:g} us"),
    }
    if max_layers is not None:
        update["geometry"] = p.geometry.model_copy(update={"max_layers": max_layers})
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
    elif job["kind"] == "distance":
        lib = target_library(lib, job["T1_us"], job["T2_us"], None, max_layers=DIST_MAX_LAYERS)
    elif job["kind"] == "conditional":
        lib = conditional_library(lib, job["candidate"], job["init_us"])
    elif job["kind"] == "vv":
        lib = vv_library(lib, job["variant"])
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
    from alphaqchip.strict.nc60 import partner_distance_nm

    row = {**job, **result_row(combo, result, 0.0, lib)}
    if combo.partner is not None and combo.partner_distance is not None:
        row["partner_distance_nm"] = partner_distance_nm(combo, lib)
    return row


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


#: conditional evaluation of the leading screened candidates (partner_candidates.yaml):
#: their measured T1 and Hahn T2 placed within 2 nm of the molecule
COND_CANDIDATES = {
    "divacancy_pl6_4h_sic": ("depth", (1.0, 1.5, 2.0)),
    "v_si_4h_sic": ("depth", (1.0, 1.5, 2.0)),
    "pentacene_triplet": ("distance", (1.0, 1.5, 2.0)),
}
COND_PITCHES = (2.0, 3.0, 4.0, 6.0)
COND_INIT = (None, 1.0)  # not measured (bound 0) or a 1 us target; pentacene: its own route
ORGANIC_TRIPLET_G = 2.0023


def conditional_library(lib: Library, key: str, init_us: float | None) -> Library:
    """The candidate's measured spin Hamiltonian, T1 and Hahn T2 as a partner near the
    molecule. For defects measured in the bulk, T1 and T2 become what-if values (they are
    assumed to hold within 2 nm of the surface); a missing g becomes a what-if as well."""
    from alphaqchip.strict.partner_screen import load_candidates

    c = load_candidates()[key]
    kind, _ = COND_CANDIDATES[key]
    assert c.T1 is not None
    assert c.T2_hahn is not None
    t1, t2 = c.T1, c.T2_hahn
    if c.placement == "bulk":
        what = "measured in the bulk, assumed to hold within 2 nm of the surface"
        t1 = target(c.T1.magnitude("us"), "us", f"{key} T1 {what}")
        t2 = target(c.T2_hahn.magnitude("us"), "us", f"{key} Hahn T2 {what}")
    g = c.g_iso or target(ORGANIC_TRIPLET_G, "", "g of an organic triplet (not in the sources)")
    init: dict[str, RouteData] = {}
    if c.init_error is not None or c.init_time is not None:
        init["measured"] = RouteData(
            label="measured route", error=c.init_error, duration=c.init_time
        )
    elif init_us is not None:
        init["target"] = RouteData(
            label="initialisation (target time)",
            duration=target(init_us, "us", f"initialisation in {init_us:g} us"),
        )
    partner = PartnerData(
        label=f"{c.label} (conditional)",
        substrate=c.host,
        spin=c.spin,
        g_iso=g,
        zfs_D=c.zfs_D,
        zfs_E=c.zfs_E,
        zfs_axis=c.zfs_axis,
        geometry=GeometryData(kind=kind, min_nm=0.5, max_nm=3.0),  # type: ignore[arg-type]
        T1=t1,
        T2_hahn=t2,
        init=init,
    )
    return lib.model_copy(update={"partners": {**lib.partners, "cond": partner}})


def conditional_jobs() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for key, (_, dists) in COND_CANDIDATES.items():
        inits = (None,) if key == "pentacene_triplet" else COND_INIT
        for dist, pitch, detune, init in itertools.product(
            dists, COND_PITCHES, ("hyperfine", "gradient"), inits
        ):
            route = (
                "measured"
                if key == "pentacene_triplet"
                else ("native" if init is None else "target")
            )
            combo = {
                **BASE,
                "pitch_nm": pitch,
                "partner_distance": dist,
                "coupler_detuning": detune,
                "partner": "cond",
                "init": route,
            }
            out.append(
                {
                    "kind": "conditional",
                    "candidate": key,
                    "init_us": init,
                    "distance": dist,
                    "combination": combo,
                }
            )
    return out


def conditional_report(rows: list[dict[str, Any]], out: Path) -> None:
    lines = [
        "# Conditional strict bound of the leading screened candidates",
        "",
        "Measured spin Hamiltonian, T1 and Hahn T2 of each candidate, placed 1-2 nm from the",
        "molecule (defects: depth below the surface, plus the 0.66 nm molecule standoff).",
        "For the SiC defects T1 and T2 were measured in the bulk and are assumed to hold near",
        "the surface (what-if values); pentacene's g is a what-if (2.0023) and its measured",
        "initialisation route (24 % error) is used; pentacene is modelled as a permanent",
        "partner (pessimistic: it decays after use). Best bound over pitch 2-6 nm.",
        "",
        "| candidate | distance (nm) | initialisation | measured detuning | gradient |",
        "|---|---|---|---|---|",
    ]
    for key, (kind, dists) in COND_CANDIDATES.items():
        inits = (None,) if key == "pentacene_triplet" else COND_INIT
        for dist in dists:
            for init in inits:
                cells = []
                for detune in ("hyperfine", "gradient"):
                    found = [
                        (r["bound"], r["combination"]["pitch_nm"])
                        for r in rows
                        if r.get("candidate") == key
                        and r["distance"] == dist
                        and r["init_us"] == init
                        and r["combination"]["coupler_detuning"] == detune
                        and r.get("bound") is not None
                    ]
                    if found:
                        b, pitch = max(found)
                        cells.append(f"{b:.2f} ({pitch:g} nm)")
                    else:
                        reasons = {
                            r.get("reason", "")[:60]
                            for r in rows
                            if r.get("candidate") == key
                            and r["distance"] == dist
                            and r["init_us"] == init
                            and r["combination"]["coupler_detuning"] == detune
                        }
                        cells.append("- " + "; ".join(sorted(x for x in reasons if x)))
                label = (
                    "measured (24 %, 80 ns)"
                    if key == "pentacene_triplet"
                    else ("not measured (bound 0)" if init is None else f"{init:g} us")
                )
                where = f"{kind} {dist:g}"
                lines.append(f"| {key} | {where} | {label} | " + " | ".join(cells) + " |")
    (out / "conditional.md").write_text("\n".join(lines) + "\n")


#: the near-surface divacancy of the library (Li et al. 2025) as measured and with what-ifs
VV_PITCHES = (2.0, 3.0, 4.0, 6.0, 8.0)
VV_VARIANTS = (
    "as measured",
    "echo T2 23 us",
    "passivation 0.3 nm",
    "echo T2 23 us + passivation 0.3 nm",
    "echo T2 23 us + passivation 0.3 nm + init 1 us",
)


def vv_library(lib: Library, variant: str) -> Library:
    p = lib.partners["vv_sic_alkene"]
    update: dict[str, Any] = {}
    if "echo T2" in variant:
        update["T2_hahn"] = target(
            23.2, "us", "echo T2 of deep PL6 (Li 2022) assumed to hold 2 nm below the surface"
        )
    if "passivation" in variant:
        layer = target(0.3, "nm", "a 0.3 nm passivation layer (short chain) instead of C12")
        update["geometry"] = p.geometry.model_copy(update={"surface_layer": layer})
    if "init" in variant:
        update["init"] = {
            "target": RouteData(
                label="initialisation (target time)",
                duration=target(1.0, "us", "initialisation in 1 us"),
            )
        }
    return lib.model_copy(
        update={"partners": {**lib.partners, "vv_sic_alkene": p.model_copy(update=update)}}
    )


def vv_jobs() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for variant, pitch, detune in itertools.product(
        VV_VARIANTS, VV_PITCHES, ("hyperfine", "gradient")
    ):
        combo = {
            **BASE,
            "pitch_nm": pitch,
            "partner_distance": 2.0,
            "coupler_detuning": detune,
            "partner": "vv_sic_alkene",
            "init": "target" if "init" in variant else "native",
        }
        out.append({"kind": "vv", "variant": variant, "combination": combo, "requirement": False})
    return out


def vv_report(rows: list[dict[str, Any]], out: Path) -> None:
    lines = [
        "# Near-surface divacancy (Li et al., Nat. Mater. 2025) as an N@C60 partner",
        "",
        "PL6 ~2 nm below an alkene-terminated 4H-SiC surface: T1 = 85 us, T2* = 1 us (no echo",
        "T2 measured), D = 1.336 GHz; the molecule sits on the ~1 nm C12 passivation layer.",
        "What-if values are labelled as targets. Initialisation not measured (bound 0) unless",
        "stated. Best bound over pitch 2-8 nm.",
        "",
        "| variant | distance (nm) | measured detuning | gradient |",
        "|---|---|---|---|",
    ]
    for variant in VV_VARIANTS:
        cells, dist = [], None
        for detune in ("hyperfine", "gradient"):
            found = [
                (r["bound"], r["combination"]["pitch_nm"], r.get("J_pe_hz"))
                for r in rows
                if r.get("variant") == variant
                and r["combination"]["coupler_detuning"] == detune
                and r.get("bound") is not None
            ]
            if found:
                b, pitch, _ = max(found)
                cells.append(f"{b:.2f} ({pitch:g} nm)")
            else:
                cells.append("-")
        for r in rows:
            if r.get("variant") == variant and r.get("valid", True) and r.get("bound") is not None:
                dist = r.get("partner_distance_nm")
                break
        lines.append(
            f"| {variant} | {'' if dist is None else f'{dist:.2f}'} | " + " | ".join(cells) + " |"
        )
    (out / "near_surface_divacancy.md").write_text("\n".join(lines) + "\n")


#: distance sweep: partner layer 0-8 (0.66-3.36 nm from the molecule), pitch, detuning
DIST_MAX_LAYERS = 9
DIST_PITCHES = (1.5, 2.0, 3.0, 4.0, 6.0)
DIST_TARGETS = ((200.0, 2.0), (200.0, 5.0), (2000.0, 30.0))  # (T1 us, Hahn T2 us)


def distance_jobs() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for (t1, t2), layer, pitch, detune in itertools.product(
        DIST_TARGETS, range(DIST_MAX_LAYERS), DIST_PITCHES, ("hyperfine", "gradient")
    ):
        combo = {
            **BASE,
            "pitch_nm": pitch,
            "partner_distance": float(layer),
            "coupler_detuning": detune,
            "partner": "target",
            "init": "native",
        }
        out.append(
            {"kind": "distance", "T1_us": t1, "T2_us": t2, "layer": layer, "combination": combo}
        )
    return out


def distance_report(rows: list[dict[str, Any]], out: Path) -> None:
    """Best bound over pitch per partner layer, target and detuning option."""
    from alphaqchip.strict.nc60 import molecule_standoff_nm

    lib = library_for(SearchSettings())
    standoff = molecule_standoff_nm(lib, lib.hosts["c60_crystal"])
    spacing = lib.partners["v_b_hbn"].geometry.layer_spacing
    assert spacing is not None
    cols = [(t1, t2, d) for t1, t2 in DIST_TARGETS for d in ("hyperfine", "gradient")]
    lines = [
        "# Partner distance sweep: best bound over pitch (1.5-6 nm)",
        "",
        "Target partner (V_B- spin Hamiltonian, D = 3.48 GHz along the normal) with target T1 and",
        "Hahn T2, initialisation not measured (bound 0). '-': no valid pitch (secular or",
        "selectivity rule).",
        "",
        "| layer | distance (nm) | "
        + " | ".join(f"T1 {t1:g} us, T2 {t2:g} us, {d}" for t1, t2, d in cols)
        + " |",
        "|---|---|" + "---|" * len(cols),
    ]
    for layer in range(DIST_MAX_LAYERS):
        r_nm = standoff + layer * spacing.magnitude("nm")
        cells = []
        for t1, t2, d in cols:
            bounds = [
                (r["bound"], r["combination"]["pitch_nm"])
                for r in rows
                if r.get("layer") == layer
                and r["T1_us"] == t1
                and r["T2_us"] == t2
                and r["combination"]["coupler_detuning"] == d
                and r.get("bound") is not None
            ]
            if bounds:
                b, pitch = max(bounds)
                cells.append(f"{b:.2f} ({pitch:g} nm)")
            else:
                cells.append("-")
        lines.append(f"| {layer} | {r_nm:.2f} | " + " | ".join(cells) + " |")
    (out / "distance.md").write_text("\n".join(lines) + "\n")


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
    parser.add_argument(
        "--distance",
        action="store_true",
        help="partner distance sweep instead (writes distance.json, distance.md)",
    )
    parser.add_argument(
        "--near-surface",
        action="store_true",
        help="the near-surface divacancy and what-ifs (writes near_surface_divacancy.json/.md)",
    )
    parser.add_argument(
        "--conditional",
        action="store_true",
        help="leading screened candidates near the molecule (writes conditional.json/.md)",
    )
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    if args.near_surface:
        work = vv_jobs()
        print(f"{len(work)} evaluations (near-surface divacancy)", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(_run, work, chunksize=2))
        (args.out / "near_surface_divacancy.json").write_text(
            json.dumps(rows, indent=1, default=str)
        )
        vv_report(rows, args.out)
        print(f"wrote {args.out / 'near_surface_divacancy.md'}", flush=True)
        return 0
    if args.conditional:
        work = conditional_jobs()
        print(f"{len(work)} evaluations (conditional candidates)", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(_run, work, chunksize=2))
        (args.out / "conditional.json").write_text(json.dumps(rows, indent=1, default=str))
        conditional_report(rows, args.out)
        print(f"wrote {args.out / 'conditional.md'}", flush=True)
        return 0
    if args.distance:
        work = distance_jobs()
        print(f"{len(work)} evaluations (distance sweep)", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(_run, work, chunksize=2))
        (args.out / "distance.json").write_text(json.dumps(rows, indent=1, default=str))
        distance_report(rows, args.out)
        print(f"wrote {args.out / 'distance.md'}", flush=True)
        return 0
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
