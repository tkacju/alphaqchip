"""``alphaqchip db ...``: query external databases (cached; works offline from cache).

Examples::

    alphaqchip db providers
    alphaqchip db structures mp 'elements HAS ALL "Si","C" AND nelements=2' --limit 10
    alphaqchip db structure mp:mp-66 --yaml           # density block for an architecture config
    alphaqchip db structure mp:mp-667273 --save c60_fcc.extxyz
    alphaqchip db molecule ammonia --save-3d nh3.xyz
    alphaqchip db mp-summary mp-66 mp-11714            # needs MP_API_KEY; --json for value+unit
    alphaqchip db check                                # live: OPTIMADE providers, MP API, PubChem
    alphaqchip db datasets --relevance medium
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from alphaqchip.reporting import fmt, table


def add_db_parser(sub: Any) -> None:
    p = sub.add_parser("db", help="query external materials / chemistry databases (cached)")
    p.add_argument("--refresh", action="store_true", help="ignore the cache and re-download")
    p.set_defaults(func=cmd_db)
    db = p.add_subparsers(dest="db_command", required=True)
    providers = db.add_parser("providers", help="known OPTIMADE providers")
    providers.add_argument(
        "--discover", action="store_true", help="read the live OPTIMADE registry"
    )
    s = db.add_parser("structures", help="OPTIMADE filter query")
    s.add_argument("provider")
    s.add_argument("filter", help="OPTIMADE filter, e.g. 'elements HAS ONLY \"C\" AND nsites=60'")
    s.add_argument("--limit", type=int, default=20)
    one = db.add_parser("structure", help="one structure, e.g. mp:mp-66")
    one.add_argument("ref", help="<provider>:<entry id>")
    one.add_argument("--save", default=None, help="write extended XYZ to this path")
    one.add_argument(
        "--yaml", action="store_true", help="print an atom_number_density config block"
    )
    mol = db.add_parser("molecule", help="PubChem compound by name or CID")
    mol.add_argument("identifier")
    mol.add_argument("--save-3d", default=None, help="write the computed 3D conformer as XYZ")
    mp = db.add_parser("mp-summary", help="Materials Project summary (needs MP_API_KEY)")
    mp.add_argument("material_ids", nargs="+")
    mp.add_argument(
        "--json", action="store_true", help="machine-readable; numbers as {value, unit}"
    )
    chk = db.add_parser(
        "check", help="live reachability of the OPTIMADE providers, MP API and PubChem"
    )
    chk.add_argument("providers", nargs="*", help="OPTIMADE provider ids (default: all known)")
    chk.add_argument("--timeout", type=float, default=15.0, help="seconds per request")
    ds = db.add_parser("datasets", help="catalog of reusable external datasets")
    ds.add_argument("--relevance", choices=["high", "medium", "low"], default="low")


def cmd_db(args: argparse.Namespace) -> int:
    handlers = {
        "providers": _providers,
        "structures": _structures,
        "structure": _structure,
        "molecule": _molecule,
        "mp-summary": _mp_summary,
        "check": _check,
        "datasets": _datasets,
    }
    return handlers[args.db_command](args)


def _providers(args: argparse.Namespace) -> int:
    from alphaqchip.databases.optimade import (
        KNOWN_PROVIDERS,
        RETIRED_PROVIDERS,
        discover_providers,
    )

    rows = [[key, p.name, p.kind, p.base_url] for key, p in sorted(KNOWN_PROVIDERS.items())]
    print(table(["id", "database", "data", "base URL"], rows))
    for key, p in sorted(KNOWN_PROVIDERS.items()):
        if p.notes:
            print(f"  note {key}: {p.notes}")
    for key, why in sorted(RETIRED_PROVIDERS.items()):
        print(f"  retired {key}: {why}")
    if args.discover:
        print("\nLive OPTIMADE registry (child databases):")
        for key, url in sorted(discover_providers().items()):
            print(f"  {key:24s} {url}")
    return 0


def _structures(args: argparse.Namespace) -> int:
    from alphaqchip.databases.optimade import OptimadeClient

    client = OptimadeClient(args.provider)
    results = client.structures(args.filter, max_results=args.limit, refresh=args.refresh)
    rows = []
    for st, _record in results:
        density = st.atom_number_density_per_m3
        rows.append(
            [
                st.id,
                st.formula or "?",
                str(st.nsites or "?"),
                fmt(density * 1e-27 if density else None, "/nm^3"),
                st.last_modified or "",
            ]
        )
    print(table(["id", "formula", "nsites", "atom density", "last modified"], rows))
    print(f"\n{len(results)} result(s) from {client.database_name} ({client.base_url})")
    return 0


def _split_ref(ref: str) -> tuple[str, str]:
    if ":" not in ref:
        raise SystemExit("structure reference must look like <provider>:<id>, e.g. mp:mp-66")
    provider, entry = ref.split(":", 1)
    return provider, entry


def _structure(args: argparse.Namespace) -> int:
    from alphaqchip.databases.hosts import density_yaml_snippet
    from alphaqchip.databases.optimade import OptimadeClient

    provider, entry = _split_ref(args.ref)
    st, record = OptimadeClient(provider).structure(entry, refresh=args.refresh)
    if args.yaml:
        print(f"# from: alphaqchip db structure {args.ref} --yaml")
        print(density_yaml_snippet(st, record), end="")
        return 0
    density = st.atom_number_density_per_m3
    summary: dict[str, Any] = {
        "id": st.id,
        "formula": st.formula,
        "nsites": st.nsites,
        "volume_A3": st.volume_angstrom3,
        "atom_density_per_nm3": density * 1e-27 if density else None,
        "composition": st.composition,
        "reference": record.reference,
        "level_of_theory": record.level_of_theory,
        "licence": record.licence,
        "from_cache": record.from_cache,
        "provider_fields": st.extra,
    }
    print(json.dumps(summary, indent=2, default=str))
    if args.save:
        Path(args.save).write_text(st.xyz_text())
        print(f"# structure written to {args.save}")
    return 0


def _molecule(args: argparse.Namespace) -> int:
    from alphaqchip.databases.pubchem import ConformerNotAvailableError, PubChemClient

    client = PubChemClient()
    compound, record = client.compound(args.identifier, refresh=args.refresh)
    print(
        json.dumps(
            {
                **compound.model_dump(),
                "composition": compound.composition,
                "reference": record.reference,
            },
            indent=2,
        )
    )
    if args.save_3d:
        try:
            geometry, geo_record = client.conformer_3d(compound.cid, refresh=args.refresh)
        except ConformerNotAvailableError as exc:
            print(f"# {exc}")
            return 0
        lines = [str(len(geometry.symbols)), geo_record.reference, geometry.xyz_block()]
        Path(args.save_3d).write_text("\n".join(lines) + "\n")
        print(f"# 3D conformer written to {args.save_3d} ({geo_record.level_of_theory})")
    return 0


_PRETTY_UNITS = {"angstrom**3": "Å³", "g/cm**3": "g/cm³", "angstrom": "Å", "degree": "°"}


def _value_text(value: Any) -> str:
    if isinstance(value, dict) and "value" in value and "unit" in value:
        if value["unit"] is None:
            return f"{value['value']:.4g} (unit not catalogued)"
        return f"{value['value']:.4g} {_PRETTY_UNITS.get(value['unit'], value['unit'])}"
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, dict):
        return json.dumps(value)
    return str(value)


def _summary_text(view: dict[str, Any]) -> str:
    legacy = view["legacy_material_id"]
    lines = [
        f"{legacy}  (Materials Project ID {view['material_id']})" if legacy else view["material_id"]
    ]
    meta = {"material_id", "legacy_material_id", "source", "database_version"}
    meta |= {"level_of_theory", "licence", "from_cache"}
    for key, value in view.items():
        if key in meta:
            continue
        if key == "symmetry" and isinstance(value, dict):
            system = str(value.get("crystal_system", "?")).lower()
            text = (
                f"{value.get('symbol')} (No. {value.get('number')}), {system}, "
                f"point group {value.get('point_group')}"
            )
        else:
            text = _value_text(value)
        lines.append(f"  {key:<26} {text}")
    if "band_gap" in view:
        lines.append(
            "  note: band_gap is a semi-local DFT value (too small); use it as a descriptor"
        )
    lines.append(f"  source: {view['source']}")
    return "\n".join(lines)


def _mp_summary(args: argparse.Namespace) -> int:
    from alphaqchip.databases.materials_project import MaterialsProjectClient, summary_view

    docs = MaterialsProjectClient().summary(args.material_ids, refresh=args.refresh)
    views = [summary_view(doc, record) for doc, record in docs]
    if args.json:
        print(json.dumps(views, indent=2, default=str))
        return 0
    print("\n\n".join(_summary_text(view) for view in views))
    found = {v["material_id"] for v in views} | {v["legacy_material_id"] for v in views}
    missing = [m for m in args.material_ids if m not in found]
    if missing:
        print(f"\nno document returned for: {', '.join(missing)}")
    return 0


def _check(args: argparse.Namespace) -> int:
    from alphaqchip.databases.health import check_all
    from alphaqchip.databases.optimade import KNOWN_PROVIDERS

    unknown = [p for p in args.providers if p not in KNOWN_PROVIDERS]
    if unknown:
        known = ", ".join(sorted(KNOWN_PROVIDERS))
        raise SystemExit(f"unknown OPTIMADE provider(s): {', '.join(unknown)}; known: {known}")
    results = check_all(args.providers or None, timeout=args.timeout)
    rows = [[r.service, r.status, f"{r.seconds:.1f} s", r.detail] for r in results]
    print(table(["service", "status", "time", "detail"], rows))
    failed = [r.service for r in results if r.status == "failed"]
    ok = sum(r.status == "ok" for r in results)
    print(
        f"\n{ok} of {len(results)} services answered"
        + (f"; failed: {', '.join(failed)}" if failed else "")
    )
    return 3 if failed else 0


def _datasets(args: argparse.Namespace) -> int:
    from alphaqchip.databases.catalog import datasets

    for d in datasets(args.relevance):
        verified = f" (verified {d.licence_verified})" if d.licence_verified else ""
        print(f"[{d.relevance:6s}] {d.name}  <{d.url}>")
        print(f"         access: {', '.join(d.access)} | theory: {d.level_of_theory}")
        print(f"         use: {d.use_in_alphaqchip}")
        print(f"         licence: {d.licence}{verified}")
    return 0
