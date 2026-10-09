#!/usr/bin/env python
"""Screen structure databases for crystals that can host N@C60 (pristine C60 cages).

1. Candidates: the Crystallography Open Database (COD) text search for
   fullerene / C60 entries with coordinates (CIF files, symmetry expanded with
   ASE), and Materials Project structures with at least 60 sites containing
   carbon (OPTIMADE).
2. Every structure is searched for C60 cages
   (:mod:`alphaqchip.databases.fullerene_hosts`): pristine, derivatised,
   endohedral, fulleride or metal-containing.
3. Pristine, metal-free hosts are described from the structure: nearest cage
   spacing, nuclear spins around a cage, partial occupancy (disorder).
4. ``--cce N``: the nuclear-spin-bath limit of the N@C60 electron T2 (Hahn echo,
   S = 3/2 central transition, 0.35 T) by cluster-correlation expansion (PyCCE,
   ``make install-cce``) for up to N representative hosts without partial
   occupancy.

Outputs (``--out``, default results/nc60_host_screen): ``hosts.json`` (every
structure), ``screened.json`` (pristine hosts with descriptors and CCE T2) and
``hosts.md``. Every value carries its database record (provider, entry, URL,
retrieval date). Values are computed from database structures; nothing is
assumed.

    python scripts/nc60_host_screen.py --workers 6
    python scripts/nc60_host_screen.py --cce 20
"""

from __future__ import annotations

import argparse
import io
import json
import re
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from http.client import HTTPException
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.databases.fullerene_hosts import HostDescriptor, describe_host
from alphaqchip.databases.http import HttpClient, NetworkError, ResponseCache
from alphaqchip.databases.optimade import OptimadeClient

ROOT = Path(__file__).resolve().parents[1]
COD_SEARCH = "https://www.crystallography.net/cod/result"
COD_CIF = "https://www.crystallography.net/cod/{entry}.cif"
COD_TERMS = ("fullerene", "C60", "fullerite", "buckminsterfullerene")
MP_FILTER = 'elements HAS "C" AND nsites>=60 AND nelements<=3'
_FORMULA = re.compile(r"([A-Z][a-z]?)([0-9.]*)")


@dataclass
class Struct:
    provider: str
    entry_id: str
    formula: str
    cell: list[list[float]]
    symbols: list[str]
    positions: list[list[float]]
    partial_occupancy: bool
    url: str
    retrieved: str
    meta: dict[str, Any] = field(default_factory=dict)


def parse_formula(text: str | None) -> dict[str, float]:
    out: dict[str, float] = {}
    for symbol, count in _FORMULA.findall((text or "").strip("- ")):
        out[symbol] = out.get(symbol, 0.0) + (float(count) if count else 1.0)
    return out


def cod_candidates(http: HttpClient) -> dict[str, dict[str, Any]]:
    """COD entries with coordinates whose formula unit holds at least 60 carbon atoms."""
    found: dict[str, dict[str, Any]] = {}
    for term in COD_TERMS:
        rows = http.get(COD_SEARCH, {"text": term, "format": "json"}).json()
        for row in rows:
            flags = row.get("flags") or ""
            formula = parse_formula(row.get("formula"))
            if "has coordinates" not in flags or formula.get("C", 0.0) < 60:
                continue
            if int(row.get("nel") or 0) > 8:
                continue
            found.setdefault(str(row["file"]), {**row, "search_terms": []})
            found[str(row["file"])]["search_terms"].append(term)
    return found


def _cod_struct(http: HttpClient, entry: str, info: dict[str, Any]) -> Struct | str:
    """The symmetry-expanded COD structure, or the reason it could not be read."""
    import ase.io

    url = COD_CIF.format(entry=entry)
    response = None
    for attempt in range(4):
        try:
            response = http.get(url)
            break
        except (NetworkError, OSError, HTTPException) as exc:
            if attempt == 3:
                return f"download failed: {type(exc).__name__}"
            time.sleep(5.0 * (attempt + 1))
    assert response is not None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            atoms = ase.io.read(io.StringIO(response.text()), format="cif")
    except Exception as exc:  # malformed or unusual CIFs are reported, not fatal
        return f"CIF not readable by ASE: {type(exc).__name__}"
    occupancy = atoms.info.get("occupancy") or {}
    partial = any(v < 0.999 for d in occupancy.values() for v in d.values())
    keep = ("chemname", "commonname", "title", "doi", "year", "celltemp", "diffrtemp", "formula")
    return Struct(
        provider="cod",
        entry_id=entry,
        formula=atoms.get_chemical_formula(),
        cell=atoms.cell.array.tolist(),
        symbols=atoms.get_chemical_symbols(),
        positions=atoms.get_positions().tolist(),
        partial_occupancy=partial,
        url=url,
        retrieved=response.retrieved_at.date().isoformat(),
        meta={k: info.get(k) for k in keep},
    )


def _cod_struct_job(args: tuple[str, dict[str, Any]]) -> Struct | str:
    entry, info = args
    return _cod_struct(HttpClient(cache=ResponseCache()), entry, info)


def fetch_cod(
    http: HttpClient, meta: dict[str, dict[str, Any]], workers: int
) -> tuple[list[Struct], dict[str, str]]:
    """COD structures (downloads cached; CIF parsing in ``workers`` processes)."""
    structs: list[Struct] = []
    failed: dict[str, str] = {}
    entries = sorted(meta)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = pool.map(_cod_struct_job, [(e, meta[e]) for e in entries], chunksize=8)
        for i, (entry, result) in enumerate(zip(entries, results, strict=True)):
            if isinstance(result, Struct):
                structs.append(result)
            else:
                failed[entry] = result
            if i % 100 == 0:
                print(f"  COD: {i + 1}/{len(entries)} read", flush=True)
    return structs, failed


def fetch_mp(http: HttpClient, max_results: int) -> list[Struct]:
    client = OptimadeClient("mp", http=http)
    out = []
    for s, record in client.structures(MP_FILTER, page_limit=100, max_results=max_results):
        if s.lattice_vectors is None or s.cartesian_site_positions is None or not s.is_3d_periodic:
            continue
        out.append(
            Struct(
                provider="mp",
                entry_id=s.id,
                formula=s.formula or "",
                cell=[list(map(float, v)) for v in s.lattice_vectors],
                symbols=list(s.site_symbols),
                positions=[list(map(float, p)) for p in s.cartesian_site_positions],
                partial_occupancy=False,
                url=record.url,
                retrieved=record.retrieved_at.date().isoformat(),
                meta={
                    "level_of_theory": record.level_of_theory,
                    "stability": s.extra.get("_mp_stability"),
                },
            )
        )
    return out


def describe(s: Struct) -> HostDescriptor:
    return describe_host(
        s.provider,
        s.entry_id,
        s.formula,
        s.cell,
        s.symbols,
        s.positions,
        meta={
            **s.meta,
            "url": s.url,
            "retrieved": s.retrieved,
            "partial_occupancy": s.partial_occupancy,
            "nsites": len(s.symbols),
        },
    )


def host_row(h: HostDescriptor) -> dict[str, Any]:
    spins = h.spins
    return {
        "provider": h.provider,
        "entry_id": h.entry_id,
        "formula": h.formula,
        "verdict": h.verdict,
        "screened": h.screened,
        "cages_per_cell": len(h.cages),
        "disordered_cage": any(c.disordered for c in h.cages),
        "cage_spacing_angstrom": h.cage_spacing,
        "coformer": h.coformer,
        "spin_metals": list(h.spin_metals),
        "unknown_isotopes": list(h.unknown_isotopes),
        "spins_within_12A": None if spins is None else spins.counts,
        "nearest_spin_angstrom": None if spins is None else spins.nearest,
        "gamma2_r6": None if spins is None else spins.gamma2_r6,
        "meta": h.meta,
    }


def representatives(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """One structure per host compound (co-former composition per cage): the one measured
    nearest room temperature, without partial occupancy if possible."""
    groups: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        if not row["screened"] or row["unknown_isotopes"]:
            continue
        per_cage = {e: round(n / row["cages_per_cell"], 1) for e, n in row["coformer"].items()}
        groups.setdefault(json.dumps(per_cage, sort_keys=True), []).append(row)

    def rank(row: dict[str, Any]) -> tuple[float, ...]:
        meta = row["meta"]
        temp = meta.get("celltemp") or meta.get("diffrtemp")
        dt = abs(float(temp) - 295.0) if temp else 150.0
        return (float(bool(meta.get("partial_occupancy"))), dt, -float(meta.get("year") or 0))

    return [sorted(g, key=rank)[0] for g in groups.values()]


def run_cce(s: Struct, host: HostDescriptor) -> dict[str, Any]:
    from alphaqchip.materials.isotopes import ISOTOPES, UnknownIsotopeError, natural_abundances
    from alphaqchip.spin.cce import (
        CceSpec,
        CentralSpin,
        Structure,
        bath_t2,
        qubit_states,
        revival_times,
        triples,
    )
    from alphaqchip.spin.cce_presets import GAMMA_13C

    crystal = Structure(
        cell=triples(s.cell),
        symbols=tuple(s.symbols),
        positions=triples(s.positions),
        source={
            "database": s.provider,
            "entry": s.entry_id,
            "url": s.url,
            "retrieved": s.retrieved,
        },
    ).shifted(np.asarray(host.cages[0].center))
    isotopes: dict[str, dict[str, float]] = {}
    for element in sorted(set(crystal.symbols)):
        try:
            abundances = natural_abundances(element)
        except UnknownIsotopeError:
            continue
        spins = {
            f"{a}{element}": f
            for a, f in abundances.items()
            if ISOTOPES[(element, a)].has_nuclear_spin
        }
        if spins:
            isotopes[element] = spins
    protons = "H" in isotopes
    # dense baths (an element whose isotopes mostly carry spin: H, N, F, P, Cl, Br, I, ...)
    # converge within a smaller radius and are far heavier to expand
    dense = any(sum(f.values()) > 0.5 for el, f in isotopes.items() if el != "C")
    alpha, beta = qubit_states(1.5, 0.5, -0.5)
    spec = CceSpec(
        structure=crystal,
        center=CentralSpin(spin=1.5, g=2.00210, alpha=alpha, beta=beta, label="N@C60 central"),
        isotopes=isotopes,
        field_gauss=(0.0, 0.0, 3500.0),
        times_ms=revival_times(0.2 if protons else 4.0, 200, 0.35, GAMMA_13C),
        seeds=(1, 2, 3) if dense else tuple(range(1, 9)),
        r_bath=25.0 if dense else 40.0,
        r_dipole=6.0 if dense else 8.0,
    )
    start = time.perf_counter()
    result = bath_t2(spec)
    return {
        "T2_bath_ms": result.t2_ms(),
        "summary": result.summary(),
        "isotopes": isotopes,
        "r_bath": spec.r_bath,
        "r_dipole": spec.r_dipole,
        "seeds": list(spec.seeds),
        "walltime_s": time.perf_counter() - start,
        "method": "CCE-2 (PyCCE 1.1.1), Hahn echo, N at the cage centre, S = 3/2 mS = +1/2 <-> "
        "-1/2, 0.35 T; natural isotopes of every element with isotope data",
    }


def write_markdown(path: Path, rows: list[dict[str, Any]], screened: list[dict[str, Any]]) -> None:
    verdicts: dict[str, int] = {}
    for row in rows:
        key = row["verdict"].split(" (")[0]
        verdicts[key] = verdicts.get(key, 0) + 1
    lines = [
        "# N@C60 host screen (structure databases)",
        "",
        f"{len(rows)} structures examined ({datetime.now(UTC).date().isoformat()}). Verdicts:",
        "",
        *[f"- {k}: {v}" for k, v in sorted(verdicts.items(), key=lambda kv: -kv[1])],
        "",
        "## Pristine, metal-free C60 hosts (one structure per compound)",
        "",
        "| entry | formula | co-former per cage | cage spacing (nm) | nearest 1H (nm) | "
        "gamma^2/r^6 | partial occupancy | CCE T2 bath (ms) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for row in sorted(screened, key=lambda r: r["gamma2_r6"] or 0.0):
        per_cage = ", ".join(
            f"{e}{n / row['cages_per_cell']:.3g}" for e, n in sorted(row["coformer"].items())
        )
        h = (row["nearest_spin_angstrom"] or {}).get("H")
        t2 = (row.get("cce") or {}).get("T2_bath_ms")
        lines.append(
            f"| {row['provider']} {row['entry_id']} | {row['formula']} | {per_cage or '-'} | "
            f"{(row['cage_spacing_angstrom'] or float('nan')) / 10:.3f} | "
            f"{'-' if h is None else f'{h / 10:.3f}'} | {row['gamma2_r6']:.3g} | "
            f"{'yes' if row['meta'].get('partial_occupancy') else 'no'} | "
            f"{'-' if t2 is None else f'{t2:.3g}'} |"
        )
    path.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "nc60_host_screen")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--max-mp", type=int, default=3000)
    parser.add_argument("--cce", type=int, default=0, help="CCE for up to N representative hosts")
    parser.add_argument("--reuse", action="store_true", help="reuse structures.json")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    http = HttpClient(cache=ResponseCache())

    cache = args.out / "structures.json"
    if args.reuse and cache.exists():
        saved = json.loads(cache.read_text())
        cod = [Struct(**x) for x in saved["cod"]]
        mp = [Struct(**x) for x in saved["mp"]]
        failed = saved["failed"]
        print(f"reused {len(cod)} COD and {len(mp)} MP structures from {cache}", flush=True)
    else:
        meta = cod_candidates(http)
        print(f"COD: {len(meta)} candidate entries with >= 60 C per formula unit", flush=True)
        cod, failed = fetch_cod(http, meta, args.workers)
        print(f"COD: {len(cod)} structures read, {len(failed)} not readable", flush=True)
        mp = fetch_mp(http, args.max_mp)
        print(f"MP: {len(mp)} structures with >= 60 sites containing C", flush=True)
        payload = {"cod": [asdict(x) for x in cod], "mp": [asdict(x) for x in mp], "failed": failed}
        cache.write_text(json.dumps(payload, default=str))

    rows: list[dict[str, Any]] = []
    by_key: dict[tuple[str, str], tuple[Struct, HostDescriptor]] = {}
    for s in [*cod, *mp]:
        host = describe(s)
        rows.append(host_row(host))
        by_key[(s.provider, s.entry_id)] = (s, host)
    print(f"described {len(rows)} structures", flush=True)

    screened = representatives(rows)
    print(f"{sum(r['screened'] for r in rows)} pristine metal-free; {len(screened)} compounds")
    ordered = sorted(
        (r for r in screened if not r["meta"].get("partial_occupancy")),
        key=lambda r: r["gamma2_r6"] or 0.0,
    )
    # spread over the nuclear-spin range, from spin-free to proton-rich hosts
    picks = np.unique(np.linspace(0, len(ordered) - 1, min(args.cce, len(ordered))).round())
    todo = [ordered[int(i)] for i in picks] if args.cce and ordered else []
    for row in todo:
        s, host = by_key[(row["provider"], row["entry_id"])]
        try:
            row["cce"] = run_cce(s, host)
            print(
                f"  CCE {row['provider']} {row['entry_id']} {row['formula']}: "
                f"T2 = {row['cce']['T2_bath_ms']:.4g} ms ({row['cce']['walltime_s']:.0f} s)",
                flush=True,
            )
        except Exception as exc:  # report and continue with the next host
            row["cce"] = {"error": f"{type(exc).__name__}: {str(exc)[:300]}"}
            print(f"  CCE {row['entry_id']} failed: {row['cce']['error']}", flush=True)

    (args.out / "hosts.json").write_text(json.dumps(rows, indent=1, default=str))
    (args.out / "screened.json").write_text(json.dumps(screened, indent=1, default=str))
    (args.out / "failed.json").write_text(json.dumps(failed, indent=1))
    write_markdown(args.out / "hosts.md", rows, screened)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
