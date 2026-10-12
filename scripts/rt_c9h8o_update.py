"""What the full N@C60-C9H8O preprint changes (ChemRxiv 10.26434/chemrxiv.15006604/v1, full text
supplied by the user on 2026-10-12; a preprint, not peer reviewed).

1. **Hamiltonian benchmark.** The register Hamiltonian with the paper's fitted parameters (g,
   14N A, D, E) against the paper's own spectra: the ENDOR lines and the satellite powder peaks.
2. **Orientation.** D' = D (3 cos^2 theta - 1)/2 + (3/2) E sin^2 theta cos 2phi is the axial
   splitting along the field. This gives the fraction of a random powder that meets the
   level-structure requirement of the device screens (10.8 MHz for R4, 12.4 MHz for R1-R3).
3. **Strict pipeline and device screens.** R4 with the derivative in place of pristine N@C60:
   - C1: the measured ZFS with the addend axis along B0 (D' = D);
   - C1p: perpendicular (|D'| = D/2), the most probable powder orientation;
   - C2 and C2p: as C1 and C1p, plus the derivative's measured room-temperature T1 = 174 us and
     Hahn T2 = 7.63 us. These replace pristine N@C60's 120 us and 80 us; the pipeline's Orbach
     law scales them to 250 K.

   The 15N isotopologue is assumed, so R4's design is kept. ZFS and relaxation are electronic
   properties, transferred from the 14N measurement.
4. **Qudit (embedded) code, at code capacity.** The S = 3/2 code |0_L> = (sqrt3|-1/2> + |+3/2>)/2,
   |1_L> = (sqrt3|+1/2> + |-3/2>)/2 corrects one S_z kick (Knill-Laflamme for {I, S_z}).
   - **Noise model.** The measured coherences of order 1, 2 and 3 (7.63, 3.68, 2.27 us) decay
     exponentially at a rate close to proportional to the order. A Cauchy-distributed phase
     reproduces both features: E[exp(i dm phi)] = exp(-dm t / T2).
   - **Comparison.** Code with ideal instantaneous recovery against the bare central-transition
     qubit (Delta m = 1) under the same noise.

Output: results/rt_program/c9h8o_update.{json,md}.

    PYTHONPATH=src:scripts python scripts/rt_c9h8o_update.py
"""

from __future__ import annotations

import json
import math
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.evidence import load_evidence
from alphaqchip.spin.registers import nc60_register

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "results" / "rt_program"


# --------------------------------------------------------------- 1. Hamiltonian benchmark
def benchmark(db: Any) -> dict[str, Any]:
    d = db.parameter("nc60.c9h8o.zfs_D", "MHz") * 1e6
    e = db.parameter("nc60.c9h8o.zfs_E", "MHz") * 1e6
    a = db.parameter("nc60.c9h8o.14N.hyperfine", "MHz") * 1e6
    g = db.parameter("nc60.c9h8o.g")
    mol = nc60_register(nitrogen="14N", static_zfs_hz=d, hyperfine_hz=a, g_e=g, db=db, zfs_e_hz=e)
    out: dict[str, Any] = {
        "paper_endor_MHz": [6.8, 9.0, 22.8, 24.9],
        "paper_satellite_span_G": 22.0,
    }
    endor = set()
    for b in (0.3441, 0.3463):
        for th in (0.0, 90.0):
            f = b * np.array([math.sin(math.radians(th)), 0.0, math.cos(math.radians(th))])
            for fr, _, _, _ in mol.transitions(tuple(f), drive_spin=1, axis="y"):
                if 1e6 < fr < 40e6:
                    endor.add(round(fr / 1e6, 1))
    out["model_endor_MHz"] = sorted(endor)
    nu = 9.6e9
    spans = {}
    for th in (0.0, 90.0):
        ax = np.array([math.sin(math.radians(th)), 0.0, math.cos(math.radians(th))])
        track: dict[tuple[int, int], list[tuple[float, float]]] = {}
        for b in np.linspace(0.3405, 0.3455, 801):
            for fr, _, i, j in mol.transitions(
                tuple(b * ax), drive_spin=0, axis="y", min_relative_intensity=0.05
            ):
                if 9.3e9 < fr < 9.9e9:
                    track.setdefault((i, j), []).append((b, fr))
        fields = []
        for pts in track.values():
            arr = np.array(sorted(pts, key=lambda p: p[1]))
            if arr[0, 1] <= nu <= arr[-1, 1]:
                fields.append(float(np.interp(nu, arr[:, 1], arr[:, 0])) * 1e4)
        spans[f"theta_{th:g}"] = {"n_lines": len(fields), "span_G": max(fields) - min(fields)}
    out["model_satellite_span_G"] = spans
    return out


# --------------------------------------------------------------- 2. orientation
def orientation(db: Any) -> dict[str, Any]:
    d = db.parameter("nc60.c9h8o.zfs_D", "MHz")
    e = db.parameter("nc60.c9h8o.zfs_E", "MHz")
    rng = np.random.default_rng(1)
    n = 2_000_000
    cos_t = rng.uniform(-1, 1, n)
    phi = rng.uniform(0, 2 * math.pi, n)
    dp = np.abs(d * (3 * cos_t**2 - 1) / 2 + 1.5 * e * (1 - cos_t**2) * np.cos(2 * phi))
    out: dict[str, Any] = {"D_MHz": d, "E_MHz": e, "max_D_prime_MHz": float(dp.max())}
    for need in (10.8, 12.4):
        cone = math.degrees(math.acos(math.sqrt((2 * need / d + 1) / 3)))
        out[f"requirement_{need}MHz"] = {
            "powder_fraction_meeting_it": float(np.mean(dp >= need)),
            "cone_half_angle_deg_(E=0)": cone,
        }
    out["median_D_prime_MHz"] = float(np.median(dp))
    return out


# --------------------------------------------------------------- 3. strict + screens
def _variant(lib: Any, combo: Any, spec: dict[str, Any]) -> Any:
    from alphaqchip.core.estimate import Estimate
    from alphaqchip.core.provenance import Provenance

    prov = Provenance.design(spec["title"])
    mol = lib.molecule
    upd_mol: dict[str, Any] = {}
    el = mol.electron
    el_upd: dict[str, Any] = {}
    if "static_zfs_MHz" in spec:
        el_upd["static_zfs"] = Estimate.exact(spec["static_zfs_MHz"], "MHz", prov)
    if "inner_T2_over_T1" in spec and el.relaxation is not None:
        el_upd["relaxation"] = el.relaxation.model_copy(
            update={"inner_T2_over_T1": Estimate.exact(spec["inner_T2_over_T1"], "", prov)}
        )
    if el_upd:
        upd_mol["electron"] = el.model_copy(update=el_upd)
    if upd_mol:
        lib = lib.model_copy(update={"molecule": mol.model_copy(update=upd_mol)})
    if "T1_us" in spec:
        host = lib.hosts[combo.host]
        host = host.model_copy(
            update={
                "T1": Estimate.exact(spec["T1_us"], "us", prov),
                "T2_hahn": Estimate.exact(spec["T2_us"], "us", prov),
                "reference_temperature": Estimate.exact(spec["ref_K"], "K", prov),
                "combine_bath": False,
            }
        )
        lib = lib.model_copy(update={"hosts": {**lib.hosts, combo.host: host}})
    return lib


def screens(fast: bool) -> list[dict[str, Any]]:
    from verify_best_results import CASES, library_and_combo  # type: ignore[import-not-found]

    from alphaqchip.strict.device_screens import ScreenSettings, nc60_hook
    from alphaqchip.strict.evaluate import evaluate_strict
    from alphaqchip.strict.nc60 import build
    from alphaqchip.strict.search import SearchSettings

    coh = {"T1_us": 174.0, "T2_us": 7.63, "ref_K": 295.0, "inner_T2_over_T1": 7.63 / 174.0}
    specs = {
        "R4": {"title": "R4 as published (15N@C60, D' = 0)"},
        "R4-C1": {
            "title": "R4 + N@C60-C9H8O ZFS, addend axis along B0 (D' = 17.17 MHz)",
            "static_zfs_MHz": 17.17,
        },
        "R4-C1p": {
            "title": "R4 + N@C60-C9H8O ZFS, addend axis perpendicular (|D'| = 8.59 MHz)",
            "static_zfs_MHz": 8.585,
        },
        "R4-C2": {
            "title": "R4-C1 + derivative T1 174 us, Hahn T2 7.63 us (295 K)",
            "static_zfs_MHz": 17.17,
            **coh,
        },
        "R4-C2p": {
            "title": "R4-C1p + derivative T1 174 us, Hahn T2 7.63 us (295 K)",
            "static_zfs_MHz": 8.585,
            **coh,
        },
    }
    rows = []
    for name, spec in specs.items():
        t0 = time.time()
        lib, combo = library_and_combo(CASES["R4"])
        lib = _variant(lib, combo, spec)
        cand = build(combo, lib)
        strict = SearchSettings(target_errors=500).strict()
        hook = nc60_hook(
            combo,
            lib,
            ScreenSettings(detail="fast" if fast else "full", qec="always"),
            strict.physics,
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            res = evaluate_strict(cand, strict, device=hook)
        assert res.device is not None
        dev = res.device.to_dict()
        row = {
            "name": name,
            "title": spec["title"],
            "bound": res.bound,
            "requirement": res.requirement,
            "candidate_status": res.candidate_status,
            "screens": {
                r["name"]: {
                    "status": r["status"],
                    "value": r["value"],
                    "requirement": r.get("requirement"),
                }
                for r in dev["results"]
            },
            "walltime_s": time.time() - t0,
        }
        rows.append(row)
        print(
            f"{name:7s} bound {res.bound if res.bound is not None else float('nan'):.3f}  "
            f"status {res.candidate_status:22s} "
            + "  ".join(f"{k}: {v['status']}" for k, v in row["screens"].items())
            + f"  ({row['walltime_s']:.0f}s)",
            flush=True,
        )
    return rows


# --------------------------------------------------------------- 4. qudit code
def _sz() -> np.ndarray:
    return np.diag([1.5, 0.5, -0.5, -1.5])  # basis |+3/2>, |+1/2>, |-1/2>, |-3/2>


def qudit_code() -> dict[str, Any]:
    s3 = math.sqrt(3.0)
    zero = np.array([1.0, 0.0, s3, 0.0]) / 2.0  # (|+3/2> + sqrt3|-1/2>)/2
    one = np.array([0.0, s3, 0.0, 1.0]) / 2.0  # (sqrt3|+1/2> + |-3/2>)/2
    sz = _sz()
    code = np.stack([zero, one], axis=1)  # 4 x 2
    # Knill-Laflamme for {I, Sz}: <i|E^dag F|j> = c_EF delta_ij
    errs = [np.eye(4), sz]
    ok = True
    for e1 in errs:
        for e2 in errs:
            m = code.T @ e1.T @ e2 @ code
            ok &= abs(m[0, 1]) < 1e-12 and abs(m[0, 0] - m[1, 1]) < 1e-12
    err_space = sz @ code
    err_space /= np.linalg.norm(err_space, axis=0)
    p_c = code @ code.T
    p_e = err_space @ err_space.T
    # recovery: project on C (keep) or on E (map E -> C), else (higher order) map to C anyway
    rest = np.eye(4) - p_c - p_e

    def logical_infidelity(phi: float) -> float:
        u = np.diag(np.exp(-1j * phi * np.diag(sz)))
        # Kraus of the recovered logical channel: K1 = C^T U C, K2 = C^T R_E U C, K3 from 'rest'
        k1 = code.T @ u @ code
        k2 = code.T @ (code @ err_space.T) @ u @ code  # E basis -> C basis (index-matched)
        ks = [k1, k2]
        if np.linalg.norm(rest) > 1e-12:
            w, v = np.linalg.eigh(rest)
            r = v[:, w > 0.5]
            if r.shape[1]:
                ks.append(code.T @ (code[:, : r.shape[1]] @ r.T) @ u @ code)
        # entanglement fidelity of the logical channel with the identity
        fe = sum(abs(np.trace(k)) ** 2 for k in ks) / 4.0
        return 1.0 - fe

    def bare_infidelity(phi: float) -> float:
        # central-transition qubit {|+1/2>, |-1/2>}: relative phase phi
        return 1.0 - abs(1 + np.exp(-1j * phi)) ** 2 / 4.0

    # Cauchy-distributed phase with scale g = t/T2 (fit to the measured order scaling)
    rng = np.random.default_rng(7)
    out_rows = []
    for t_over_t2 in (0.01, 0.03, 0.1, 0.3):
        phis = rng.standard_cauchy(400_000) * t_over_t2
        phis = np.mod(phis + math.pi, 2 * math.pi) - math.pi
        sample = phis[:40_000]
        code_err = float(np.mean([logical_infidelity(p) for p in sample]))
        bare_err = float(np.mean([bare_infidelity(p) for p in sample]))
        out_rows.append(
            {
                "t_over_T2": t_over_t2,
                "code_entanglement_infidelity": code_err,
                "bare_entanglement_infidelity": bare_err,
                "ratio_code_over_bare": code_err / bare_err,
            }
        )
    # Gaussian phase noise with the same single-quantum decay (for contrast)
    gauss_rows = []
    for t_over_t2 in (0.01, 0.03, 0.1, 0.3):
        sigma = math.sqrt(2 * t_over_t2)  # exp(-sigma^2/2) = exp(-t/T2)
        sample = rng.normal(0.0, sigma, 40_000)
        code_err = float(np.mean([logical_infidelity(p) for p in sample]))
        bare_err = float(np.mean([bare_infidelity(p) for p in sample]))
        gauss_rows.append(
            {
                "t_over_T2": t_over_t2,
                "code": code_err,
                "bare": bare_err,
                "ratio": code_err / bare_err,
            }
        )
    t2 = (7.63, 3.68, 2.27)
    p_fit = float(np.polyfit(np.log([1, 2, 3]), np.log(t2), 1)[0])
    return {
        "knill_laflamme_{I,Sz}": bool(ok),
        "measured_T2_us_by_order": t2,
        "fitted_exponent_T2_vs_order": p_fit,
        "cauchy_model": out_rows,
        "gaussian_model_for_contrast": gauss_rows,
        "note": "code capacity: ideal, instantaneous syndrome measurement and recovery",
    }


def main() -> None:
    fast = "--fast" in sys.argv
    db = load_evidence()
    res: dict[str, Any] = {"source": "ChemRxiv 10.26434/chemrxiv.15006604/v1 (preprint, full text)"}
    res["benchmark"] = benchmark(db)
    print("benchmark:", json.dumps(res["benchmark"]))
    res["orientation"] = orientation(db)
    print("orientation:", json.dumps(res["orientation"]))
    res["qudit_code"] = qudit_code()
    print("qudit:", json.dumps(res["qudit_code"], indent=1))
    res["screens"] = screens(fast)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "c9h8o_update.json").write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
