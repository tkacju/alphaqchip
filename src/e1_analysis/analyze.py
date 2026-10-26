"""The pre-registered E1 analysis.

**Steps:**
1. **Validate** the dataset (``schema.validate``) and check the criteria hash against the
   frozen value and the manifest.
2. **Normalise every row** with the bright and dark references of its register, pooled over
   runs: p = (c - d) / (b - d), e = 2 p - 1, with Poisson variances propagated.
   - Pooling keeps reference noise out of every point.
   - Interleaving makes a slow count drift common to all exposures of a run, so it cannot
     mimic a decay. Gate G6 bounds the drift with the per-run references.
3. **Phase-cycle each setting within each run:**
   - ZQ: the mean over the four preparation phases (DQ and SQ cancel), times the receiver sign;
   - SQ: (1/2) sum_phi e_phi (cos phi, sin phi);
   - ZZ: the mean.

   **Receiver alternation.** ZQ and ZZ are measured with both receiver signs and combined
   as (x(+) - x(-)) / 2, which cancels every receiver-independent offset. That includes the
   offset from noise in the pooled references. The remainder, (x(+) + x(-)) / 2, is the
   background estimate, reported only.
4. **Average over runs** (inverse-variance weights). **Fit**
   z(n) = A exp(-gamma n) exp(i theta) to ZQ and SQ, laser on and off.
5. **Estimands:**
   - back-action rates gamma_on - gamma_off;
   - R = rate(ZQ) / rate(SQ), with a delta-method interval;
   - a run bootstrap as a secondary check;
   - dZZ = ZZ(bright) - ZZ(reference) at n_T2.
6. **Validity gates G1-G8** (negative controls, dynamic range, saturation, drift, model
   adequacy, references). **Tests T1-T3** with outcome PASS / FAIL / INCONCLUSIVE.

A failed gate makes the dependent tests INCONCLUSIVE. It never turns into a pass.
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from e1_analysis import criteria as crit
from e1_analysis.fit import DecayFit, fit_complex_decay, profile_gamma_bounds
from e1_analysis.schema import Dataset, read, validate, warnings

Key = tuple[str, str, int, str, str, float, int, int]  # reg, laser, echo, rf, fam, zph, n, sign
MERGED, BACKGROUND = 0, 2  # sign codes of the receiver-alternated signal and its background


def signal_sign(fam: str) -> int:
    """The sign code of the analysed series: alternated for ZQ and ZZ, as measured for SQ."""
    return MERGED if fam in ("zq", "zz") else 1


@dataclass(frozen=True)
class Point:
    x: float
    y: float
    vx: float
    vy: float


# ---------------------------------------------------------------- normalisation and cycling


def references(ds: Dataset) -> dict[tuple[int, str], tuple[float, float, float, float]]:
    """(run, register) -> (b, var b, d, var d) in counts per shot."""
    acc: dict[tuple[int, str, str], list[int]] = defaultdict(lambda: [0, 0])
    for r in ds.records:
        if r.sequence in ("ref_bright", "ref_dark"):
            a = acc[(r.run, r.register, r.sequence)]
            a[0] += r.counts
            a[1] += r.shots
    out = {}
    for (run, reg, seq), (c, s) in acc.items():
        if seq != "ref_bright":
            continue
        cd, sd = acc[(run, reg, "ref_dark")]
        out[(run, reg)] = (c / s, max(c, 1) / s**2, cd / sd, max(cd, 1) / sd**2)
    return out


def pooled_references(ds: Dataset) -> dict[str, tuple[float, float, float, float]]:
    """register -> (b, var b, d, var d), pooled over all runs."""
    acc: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
    for r in ds.records:
        if r.sequence in ("ref_bright", "ref_dark"):
            a = acc[(r.register, r.sequence)]
            a[0] += r.counts
            a[1] += r.shots
    out = {}
    for (reg, seq), (c, s) in acc.items():
        if seq == "ref_bright":
            cd, sd = acc[(reg, "ref_dark")]
            out[reg] = (c / s, max(c, 1) / s**2, cd / sd, max(cd, 1) / sd**2)
    return out


def cycled(ds: Dataset) -> dict[int, dict[Key, Point]]:
    """run -> key -> phase-cycled point."""
    refs = pooled_references(ds)
    vals: dict[tuple[int, Key, str], list[tuple[float, float, float]]] = defaultdict(list)
    for r in ds.records:
        if r.sequence.startswith("ref_"):
            continue
        b, vb, d, vd = refs[r.register]
        rate = r.counts / r.shots
        p = (rate - d) / (b - d)
        var_p = (max(r.counts, 1) / r.shots**2 + p**2 * vb + (1 - p) ** 2 * vd) / (b - d) ** 2
        fam = "zq" if r.sequence.startswith("zq") else r.sequence
        key: Key = (r.register, r.laser, r.echo, r.rf, fam, r.zq_phase_deg, r.n_rep,
                    r.receiver_sign)
        vals[(r.run, key, r.sequence)].append((math.radians(r.prep_phase_deg), 2 * p - 1,
                                               4 * var_p))
    out: dict[int, dict[Key, Point]] = defaultdict(dict)
    keys = {(run, key) for run, key, _ in vals}
    for run, key in keys:
        fam, sign = key[4], key[7]
        if fam == "zq":
            xs = vals.get((run, key, "zq_x"), [])
            ys = vals.get((run, key, "zq_y"), [])
            x = sign * float(np.mean([e for _, e, _ in xs])) if xs else math.nan
            vx = float(np.sum([v for _, _, v in xs])) / len(xs) ** 2 if xs else math.inf
            y = sign * float(np.mean([e for _, e, _ in ys])) if ys else math.nan
            vy = float(np.sum([v for _, _, v in ys])) / len(ys) ** 2 if ys else math.inf
        elif fam == "sq":
            rows = vals[(run, key, "sq")]
            x = 0.5 * sum(math.cos(ph) * e for ph, e, _ in rows)
            y = 0.5 * sum(math.sin(ph) * e for ph, e, _ in rows)
            vx = 0.25 * sum(math.cos(ph) ** 2 * v for ph, _, v in rows)
            vy = 0.25 * sum(math.sin(ph) ** 2 * v for ph, _, v in rows)
        else:  # zz
            rows = vals[(run, key, "zz")]
            x = sign * float(np.mean([e for _, e, _ in rows]))
            vx = float(np.sum([v for _, _, v in rows])) / len(rows) ** 2
            y, vy = 0.0, math.inf
        out[run][key] = Point(x, y, vx, vy)
    for pts in out.values():  # receiver alternation
        for key in [k for k in pts if k[4] in ("zq", "zz") and k[7] == 1]:
            partner = (*key[:7], -1)
            if partner not in pts:
                continue
            pp, pm = pts[key], pts[partner]
            merged, bg = (*key[:7], MERGED), (*key[:7], BACKGROUND)
            pts[merged] = Point(0.5 * (pp.x + pm.x), 0.5 * (pp.y + pm.y),
                                0.25 * (pp.vx + pm.vx), 0.25 * (pp.vy + pm.vy))
            pts[bg] = Point(0.5 * (pp.x - pm.x), 0.5 * (pp.y - pm.y),
                            0.25 * (pp.vx + pm.vx), 0.25 * (pp.vy + pm.vy))
    return out


def aggregate(per_run: dict[int, dict[Key, Point]], runs: list[int]) -> dict[Key, Point]:
    acc: dict[Key, list[Point]] = defaultdict(list)
    for run in runs:
        for key, p in per_run.get(run, {}).items():
            acc[key].append(p)
    return {key: _combine(ps) for key, ps in acc.items()}


def _wmean(xs: list[float], vs: list[float]) -> tuple[float, float]:
    w = np.array([1 / v if math.isfinite(v) and v > 0 else 0.0 for v in vs])
    if w.sum() == 0:
        return math.nan, math.inf
    x = np.array([0.0 if not math.isfinite(v) else v for v in xs])
    return float(np.sum(w * x) / w.sum()), float(1 / w.sum())


def _combine(ps: list[Point]) -> Point:
    x, vx = _wmean([p.x for p in ps], [p.vx for p in ps])
    y, vy = _wmean([p.y for p in ps], [p.vy for p in ps])
    return Point(x, y, vx, vy)


# ------------------------------------------------------------------------------- fitting


def fit_series(agg: dict[Key, Point], register: str, laser: str, echo: int, fam: str,
               zq_phase: float, n_max: int | None = None) -> DecayFit | None:
    pts = sorted((k[6], p) for k, p in agg.items()
                 if k[0] == register and k[1] == laser and k[2] == echo and k[3] == "on"
                 and k[4] == fam and k[5] == zq_phase and k[7] == signal_sign(fam)
                 and (n_max is None or k[6] <= n_max))
    if len(pts) < 3:
        return None
    n = np.array([float(k) for k, _ in pts])
    x = np.array([p.x for _, p in pts])
    y = np.array([p.y if math.isfinite(p.vy) else 0.0 for _, p in pts])
    vx = np.array([p.vx for _, p in pts])
    vy = np.array([p.vy if math.isfinite(p.vy) else 1e12 for _, p in pts])
    return fit_complex_decay(n, x, y, vx, vy)


def ratio(num: float, var_num: float, den: float, var_den: float) -> tuple[float, float]:
    """r = num / den with the delta-method standard error."""
    if den == 0:
        return math.inf, math.inf
    r = num / den
    return r, math.sqrt(var_num / den**2 + r**2 * var_den / den**2)


@dataclass(frozen=True)
class Rates:
    zq_on: DecayFit
    zq_off: DecayFit | None
    sq_on: DecayFit
    sq_off: DecayFit | None

    def backaction(self, fam: str) -> tuple[float, float]:
        on = self.zq_on if fam == "zq" else self.sq_on
        off = self.zq_off if fam == "zq" else self.sq_off
        if off is None:
            return on.gamma, on.gamma_se**2
        return on.gamma - off.gamma, on.gamma_se**2 + off.gamma_se**2

    def r(self) -> tuple[float, float]:
        gz, vz = self.backaction("zq")
        gs, vs = self.backaction("sq")
        return ratio(gz, vz, gs, vs)


Series = tuple[list[float], list[float], list[float], list[float], list[float]]


def series(agg: dict[Key, Point], register: str, laser: str, fam: str, zq_phase: float,
           n_max: int | None = None) -> Series:
    """(n, x, y, var x, var y) of one analysed series."""
    pts = sorted((k[6], p) for k, p in agg.items()
                 if k[0] == register and k[1] == laser and k[2] == 1 and k[3] == "on"
                 and k[4] == fam and k[5] == zq_phase and k[7] == signal_sign(fam)
                 and (n_max is None or k[6] <= n_max))
    return ([float(k) for k, _ in pts], [p.x for _, p in pts],
            [p.y if math.isfinite(p.vy) else 0.0 for _, p in pts], [p.vx for _, p in pts],
            [p.vy if math.isfinite(p.vy) else 1e12 for _, p in pts])


def robust_r_lower(agg: dict[Key, Point], register: str, zq_phase: float, n_max: int | None,
                   rt: Rates, k: float) -> float:
    """A conservative k-sigma lower bound of R that stays valid when ZQ dies before the first
    exposure point: the profile lower bound of gamma_zq(on), minus gamma_zq(off) + k se,
    over gamma_sq(back-action) + k se."""
    n, x, y, vx, vy = series(agg, register, "on", "zq", zq_phase, n_max)
    _, g_lo, _ = profile_gamma_bounds(n, x, y, vx, vy, k=k)
    off = (rt.zq_off.gamma + k * rt.zq_off.gamma_se) if rt.zq_off is not None else 0.0
    gs, vs = rt.backaction("sq")
    den = gs + k * math.sqrt(vs)
    return (g_lo - off) / den if den > 0 and math.isfinite(g_lo) else -math.inf


def rates(agg: dict[Key, Point], register: str, zq_phase: float,
          zq_n_max: int | None = None) -> Rates | None:
    """Laser-on and laser-off fits. ``zq_n_max`` restricts the ZQ fit (T1: the part of the
    grid matched to the threshold)."""
    zq_on = fit_series(agg, register, "on", 1, "zq", zq_phase, zq_n_max)
    sq_on = fit_series(agg, register, "on", 1, "sq", 0.0)
    if zq_on is None or sq_on is None:
        return None
    return Rates(zq_on, fit_series(agg, register, "off", 1, "zq", zq_phase, zq_n_max), sq_on,
                 fit_series(agg, register, "off", 1, "sq", 0.0))


# ------------------------------------------------------------------------------- analysis


def _gate(ok: bool, **values: Any) -> dict[str, Any]:
    return {"pass": bool(ok), **values}


def analyze(ds: Dataset, criteria_path: str | Path = crit.DEFAULT,
            resamples: int | None = None) -> dict[str, Any]:
    """``resamples`` overrides the bootstrap size (a recorded deviation; for tests only)."""
    cri, chash = crit.load(criteria_path)
    frozen = crit.frozen_hash(criteria_path)
    rep: dict[str, Any] = {
        "dataset_id": ds.manifest.get("dataset_id"),
        "synthetic": bool(ds.manifest.get("synthetic", False)),
        "criteria": {"version": cri.get("version"), "sha256": chash, "frozen_sha256": frozen,
                     "manifest_sha256": ds.manifest.get("criteria_sha256")},
    }
    rep["criteria"]["pre_registered"] = (chash == frozen
                                         and chash == ds.manifest.get("criteria_sha256"))
    errors = validate(ds)
    rep["validation"] = {"errors": errors, "warnings": warnings(ds)}
    if errors:
        rep["tests"] = {t: {"outcome": "INCONCLUSIVE", "reason": "dataset invalid"}
                        for t in cri["tests"]}
        return rep
    m = ds.manifest
    reg = m["register"]["id"]
    sigma = float(cri["analysis"]["sigma_level"])
    t1_phase = float(m.get("t1_zq_phase_deg", cri["design"]["t1_zq_phase_deg"]))
    per_run = cycled(ds)
    runs = sorted(per_run)
    agg = aggregate(per_run, runs)
    t1_max = int(m["grids"]["zq_t1_max"][0])
    rt = rates(agg, reg, t1_phase, t1_max)
    full = rates(agg, reg, t1_phase)
    if rt is None:
        rep["tests"] = {t: {"outcome": "INCONCLUSIVE", "reason": "T1 series missing"}
                        for t in cri["tests"]}
        return rep
    gz, vz = rt.backaction("zq")
    gs, vs = rt.backaction("sq")
    r, sr = rt.r()
    rep["fits"] = {k: (f.as_dict() if f is not None else None) for k, f in
                   (("zq_on", rt.zq_on), ("zq_off", rt.zq_off), ("sq_on", rt.sq_on),
                    ("sq_off", rt.sq_off))}
    rep["estimands"] = {"zq_backaction_rate": gz, "zq_backaction_se": math.sqrt(vz),
                        "sq_backaction_rate": gs, "sq_backaction_se": math.sqrt(vs),
                        "R": r, "R_se": sr}
    rep["estimands"]["R_lower_robust"] = robust_r_lower(agg, reg, t1_phase, t1_max, rt, sigma)
    if full is not None:  # T3: the whole ZQ grid
        gzf, vzf = full.backaction("zq")
        rf, srf = full.r()
        rep["estimands"].update({"zq_backaction_rate_full": gzf,
                                 "zq_backaction_se_full": math.sqrt(vzf),
                                 "R_full": rf, "R_full_se": srf})
        rep["fits"]["zq_on_full"] = full.zq_on.as_dict()
    # secondary: bootstrap over runs
    bs = cri["analysis"]["bootstrap"]
    rng = np.random.default_rng(int(bs["seed"]))
    boots = []
    n_boot = int(bs["resamples"]) if resamples is None else resamples
    for _ in range(n_boot):
        pick = list(rng.choice(runs, size=len(runs), replace=True))
        rb = rates(aggregate(per_run, pick), reg, t1_phase, t1_max)
        if rb is not None:
            boots.append(rb.r()[0])
    arr = np.array([b for b in boots if math.isfinite(b)])
    q = float(1 - math.erf(sigma / math.sqrt(2))) / 2
    lo, hi = (float(np.quantile(arr, q)), float(np.quantile(arr, 1 - q))) if arr.size else \
        (math.nan, math.nan)
    width_p = 2 * sigma * sr
    rep["bootstrap"] = {"resamples": int(arr.size), "override": resamples,
                        "R_sd": float(np.std(arr)) if arr.size else math.nan,
                        "interval": [lo, hi],
                        "agrees_with_primary": bool(abs((hi - lo) - width_p)
                                                    <= bs["max_width_difference"] * width_p)}
    # ZZ (T2)
    t2 = m.get("t2_phases_deg", cri["design"]["t2_phases_deg"])
    n_t2 = int(cri["design"]["n_t2"])
    zb = agg.get((reg, "on", 0, "on", "zz", float(t2["bright"]), n_t2, MERGED))
    zr = agg.get((reg, "on", 0, "on", "zz", float(t2["reference"]), n_t2, MERGED))
    if zb is not None and zr is not None:
        rep["estimands"]["dZZ"] = zb.x - zr.x
        rep["estimands"]["dZZ_se"] = math.sqrt(zb.vx + zr.vx)
    # ------------------------------------------------------------------- gates
    g = cri["gates"]
    gates: dict[str, Any] = {}
    a_zq = abs(rt.zq_on.amplitude)
    off = agg.get((reg, "on", 1, "off", "zq", t1_phase, 0, MERGED))
    if off is None:
        gates["G1_rf_off"] = _gate(False, reason="RF-off control missing")
    else:
        s_off = math.sqrt(off.vx)
        g1 = g["G1_rf_off"]
        gates["G1_rf_off"] = _gate(abs(off.x) <= g1["max_abs_over_signal"] * a_zq
                                   and sigma * s_off <= g1["max_3sigma_over_signal"] * a_zq,
                                   value=off.x, se=s_off, signal=a_zq)
    single = {k[:7] for k in agg if k[4] in ("zq", "zz") and k[7] in (1, -1)}
    merged = {k[:7] for k in agg if k[4] in ("zq", "zz") and k[7] == MERGED}
    bgs = [p for k, p in agg.items() if k[7] == BACKGROUND and k[4] == "zq" and k[3] == "on"]
    bg, s_bg = _wmean([p.x for p in bgs], [p.vx for p in bgs]) if bgs else (math.nan, math.inf)
    gates["G2_receiver_alternation"] = _gate(single == merged and bool(merged),
                                             missing=sorted(map(str, single - merged))[:5],
                                             background_reported=bg, background_se=s_bg,
                                             background_over_signal=bg / a_zq)
    gates["G3_laser_off"] = _gate(rt.zq_off is not None and rt.sq_off is not None)
    rthr = float(cri["tests"]["T1_protection"]["threshold"])
    sq_x = rt.sq_on.gamma * rt.sq_on.n_max
    zq_x = rthr * rt.sq_on.gamma * rt.zq_on.n_max
    lo_x, hi_x = g["G4_dynamic_range"]["sq_gamma_n_max"]
    gates["G4_dynamic_range"] = _gate(lo_x <= sq_x <= hi_x
                                      and zq_x >= g["G4_dynamic_range"]["zq_threshold_x_min"],
                                      sq_gamma_n_max=sq_x, zq_threshold_gamma_n_max=zq_x)
    last = agg.get((reg, "on", 1, "on", "sq", 0.0, rt.sq_on.n_max, 1))
    # the fitted SQ signal at the longest exposure over that point's standard error
    snr = (abs(rt.sq_on.amplitude) * math.exp(-rt.sq_on.gamma * rt.sq_on.n_max)
           / math.sqrt(0.5 * (last.vx + last.vy)) if last is not None else 0.0)
    gates["G5_sq_not_saturated"] = _gate(snr >= g["G5_sq_not_saturated"]["min_snr_at_n_max"],
                                         snr_at_n_max=snr)
    # drift: reference rate (first vs last third) and half-split rates
    refs = references(ds)
    bright = np.array([refs[(run, reg)][0] for run in runs])
    sd_b = np.array([math.sqrt(refs[(run, reg)][1]) for run in runs])
    k = max(1, len(runs) // 3)
    change = abs(np.mean(bright[-k:]) - np.mean(bright[:k])) / np.mean(bright)
    change_se = math.sqrt(np.sum(sd_b[-k:] ** 2) + np.sum(sd_b[:k] ** 2)) / k / np.mean(bright)
    half = len(runs) // 2
    first = rates(aggregate(per_run, runs[:half]), reg, t1_phase, t1_max)
    second = rates(aggregate(per_run, runs[half:]), reg, t1_phase, t1_max)
    splits = {}
    for fam, attr in (("zq", "zq_on"), ("sq", "sq_on")):
        if first is None or second is None:
            splits[fam] = math.inf
            continue
        fa, fb = getattr(first, attr), getattr(second, attr)
        splits[fam] = abs(fa.gamma - fb.gamma) / math.hypot(fa.gamma_se, fb.gamma_se)
    gd = g["G6_drift"]
    ref_ok = change <= gd["max_reference_change"] or change <= sigma * change_se
    gates["G6_drift"] = _gate(ref_ok and max(splits.values()) <= gd["max_half_split_sigma"],
                              reference_change=float(change), reference_change_se=change_se,
                              half_split_sigma=splits)
    pv = {k_: f["p_value"] for k_, f in rep["fits"].items() if f is not None}
    gates["G7_model_adequacy"] = _gate(min(pv.values()) >= g["G7_model_adequacy"]["min_p_value"],
                                       p_values=pv)
    b, vb, d, vd = pooled_references(ds)[reg]
    contrast = (b - d) / math.sqrt(vb + vd)
    gates["G8_references"] = _gate(contrast >= g["G8_references"]["min_contrast_sigma"],
                                   contrast_sigma=float(contrast),
                                   optical_contrast=float((b - d) / b))
    rep["gates"] = gates
    # ------------------------------------------------------------------- tests
    tests: dict[str, Any] = {}
    tc = cri["tests"]

    def blocked(req: list[str]) -> list[str]:
        return [x for x in req if not gates[x]["pass"]]

    t = tc["T1_protection"]
    bad = blocked(t["requires"])
    if bad:
        tests["T1_protection"] = {"outcome": "INCONCLUSIVE", "reason": f"gates failed: {bad}"}
    elif r + sigma * sr <= rthr:
        tests["T1_protection"] = {"outcome": "PASS", "R": r, "R_se": sr}
    elif r - sigma * sr > rthr or rep["estimands"]["R_lower_robust"] > rthr:
        tests["T1_protection"] = {"outcome": "FAIL", "R": r, "R_se": sr,
                                  "R_lower_robust": rep["estimands"]["R_lower_robust"]}
    else:
        tests["T1_protection"] = {"outcome": "INCONCLUSIVE", "R": r, "R_se": sr,
                                  "reason": "interval contains the threshold"}
    t = tc["T2_interference"]
    bad = blocked(t["requires"])
    if "dZZ" not in rep["estimands"]:
        tests["T2_interference"] = {"outcome": "INCONCLUSIVE", "reason": "ZZ series missing"}
    elif bad:
        tests["T2_interference"] = {"outcome": "INCONCLUSIVE", "reason": f"gates failed: {bad}"}
    else:
        s = int(m.get("t2_expected_sign", 1))
        d, sd = s * rep["estimands"]["dZZ"], rep["estimands"]["dZZ_se"]
        if d - sigma * sd >= t["min_effect"]:
            out = "PASS"
        elif d + sigma * sd < t["null_below"]:
            out = "FAIL"
        else:
            out = "INCONCLUSIVE"
        tests["T2_interference"] = {"outcome": out, "signed_dZZ": d, "se": sd}
    t = tc["T3_model"]
    bad = blocked(t["requires"])
    rng_r = t["ranges"][m["protocol"]]["R"]
    rng_g = t["ranges"][m["protocol"]]["zq_backaction_rate"]
    if bad or full is None:
        tests["T3_model"] = {"outcome": "INCONCLUSIVE",
                             "reason": f"gates failed: {bad}" if bad else "ZQ series missing"}
    else:
        e_ = rep["estimands"]
        r3, sr3 = e_["R_full"], e_["R_full_se"]
        g3, sg3 = e_["zq_backaction_rate_full"], e_["zq_backaction_se_full"]
        outside = (r3 + sigma * sr3 < rng_r[0] or r3 - sigma * sr3 > rng_r[1]
                   or g3 + sigma * sg3 < rng_g[0] or g3 - sigma * sg3 > rng_g[1]
                   or e_["R_lower_robust"] > rng_r[1])
        inside = rng_r[0] <= r3 <= rng_r[1] and rng_g[0] <= g3 <= rng_g[1]
        tests["T3_model"] = {"outcome": "FAIL" if outside else ("PASS" if inside
                                                                else "INCONCLUSIVE"),
                             "R_full": r3, "zq_backaction_rate_full": g3,
                             "ranges": {"R": rng_r, "rate": rng_g}}
    rep["tests"] = tests
    # optional control registers (reported, never gating)
    controls = {}
    for other in sorted({k_[0] for k_ in agg} - {reg}):
        ro = rates(agg, other, t1_phase)
        if ro is not None:
            controls[other] = {"R": ro.r()[0], "R_se": ro.r()[1]}
    rep["control_registers"] = controls
    return rep


def analyze_path(path: str | Path, criteria_path: str | Path = crit.DEFAULT) -> dict[str, Any]:
    return analyze(read(path), criteria_path)


def markdown(rep: dict[str, Any]) -> str:
    lines = [f"# E1 analysis report: {rep.get('dataset_id')}", ""]
    if rep.get("synthetic"):
        lines += ["**SYNTHETIC DATA** (not an experiment).", ""]
    c = rep["criteria"]
    lines += [f"Criteria v{c['version']}, sha256 `{c['sha256'][:16]}...`; pre-registered: "
              f"**{c['pre_registered']}** (frozen `{str(c['frozen_sha256'])[:16]}...`, manifest "
              f"`{str(c['manifest_sha256'])[:16]}...`).", ""]
    if rep["validation"]["errors"]:
        lines += ["**Dataset invalid:**", *[f"- {e}" for e in rep["validation"]["errors"][:20]]]
        return "\n".join(lines) + "\n"
    lines += ["| test | outcome | detail |", "|---|---|---|"]
    for name, t in rep["tests"].items():
        detail = ", ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}"
                           for k, v in t.items() if k != "outcome")
        lines.append(f"| {name} | **{t['outcome']}** | {detail} |")
    e = rep.get("estimands", {})
    lines += ["", "| estimand | value | se |", "|---|---|---|"]
    for k, se in (("zq_backaction_rate", "zq_backaction_se"),
                  ("sq_backaction_rate", "sq_backaction_se"), ("R", "R_se"), ("dZZ", "dZZ_se")):
        if k in e:
            lines.append(f"| {k} | {e[k]:.4g} | {e[se]:.3g} |")
    lines += ["", "| gate | pass | values |", "|---|---|---|"]
    for name, gt in rep.get("gates", {}).items():
        vals = ", ".join(f"{k}={v:.3g}" if isinstance(v, float) else f"{k}={v}"
                         for k, v in gt.items() if k != "pass")
        lines.append(f"| {name} | {gt['pass']} | {vals} |")
    b = rep.get("bootstrap", {})
    if b:
        lines += ["", f"Bootstrap over runs ({b['resamples']} resamples): R interval "
                  f"[{b['interval'][0]:.3g}, {b['interval'][1]:.3g}], agrees with the primary "
                  f"interval: {b['agrees_with_primary']}."]
    if rep["validation"]["warnings"]:
        lines += ["", "**Warnings:**", *[f"- {w}" for w in rep["validation"]["warnings"]]]
    return "\n".join(lines) + "\n"
