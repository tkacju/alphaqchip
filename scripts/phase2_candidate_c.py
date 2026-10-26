"""Phase II, candidate C: falsification attempt on the 5 K N@C60 nuclear-memory island.

PR #13 reported Lambda 2.4-2.7 (Stim ratio). That was without leakage tracking, without 2D
spectators and with readout and storage as single probabilities. This script rebuilds the
per-round channels with everything the no-go audit added:
- **Leakage**, tracked explicitly (alphaqchip.phase2.leakage):
  - 7.2e-5 per CZ at 4 nm (Stage 2);
  - seepage per round = t_round / 0.227 s (escape of |3/2> at 5 K);
  - LRU efficiency eta per round, a hypothesis (no LRU exists for S = 3/2 molecules).
- **2D crosstalk isolation** (alphaqchip.phase2.spectators):
  - shelving is mandatory;
  - same-class active and parked molecules must stay >= R_excl apart (25 nm: 2.5e-4 leakage
    per pair per 2 us window), so gate layers are time-multiplexed into
    K_sub = (sqrt3/2)(R_excl/a)^2 / n_classes sub-layers of 2 us each;
  - residual crosstalk enters as correlated ZZ.
- **Activations:** each molecule is swapped in and out N_act times per round (2 swaps each).
- **Storage** during readout and multiplexing: electron jumps (|3/2> escape 0.227 s) plus
  nitrogen T2n (unmeasured).
- **Readout** from the correlated-shot audit: 0.49 % (independent shots + molecular flip), with
  NV ionisation variants.
- **CZ:** 1.45e-3 coherent, plus the quasi-static term (12.6 kHz bath, 626 ns), plus fast
  dephasing at T2_dd.

**Baseline ("plausible"):**
- deuterated material, T2_dd 2.09 ms, 4.3 nm, two classes (14N m_I 0/+1);
- swap 1.2e-3 (6 mT), T2n 100 ms, eta 0.5;
- R_excl 25 nm, N_act 1, ZZ 1e-4.

Then each of the ten hypotheses is varied one at a time over its range. Lambda is the Stim
ratio eps(5) / eps(7) with leakage-aware sampling.

``--refine [path]`` reruns the five decisive cases (``decisive_cases``) at 100k / 64k shots
(seed 21) and adds them, with 95 % intervals on Lambda, as ``refined_100k_64k_shots``.

Output: docs/phase2/data/candidate_c.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Any

from alphaqchip.arch.qec_sim import NoiseParams
from alphaqchip.phase2.leakage import LeakageParams, leaky_memory

OUT = Path("docs/phase2/data")


@dataclass(frozen=True)
class Island:
    t2dd: float = 2.09e-3
    quasi_rms_hz: float = 12.6e3
    tracking: float = 1.0
    t_cz: float = 0.626e-6
    cz_coherent: float = 1.45e-3
    t_1q: float = 0.91e-6
    pitch_nm: float = 4.3
    n_classes: int = 2
    r_excl_nm: float = 25.0
    window_s: float = 2e-6
    n_act: int = 1
    swap: float = 1.2e-3
    t_ro: float = 206e-6
    p_meas: float = 0.0049
    t2n: float = 0.1
    t_exit_storage: float = 0.227  # |3/2> escape time at 5 K
    lru: float = 0.5
    p_leak_cz: float = 7.2e-5
    p_zz: float = 1e-4

    def k_sub(self) -> float:
        return max(1.0, math.sqrt(3) / 2 * (self.r_excl_nm / self.pitch_nm) ** 2 / self.n_classes)

    def round_time(self) -> float:
        return self.t_ro + 4 * self.k_sub() * self.window_s

    def channels(self) -> tuple[NoiseParams, LeakageParams]:
        quasi = 0.40 * (2 * math.pi * self.quasi_rms_hz / self.tracking * self.t_cz) ** 2
        p2_dephase = quasi / 0.8 / 2 + self.t_cz / self.t2dd / 2
        p2_depol = max(0.0, self.cz_coherent - self.p_leak_cz) / 0.8
        p1 = self.t_1q / self.t2dd / 2 + 1e-4
        t_round = self.round_time()
        t_parked = t_round - 4 * self.window_s  # time each molecule spends stored
        data_z = (4 * self.window_s / self.t2dd / 2  # active windows at T2_dd
                  + t_parked / self.t2n / 2  # nitrogen storage
                  + 0.5 * t_parked / self.t_exit_storage  # electron jumps while shelved
                  + 2 * self.n_act * self.swap)
        data_x = 0.5 * t_parked / self.t_exit_storage
        n = NoiseParams(p2_depol=p2_depol, p2_dephase=p2_dephase, p1=p1, data_z=min(data_z, 0.5),
                        data_x=data_x, data_depol=2e-4, p_meas=self.p_meas, p_init=self.p_meas,
                        p_zz=self.p_zz)
        lk = LeakageParams(self.p_leak_cz, t_round / self.t_exit_storage, self.lru)
        return n, lk


def lam(isl: Island, shots: tuple[int, int] = (24_000, 16_000), seed: int = 5) -> dict[str, Any]:
    n, lk = isl.channels()
    p5 = leaky_memory(n, lk, 5, 5, shots[0], seed=seed)
    p7 = leaky_memory(n, lk, 7, 7, shots[1], seed=seed + 1)
    ratio = p5["per_round"] / p7["per_round"] if p7["per_round"] > 0 else math.inf
    return {"round_time_us": isl.round_time() * 1e6, "k_sub": isl.k_sub(),
            "p5": p5["per_round"], "p7": p7["per_round"], "errors5": p5["errors"],
            "errors7": p7["errors"], "Lambda_ratio": ratio,
            "stationary_leak": p5["stationary_leaked_fraction"],
            "data_z": n.data_z, "p2_dephase": n.p2_dephase, "p2_depol": n.p2_depol}


def variations(b: Island) -> dict[str, list[tuple[str, Island]]]:
    third = 1 / 3
    return {
        "H1 deuterated derivative and its 2H bath (CCE)": [
            ("bath 3x worse", replace(b, t2dd=b.t2dd * third, quasi_rms_hz=b.quasi_rms_hz * 3)),
            ("bath 3x better", replace(b, t2dd=b.t2dd * 3, quasi_rms_hz=b.quasi_rms_hz * third))],
        "H2 nitrogen T2n": [("17 ms", replace(b, t2n=0.017)), ("1 s", replace(b, t2n=1.0))],
        "H3 electron-nitrogen swap": [("2 mT (3.4e-3)", replace(b, swap=3.4e-3)),
                                      ("17 mT (4.7e-4)", replace(b, swap=4.7e-4))],
        "H4 single-molecule NV readout": [
            ("ionisation 1e-3 unheralded (0.63 %)", replace(b, p_meas=0.0063)),
            ("ionisation 1e-2 unheralded (1.9 %)", replace(b, p_meas=0.019))],
        "H5 shallow NV T2 / resonant readout": [
            ("NV T2 2.5 us: 7 shots, 288 us", replace(b, t_ro=288e-6))],
        "H6 classes (15N label or m_I preparation)": [
            ("3 classes (mixed isotopes)", replace(b, n_classes=3)),
            ("1 class (no preparation)", replace(b, n_classes=1))],
        "H7 slow-bath frequency tracking": [("3x tracking", replace(b, tracking=3.0))],
        "H8 2D crosstalk isolation": [
            ("R_excl 15 nm (cheaper, 5e-3 leakage/pair/window)",
             replace(b, r_excl_nm=15.0, p_zz=5e-3)),
            ("residual ZZ 1e-3", replace(b, p_zz=1e-3)),
            ("N_act 4 (8 swaps per round)", replace(b, n_act=4))],
        "H9 placement and orientation": [
            ("pitch 3.8 nm (CZ coherent 2.2e-3)", replace(b, pitch_nm=3.8, cz_coherent=2.2e-3,
                                                         t_cz=0.43e-6))],
        "H10 leakage-reduction unit": [("none", replace(b, lru=0.0)),
                                       ("10 % per round", replace(b, lru=0.1)),
                                       ("ideal", replace(b, lru=1.0))],
        "T1 transfer to the device host (x0.1)": [
            ("T1 34 ms (|3/2> escape 23 ms)", replace(b, t_exit_storage=0.0227))],
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    base = Island()
    out: dict[str, Any] = {"baseline": {"params": asdict(base), **lam(base)}, "variations": {}}
    print("baseline", out["baseline"]["Lambda_ratio"], out["baseline"]["round_time_us"],
          flush=True)
    for hyp, cases in variations(base).items():
        out["variations"][hyp] = []
        for label, isl in cases:
            r = lam(isl)
            out["variations"][hyp].append({"case": label, **r})
            print(f"{hyp} | {label}: Lambda {r['Lambda_ratio']:.2f} (p5 {r['p5']:.2e}, p7 "
                  f"{r['p7']:.2e}, round {r['round_time_us']:.0f} us)", flush=True)
    # joint scenarios
    cases = decisive_cases(base)
    out["joint"] = {"pessimistic (several hypotheses at their weak end)":
                    lam(cases["pessimistic joint"]),
                    "best plausible (all hypotheses at their strong end)":
                    lam(cases["best plausible joint"])}
    for k, v in out["joint"].items():
        print(k, v["Lambda_ratio"], flush=True)
    out["runtime_s"] = time.time() - t0
    (OUT / "candidate_c.json").write_text(json.dumps(out, indent=1, default=float))


def decisive_cases(base: Island) -> dict[str, Island]:
    """The cases that decide the verdict: the baseline, the LRU extremes and the two joint
    scenarios (H1, H2, H3, H4, H10 at their weak ends; H2, H3, H6, H7, H10 at their strong
    ends)."""
    return {
        "baseline (plausible, LRU 0.5)": base,
        "no LRU": replace(base, lru=0.0),
        "ideal LRU": replace(base, lru=1.0),
        "pessimistic joint": replace(base, t2dd=base.t2dd / 3, quasi_rms_hz=base.quasi_rms_hz * 3,
                                     t2n=0.017, swap=3.4e-3, p_meas=0.0063, lru=0.1),
        "best plausible joint": replace(base, t2n=1.0, swap=4.7e-4, tracking=3.0, n_classes=3,
                                        lru=1.0),
    }


def refine(path: Path = OUT / "candidate_c.json") -> None:
    from alphaqchip.phase2.metrics import ratio_ci

    out = {}
    for k, isl in decisive_cases(Island()).items():
        t0 = time.time()
        r = lam(isl, shots=(100_000, 64_000), seed=21)
        ci = ratio_ci(r["errors5"], 100_000, 5, r["errors7"], 64_000, 7)
        r["Lambda_ci95"] = [ci["lo"], ci["hi"]]
        out[k] = r
        print(f"{k} Lambda {r['Lambda_ratio']:.2f} [{ci['lo']:.2f}, {ci['hi']:.2f}] "
              f"p5 {r['p5']:.2e} p7 {r['p7']:.2e} ({time.time() - t0:.0f} s)", flush=True)
    d = json.loads(path.read_text())
    d["refined_100k_64k_shots"] = out
    path.write_text(json.dumps(d, indent=1, default=float))


if __name__ == "__main__":
    if "--refine" in sys.argv:
        args = sys.argv[sys.argv.index("--refine") + 1:]
        refine(Path(args[0])) if args else refine()
    else:
        main()
