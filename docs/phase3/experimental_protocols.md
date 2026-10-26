# Experimental protocols before funding (Phase III, Part C)

Date: 2026-10-12.

**Data:** `docs/phase3/data/e1_protocol.json`, `pair_memory.json`, `pair_qec.json`.

Predictions are fixed here before any measurement (pre-registration). Costs are planning
estimates assuming partner-lab access, not quotes.

## 1. E1: a protected 13C pair vs a single 13C under repeated NV readout (300 K)

### Register and screening

- **One NV** in electronic-grade, natural-abundance diamond (15N implanted, or native 14N).
- **The target:** two 13C in one C3v orbit (exactly matched hyperfine by symmetry) with
  \|A_zz\| 5-10 kHz and A_perp 5-12 kHz. The model sites are orbit 1478 (A_zz 6.03 kHz, A_perp
  10.86 kHz, r 0.95 nm) and orbit 1419 (7.18 / 5.03 kHz).
- **The matched single reference** is one member of the same pair, with the other member
  polarised. That gives the same hyperfine, field and readout.
- **Screening yield [N]:** 10 % of NVs at 1.1 % 13C (22 % for a 4-15 kHz window). With 3 % 13C
  this rises to 83 %. DD spectroscopy identifies orbit partners by identical (A_zz, A_perp)
  and the 120-degree azimuth relation.

### Sequence (B = 0.50 T along the NV axis, alignment ≤ 0.5 degree)

1. **Prepare.** Polarise both 13C (electron-mediated), then a global RF pi/2. Measure the pair
   parity (CNOT-based) and keep odd parity: \|+_L> = (\|01> + \|10>)/sqrt2, heralded at 50 %.
   For the single reference, prepare \|+> on member a.
2. **Load:** M readout blocks, each of 200 repetitions of [1 us MW pi (both branches, half the
   shots each), 1 us 532 nm at ~0.7 of saturation, 0.5 us dark]. M = 1, 2, 5, 10, 20, 50, 100.
3. **Read:**
   - the pair: logical coherence from the X_L parity, with the phase scanned to remove the
     deterministic frame;
   - the leakage, from the Z_a Z_b parity check;
   - the single: Ramsey coherence.
4. **Statistics.** Averaged readout is enough; single-shot is not needed. About 4 x 10^6 shots
   per point give ±0.01 in coherence (~0.03 photons per shot, 30 % contrast): about 1 h per
   point, roughly 2-3 days in total.

### Pre-registered predictions (k = 5e7 /s; uncertainty from the budget below)

| site | single error per block | pair error per block | ratio pair/single | 68 % range of the ratio | M at which the single has half-decayed |
|---|---|---|---|---|---|
| 1478 (6.0 / 10.9 kHz) | 0.156 | 1.23e-3 | 0.0079 | 0.0030-0.021 | ~5 |
| 1419 (7.2 / 5.0 kHz) | 0.209 | 8.9e-4 | 0.0043 | 0.0016-0.011 | ~5 |

The pair's error per block is ≥ 99 % leakage out of the code space, so the leakage readout of
step 3 measures it directly.

**Uncertainty budget** (factor on the pair error per block, one parameter at a time, site
1478):

| parameter | range | effect |
|---|---|---|
| NV0 hyperfine scale chi_0 | 0 / 1.5 | x0.43 / x1.70 |
| NV0 spin-flip rate | 1e7 / 1e10 s^-1 | x1.00 / x0.44 |
| field tilt | 0.5 / 1 degree | x1.27 / x1.97 |
| hyperfine scale (point dipole) | x0.8 / x1.2 | x0.64 / x1.44 |
| excited-state hyperfine chi_es | 0 / 1.5 | x0.90 / x1.09 |
| excitation k | 2.5e7 / 1e8 | x0.97 / x0.92 |
| T1 | 4.8 / 6.0 ms | no effect |

The NV0 sector is unmeasured and is the largest uncertainty. **E1 therefore also measures the
NV0 hyperfine coupling of distant 13C**: a scientific by-product.

### Three thresholds, kept distinct

| threshold | criterion | prediction | what passing means |
|---|---|---|---|
| T1-demo: protected-memory demonstration | pair error per block ≤ 0.1 x single, at 3 sigma | ratio 0.004-0.008 (68 %: 0.0016-0.021) | the protected subspace works under room-temperature optical cycling; the model's leakage channel is confirmed |
| T2-PF: phase-flip break-even (3 pairs) | per-block leakage ≤ 3.1e-4 at 0.5 T, **and** T ≤ ~77-100 K (gate T1), **and** 100x collection [W] | the model predicts 1.2e-3 at 0.5 T; ~3e-4 at 1 T (1/B^2) | not reachable at 300 K at any suppression; at 77 K it needs 1 T or 4x lower leakage |
| T3-513: [[5,1,3]] break-even | a Z_L-capable coupling with protection | none exists; the controlled-Z_L exposure alone exceeds the unencoded memory (`pair_qec.json`) | E1 cannot reach it; a new control mechanism would be required |

**Falsification:**
- a measured ratio > 0.1 (or a pair error per block > 0.01) refutes the model's protection, or
  shows an unmodelled channel;
- a ratio < 0.0016 would mean a weaker NV0 coupling than assumed.

**Cost:** about EUR 10-30k and 4-8 weeks on an existing room-temperature NV setup with RF and
0.5 T (partner lab).

## 2. SiC PL6: optical back-action characterised on its own

**The Ren 2026 Supplemental Material** (A_perp of n1 / n2, this centre's T1 and T2, gate
details) could not be retrieved. arXiv v1 references Notes 1-7 but does not include them, and
the APS supplemental page returns HTTP 401. Nothing was bypassed. A_perp and T1 are propagated
as unknowns.

**Model** (`e1_protocol.json`, "pl6"). The stored n1-n2 Bell state (A_zz 9.6 / 12.5 MHz) at
33 mT, under one or ten readout-like cycles. PL6's optical cycle is parameterised
independently of the NV:
- excited state 15 ns;
- ISC 0.1 / 0.5;
- metastable lifetime 10 / 100 / 500 ns;
- A_perp 0 / 0.5 / 2 MHz.

**Prediction [N]:**
- Bell coherence after one cycle: 0.03-0.30, for every combination in the bracket;
- after ten cycles: ≤ 0.014;
- the leakage share grows with A_perp (0.04 after one cycle at 2 MHz).

**Corrected statement.** Without any NV transfer, a strongly coupled PL6 register with
dA = 2.9 MHz cannot hold data through optical readout. This replaces the Phase II F1 filter's
NV-proxy argument with a bracketed PL6-specific one.

**Experiment S2:** apply k = 1, 2, 5 readout-like laser pulses to the stored Bell state and
measure its coherence. The predicted coherence after one pulse is ≤ 0.3. A coherence > 0.5
after one pulse would refute the model (it would imply that PL6 dwells in the magnetic levels
for ≪ 10 ns), and a protected-pair search on the 200-centre survey would then be worthwhile.
Cost: days on the existing setup.

## 3. The 5 K island: M1, M4a and the LRU design study

**The LRU design study** has been done in silico (`nc60_leakage_repair.md`). It gives a
physically specified operation and its performance. It narrows H10 to physical parameters that
only a single-molecule experiment can test:
- J at 4 nm;
- spectral resolution;
- NV quasi-static noise ≤ 50 kHz.

**Expected information gain per euro.** The priors are subjective (labelled), and the
downstream program avoided by a "stop" is about EUR 300k (M4b plus the first device):

| experiment | cost (planning) | duration | resolves | prior P(fail) [A] | expected avoided spend | per EUR |
|---|---|---|---|---|---|---|
| **M4a**: ensemble ENDOR, 15N/14N T2n at 5 K, storage in \|3/2> vs \|1/2> (predicted ratio 2.33) | EUR 10-20k | 1-3 months | H2 (T2n ≥ 17 ms; ≥ 0.1 s for margin) and the slow-jump model | 0.4 | EUR 120k | **~8** |
| **E1** (NV pair, 300 K) | EUR 10-30k | 1-2 months | the protected-memory model and the NV0 coupling; gates the ≤ 100 K NV-pair register | 0.2 | EUR 60k | ~3 |
| **M1 + a 5 K point**: bath and byproducts, deuterated derivative | EUR 30-60k (+ 40-60k synthesis) | 2-9 months | H1 (5 K 2H bath ≤ 3x CCE) | 0.4 | EUR 120k | ~2-3 |
| **LRU single-molecule test** (inside M4b) | part of M4b (EUR 100k+) | 12 months | J, spectral resolution, the flag-NV noise | 0.3 | — | low (only after M4a and M1) |

**Ranking:**
1. M4a has the greatest expected information gain per euro.
2. E1 is the cheapest decisive room-temperature-track experiment.
3. M1 follows.

The LRU question is now a single-molecule question, not a desk question.
