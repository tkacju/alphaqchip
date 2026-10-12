# Falsification report and independent design reviews (deliverable 10, Phase 9)

**Design under review:** the closest candidate, NV⁻ architecture A with the [[5,1,3]] code. The
reference point is its best bound design: A = 20 kHz, ideal selective gates, perfect
initialisation, error-free 300-repetition readout, 295 K. It gives ε_round = 0.048 per 8.2 ms
round against B2 = 0.0032.

Each review tries to invalidate a modelling choice and asks for a discriminating rerun.
Results: `results/rt_program/reviews.json` (`scripts/rt_reviews.py`, seed 20261011, 1M training
and 200k test shots per point).

## Physics review

| challenge | discriminating test | result | resolution |
|---|---|---|---|
| The readout back-action may be underestimated: the model reproduces at most half of Unden 2016's measured loss. | P1: dwell-time variance × 10.7 (matches Unden at 50/µs) | ε_round 0.123 (5 kHz), 0.086 (10 kHz), 0.223 (20 kHz) | **Agreed, conservative direction.** NV gets worse and C2 fails even in the bound set. The scored results keep the uncalibrated model, so they are optimistic. |
| The mS = +1 mechanism could be removed by a spin-1 decoupling that refocuses all three levels. | P2: no dephasing from +1 sojourns (what-if) | 0.0109 with perfect init; 0.112 with computed init | **Disagreement recorded.** It is the largest single lever (4.4×), but still 3.4× above B2. With the computed init, +1 events still scramble the syndrome. No such sequence combined with conditional gates is demonstrated: open research. |
| T2 under DD set to 2 T1 (the bound) is optimistic at 300 K. | P3: T2_DD = 0.65 ms (measured natural-abundance Hahn) | 0.082 | Agreed; the bound stands as an optimistic limit. |
| The first-resonance CROT time π/(4A⊥) is reached only at low field; at 0.62 T exact propagators give up to 1.28/A⊥. | P4: gates 1.28/A⊥ | 0.065 | Agreed; another optimistic element of the bound. |
| Point-dipole couplings within 1 nm of the vacancy neglect contact terms (Gali 2008). | none run (no ab initio tensors for those sites) | — | **Unresolved.** It affects which register is selected, not the T1 or initialisation mechanisms. |
| Ideal instantaneous pulses and a secular electron. | none run | — | Unresolved; finite pulses add errors (the bound is optimistic). |

## QEC review

| challenge | discriminating test | result | resolution |
|---|---|---|---|
| The learned lookup decoder may be under-trained (1 % unseen patterns at 3 rounds). | Q1: 4× training data (unseen 0.2 %) | 0.0463 vs 0.0482 | **Agreed, small.** About 4 % of the estimate is decoder error; it does not change any status (C2 stays conditional at < 0.05, C4 fails by 14×). |
| Three rounds may be too few for the per-round fit. | Q2: five rounds | 0.052 | **Inconclusive.** 9 % unseen patterns at 24 record bits bias it upward. A five-round estimate needs a matching or tensor-network decoder for the non-CSS code. |
| Break-even against an illuminated memory (Maurer) is unfair because the data cannot be illuminated during gates. | definition check | B1 (¹³C idle in the dark, measured 8.2 ms T2*) gives 0.31 per 8 ms round, which the bound beats by 6.6×. | **Disagreement recorded.** Gate v1 fixed "best demonstrated memory of the same platform and temperature" before scoring. The code beats the dark memory, not the best one; that is reported as a pseudo-threshold crossing, never as break-even. |
| Correlated bursts are decoded with an independent-marginal model (matching). | inspection | all [[5,1,3]] numbers use an ML decoder learned from the correlated samples. Only the surface codes use matching. | Partly agreed: surface-code numbers are upper bounds on a correlation-aware decoder's error. d = 5 at 50 % per round would not drop below d = 3 at 24 %. |
| Pauli twirling hides coherent errors. | state-vector trajectories (validation benchmark 3) | coherent equals twirled within statistics at perfect init; 4 % worse with init leakage | Agreed, small. Conservative direction. |

## Experimental review

| challenge | discriminating test | result | resolution |
|---|---|---|---|
| Under green light the NV spends ~25 % of its time as NV⁰ (measured NV⁻ fraction 0.753), so a stabilizer can start with the wrong charge state. | E1: a NV⁰ start counted like an mS = +1 start, p = 0.247 | saturated (0.5) | **Agreed.** Charge-state heralding (Hopper 2020-type real-time init) is required, and costs time. It is not in the scored model, so the model is optimistic. |
| Natural-abundance registers good enough for the bound do not come for free. | E2: 30 lattice samples, all CROTs ≤ 1 % at DD order ≤ 9, 0.1 ns, 0.62 T | 8/30 = 27 % yield | Agreed; reported in the prototype specification. |
| Dréau's faster 20 ms readout (83 %) might beat the 120 ms one. | E3: 3000 repetitions, 17 % error | 0.226 per 48 ms round vs B2 0.031 | Fails C2 and C4. |
| AWG timing: 0.1 ns forces DD orders 5–9 (0.1–0.6 ms gates); order 1 needs ~10 ps. | computed in the register design | — | Agreed. The bound's order-1 gates assume timing that is not standard. |
| MW heating at 14.5 GHz with ≥ 25 MHz Rabi, and laser heating (Maurer 2012 names it as the limit). | none run | — | Unresolved; it affects drift, so frequency tracking is needed. |

## Claims and how to falsify them

| # | claim | status | falsifying observation |
|---|---|---|---|
| 1 | T1 jumps into mS = +1 during electron-mediated gates dephase all data at ~(Ω+γ)/2 per unit time | computed; QuTiP-validated; consistent with Maurer 2012 (dark T2* 8.2 ms vs 9.0 ms) | M2: per-cycle spectator loss at t = 0.5 ms below 0.2 % (prediction 2.1 %) |
| 2 | optical pumping leaves p(+1) ≈ 0.12–0.18 | computed (rate model); literature polarisations suggest 0.05–0.10 | M1: p(+1) ≤ 1e-3 |
| 3 | readout back-action ≥ the model (a lower bound) | computed; Unden 2016 shows more | M3: per-readout loss below the model at N = 1000 |
| 4 | room-temperature nuclear single-shot readout takes 20–120 ms for 83–96 % | measured (Dréau 2013) | M4: ≥ 99 % in ≤ 2 ms |
| 5 | NV architecture A cannot reach break-even at 300 K even in the bound set; it needs T1 ≥ ~180 ms | computed | a measured repeated-stabilizer memory beating the best physical memory at 300 K |
| 6 | the logical error grows with distance on one register | computed (bound: 0.24 → 0.50) | — (the architecture cannot host larger codes) |
| 7 | PL6 and N@C₆₀ are insufficient evidence for C1/C2 | evidence base (the C₉H₈O full text confirms: ensemble inductive EPR, thermal initialisation) | a demonstrated room-temperature single-shot readout (or a single-molecule readout) |
| 8 | N@C₆₀–C₉H₈O's measured Hahn T2 (7.63 µs) puts the best N@C₆₀ design below threshold (bound 0.61); ≥ ~15–20 µs is needed | computed from preprint data | a Hahn T2 ≥ 20 µs of the derivative in a solid host at room temperature |

**A successful simulation is not proof of a functioning chip, and a failed simulation is not
proof that no chip can work.** Claims 1–4 are the testable physics. Claim 5 follows from them
with the measured T1.
