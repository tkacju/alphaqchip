# Go/no-go: an error-corrected logical qubit at ~300 K (deliverable 11)

Gate: `configs/verification/gate_v1.yaml`, committed in 2969254 before any platform was scored.
Results: `results/rt_program/{nv_slice,platform_slices,pareto,reviews,validation}.json`.

## Verdict: NO-GO

No architecture qualifies as a build candidate at 300 K. Per the decision rule, here is the
closest candidate, the exact blocking quantity, its required value, and the least expensive
experiment that tests it.

| | |
|---|---|
| **Closest candidate** | NV⁻ architecture A: one NV electron as syndrome ancilla, ¹⁴N readout nucleus, five weakly coupled ¹³C running the [[5,1,3]] code. It is the only platform where every indispensable operation (register, entangling gate, single-shot nuclear readout, reset) has a demonstrated mechanism at 300 K. |
| **Blocking quantity** | The electron's spin-lattice relaxation during the electron-mediated gates. A T1 jump into mS = +1 (rate (Ω+γ)/2, with Ω = 1/(3T1) and γ ≈ 2Ω measured) is invisible to pulses on the 0↔−1 qubit. It then dephases every data nucleus at once, at 3πA·s: one correlated burst. Initialisation leakage into mS = +1 after optical pumping (computed p(+1) = 0.12–0.18) is the same mechanism. |
| **Required value** | Break-even with every other unknown perfect needs T1 ≥ ~180 ms (30× the measured 6 ms), equivalently a per-gate-cycle burst probability ≲ 0.1 %, and p(+1) ≤ ~1e-3. The measured relaxation (Cambria 2023 fit) reaches 180 ms only at T ≈ 137 K. |
| **Cheapest experiment** | M2 (`prototype_and_experiments.md`): coherence of one spectator ¹³C per cycle of (optical reset + dark DD block of 0.1–2 ms) on an existing single-NV set-up. Prediction: 0.4 %, 2.1 % and 7.6 % loss per cycle from T1 alone; 16–17 % with the computed p(+1). Weeks of work, no new hardware. M1 (p(+1) after pumping) and M6 (T1 at 250–330 K) come almost free with it. |

## Claim by claim (gate v1)

| criterion | NV architecture A | SiC PL6 | N@C₆₀ (+ derivatives) |
|---|---|---|---|
| C1: encoded state can be initialised | **conditional**: bound ε_prep = 0.085 < 0.10; realistic fails (ε ≈ 0.5) | **insufficient evidence**: no room-temperature register | **insufficient evidence**: no single-molecule initialisation route for ¹⁵N/electron at 300 K |
| C2: repeated stabilizer measurement | **conditional**: bound 4.7 % per round < 5 %; realistic saturated after one 486 ms round | **insufficient evidence**: no room-temperature single-shot readout | **insufficient evidence**: no single-molecule readout at 300 K |
| C3: decoding and feedback | **pass**: µs decoders, ms rounds, Pauli-frame updates | pass (ms rounds) | **fail** at the default 10 µs software latency vs the 0.77 µs round (would need a demonstrated hardware decoder) |
| C4: break-even against the best physical memory | **fail**: bound 4.7 % per 8 ms round vs 0.31 % for the best demonstrated room-temperature memory (Maurer 2012 ¹³C, weakest 1σ version) | conditional, but only against the electron's own 23 µs Hahn memory: uninformative | **fail**: 6.8 % per round vs 0.48 % (electron T2 = 80 µs, transferred from solution) |
| C5: logical error falls with distance | **fail**: surface d = 3 → 5 on one register, 24 % → 50 % per round (bound) | **fail** (bound): 0.34 % → 1.2 % | conditional (bound): 6.8 % → 6.5 % → 6.2 % for d = 3, 5, 7, essentially at threshold |
| device screens | NV-specific screens computed: crowding needs DD orders 5–9 at 0.1 ns timing | — | **fail** 3–4 of 4 (R1–R4) |

**Claims, kept separate as the specification requires:**

| claim | NV architecture A | PL6 | N@C₆₀ |
|---|---|---|---|
| threshold crossing (pseudo-threshold) | bound only: 4.7 % per round, below the 9.1 % per-round error of its own data qubits | — | — |
| below-threshold scaling | no | no | no (Λ ≈ 1.03–1.07) |
| break-even | no | — | no |
| fault-tolerant computation | not assessed, never claimed | not assessed, never claimed | not assessed, never claimed |

## What each status rests on

| quantity | status | where it enters |
|---|---|---|
| NV T1 = 6 ms at 300 K | measured (Jarmola 2012); Cambria fit 5.7 ms | rate into mS = +1 during gates |
| γ/Ω = 2 | measured (Cambria 2023) | rate into mS = +1 from mS = −1 |
| readout 96 % in 120 ms | measured (Dréau 2013) | realistic set |
| readout 95.8 % / 99.6 % at 0.62 T | measured, duration unknown (Waldherr 2014) | what-if grid (Pareto) |
| best room-temperature memory: F = 0.87 at 1 s | measured (Maurer 2012) | C4 baseline (weakest version F = 0.82 used) |
| p(+1) after pumping | computed (rate model, Robledo 2011 rates) | realistic set; 0 in the bound |
| readout back-action | computed; a lower bound against Unden 2016 | all sets |
| gate times and crosstalk | computed (exact DD propagators, point-dipole couplings) | realistic register; ideal in the bound |
| PL6 readout, register, photophysics | unknown | bound only |
| N@C₆₀ single-molecule readout | unknown | — |
| N@C₆₀–C₉H₈O: D = 17.17 MHz, T1 174–273 µs, Hahn T2 7.63 µs, CPMG 38.2 µs | measured (full-text preprint, 2026-10-12; ensemble powder) | `c9h8o_update.md`: level structure fail → requirement (aligned only); strict bound 1.43 → 0.61 |
| cocrystal and buckycatcher derivatives | abstract only, not usable | — |

## What would change the verdict

- **NV architecture A at room temperature:**
  - a per-cycle spectator loss ≪ the T1 prediction (M2);
  - p(+1) ≤ 1e-3 after pumping (M1);
  - a nuclear single-shot readout ≥ 99 % in ≤ 2 ms (M4).

  Even all three together leave the bound set short of break-even unless T1 ≥ ~180 ms.
- **N@C₆₀ derivatives** (the C₉H₈O full text is now in; see `c9h8o_update.md`):
  - a Hahn T2 ≥ ~15–20 µs in the device host (measured 7.63 µs);
  - orientation control within ~30° of B₀ (13 % of a powder qualifies);
  - a single-molecule spin readout at 300 K;
  - a 2D frequency plan that passes the screen.
- **PL6:** a room-temperature single-shot readout and a nuclear register with measured
  back-action.
- **Fallback (labelled, not the 300 K target):** NV architecture A at ≤ ~137 K (liquid-nitrogen
  range), where T1 ≥ 180 ms. It still needs M1/M4-type evidence at that temperature.
