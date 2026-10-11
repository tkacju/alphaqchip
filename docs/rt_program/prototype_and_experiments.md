# Prototype specification and experimental characterisation plan (deliverables 8 and 9)

No architecture qualifies as a build candidate at 300 K (`go_no_go.md`). What follows is
therefore **not** a logical-qubit chip. It is the smallest physical system that tests the
quantities the verdict rests on, so that the verdict can be falsified. Every predicted value is
from `results/rt_program/predictions.json` (`scripts/rt_predictions.py`).

## 1. Prototype: a falsification register (closest candidate, NV architecture A)

| item | specification | basis |
|---|---|---|
| material | single-crystal CVD diamond, natural ¹³C (1.1 %); NVs ≥ 5 µm deep (bulk T1, T2) | review test E2: 8 of 30 natural-abundance lattice samples (27 %) contain a 5-nucleus register whose CROTs all reach ≤ 1 % error at DD order ≤ 9 with 0.1 ns timing at 0.62 T. About 4 NVs must be characterised per usable register. |
| centre | one NV⁻ with ¹⁴N (readout nucleus) and 2–5 ¹³C, A_par 5–40 kHz, A_perp > 2 kHz, found by DD spectroscopy | `spin.nv_dd_gates.lattice_register` |
| example register (computed, seed 3) | five ¹³C at 0.77–1.02 nm; A_par = 26.5, −9.9, −31.4, 13.4, −7.1 kHz; A_perp = 64.6, 37.2, 29.3, 27.8, 22.7 kHz; CROTs at DD orders 5–9, 111–596 µs, target + crosstalk error 1.9e-3 to 8.4e-3 | point-dipole couplings; within 1 nm of the vacancy the contact term may matter (Gali 2008), a model uncertainty |
| optics | 532 nm laser (AOM, ≥ 50 dB extinction, ≤ 10 ns rise); FIB-milled solid-immersion lens; APD or SNSPD; collection ≥ 10 % | Dréau 2013 used 300 ns pulses and 4 µs π pulses |
| field | 0.62 T permanent magnet aligned to the NV axis within 0.1° | ¹⁴N QND readout field of Waldherr 2014 |
| microwave | 14–15 GHz, Rabi ≥ 25 MHz (DD with τ down to 38 ns at k = 1; ≥ 0.2 µs at k ≥ 3) | `nv_dd_gates`: k = 1 needs ~10 ps timing; 0.1 ns AWG timing forces k ≥ 5 on this register |
| RF | 0.1–10 MHz coil (¹⁴N, ¹³C at 6.64 MHz) | Rong 2015: ¹⁴N π ≈ 50 µs |
| control | AWG with ≤ 0.1 ns timing; FPGA for real-time photon counting and thresholds | — |
| temperature | Peltier stage, 250–330 K, ±0.1 K | T1 from 10.9 to 3.7 ms over the range (Cambria fit) |

**Fabrication.**
1. Select the diamond.
2. Map the NVs confocally.
3. Characterise the ¹³C registers at 0.62 T by DD spectroscopy.
4. FIB-mill a solid-immersion lens over the chosen NV.
5. Pattern a Ti/Au MW stripline by lithography.
6. Mount it on the temperature stage inside the magnet.

**Cost and time** (estimates, not quotes). In a lab with a room-temperature NV set-up: the 0.62 T
magnet, a 15 GHz MW chain and a fast AWG, about €40–80k and 3–6 months. A complete new set-up
costs about €0.3–0.5M.

## 2. Characterisation plan

| # | measurement | protocol | model prediction | uncertainty | falsifies the no-go if |
|---|---|---|---|---|---|
| M1 | electron populations after optical pumping | 3 µs green, 3 µs dark; selective π on 0↔−1 or 0↔+1, then fluorescence (population read-out by contrast, ensemble over repetitions) | p(+1) = p(−1) = 0.12–0.18 (rate model, 10–200/µs) | the rate model's singlet branching; literature polarisations of ~80–90 % imply p(+1) ≈ 0.05–0.10 | p(+1) ≤ 1e-3 (the initialisation-leakage mechanism would vanish) |
| M2 | data-¹³C coherence per (reset + dark DD block of length t) cycle | data in \|+⟩; n cycles of reset + CPMG block (t = 0.1, 0.5, 2 ms, with t varied ±10 % to avoid revivals at 3πAt = 2πm); Ramsey readout of the data via the electron | Z per cycle: 0.4 % / 2.1 % / 7.6 % from T1 alone; 5–8 % with p(+1) = 0.05; 16–17 % with p(+1) = 0.16 | Ω, γ: ±14 %, ±11 % (Cambria fit) | the loss per cycle at t = 0.5 ms is < 0.2 % (10× below the T1-only prediction) |
| M3 | data-¹³C dephasing per symmetrised ¹⁴N readout | data in \|+⟩; N = 100, 1000 or 10,000 repetitions; Ramsey readout | A = 10 kHz: 0.06 %, 0.6 % and 5.9 %; A = 30 kHz: 0.6 %, 5.3 % and 34 % (the model is a lower bound: Unden 2016 implies ≥ 2–10× more) | dwell-time variance; NV⁰ cycling not modelled | the loss is below the model's lower bound at N = 1000 |
| M4 | single-shot readout: fidelity against duration | ¹⁴N (and a strongly coupled ¹³C) at 0.62 T; histogram overlap against the number of repetitions | measured anchors: 96 % in 120 ms; 83 % in 20 ms (Dréau 2013, 0.16/0.53 T) | collection efficiency | ≥ 99 % in ≤ 2 ms (the bound set's what-if readout becomes real) |
| M5 | repeated weight-2 parity (Z⊗Z on two ¹³C) | two CROTs + echoed mapping + readout, R = 1–20 rounds; data X⊗X coherence against R | per round, A = 20 kHz: data Z 0.7 % (dark) + 0.8 % (readout) and syndrome flips 1.8 % if init is perfect and readout ideal; 14 % + 32 % and 25 % with measured readout and computed init | as M1–M4 | data error per round < 0.1 % with the measured readout |
| M6 | electron T1 at 250, 295 and 330 K | population relaxation | 10.9, 5.7 and 3.7 ms (Cambria fit) | ±14 % | T1(295 K) ≥ 180 ms (contradicts every published measurement) |

**Order and cost.** M1, M6 and M2 need only the electron and one ¹³C, so they are the cheapest
(weeks on an existing set-up). M3 and M4 need the 0.62 T readout. M5 needs everything.

**The cheapest decisive experiment is M2.** The mechanism that blocks NV architecture A even in
the bound set (T1 jumps into mS = +1 dephasing every data nucleus during the gates) shows up
directly as a per-cycle coherence loss of a spectator ¹³C. The model predicts it from measured
rates with no free parameter, and QuTiP confirms the prediction (`methods.md`, benchmark 2).
