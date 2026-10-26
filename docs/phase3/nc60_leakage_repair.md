# N@C60 leakage detection and repair (Phase III, Part B)

> **Status note (Experimental Gate 0, 2026-10-13).** The "Lambda 3->5" column (3.8-5.4) is a decoder artefact. Corrected for the 25 nm, every-round scenario: 2.01 [1.89, 2.13] (`docs/experimental_gate0/decoder_correction.md`; claim P3-D3-LAMBDA35). Lambda 5->7 and 7->9 are unchanged. The island verdict here is superseded by Phase IV (Lambda 1.3-1.7; claim P4-ISLAND-LAMBDA). The original text below is kept.

Date: 2026-10-12.

**Code:**
- `alphaqchip.phase3.nc60_lru` (the operation, exact dynamics);
- `alphaqchip.phase2.leakage` (leakage-aware sampler, plus a per-round leak-in term,
  default 0);
- `scripts/phase3_nc60_lru.py`, `scripts/phase3_island_lru.py`.

**Data:** `docs/phase3/data/nc60_lru.json`, `island_lru.json`.

## 1. B1: the Phase II numbers, reproduced and classified

| number | origin | classification | reproduction |
|---|---|---|---|
| Lambda 0.92 [0.91, 0.93] (no leakage removal) | leakage-aware Stim with Pauli channels, refined 100k / 64k shots | a **simulated logical-error ratio** under the Phase II island model (H1-H9 at plausible values) | identical: errors 47,204 / 31,659 (`island_lru.json`) |
| Lambda 2.08 [1.95, 2.22] pooled (2.19 at seed 21) | the same, with a 50 % per-round LRU | a simulated ratio, **conditional on a free LRU parameter (H10)**: not a physical result | the seed-21 pair is identical (`island_lru.json`) |
| Lambda 1.73 [1.60, 1.86] | the quasi-static gate term scaled by 2.5 from 5-molecule, 3-round trajectories | an **approximation**. A small-system scalar is not a validated large-system noise model; it is kept only as a pessimistic bracket | n/a |

## 2. B2: a physically specified operation, the dipolar-flag conditional satellite repair

**Hamiltonian** (secular; rotating frames per species):
- **Target T:** S = 3/2 with D' = 17.17 MHz along the field, and its 15N (A = 22.25 MHz, m_I
  known).
- **Flag F:** the NV (S = 1; the qubit line 0 <-> -1) or the neighbouring ancilla molecule
  (S = 3/2; the central line).
- **One same-class spectator S** (S = 3/2), parked in \|+3/2> or active.
- **Couplings:**
  - J_TF S_z^T S_z^F, with J = 52.04 MHz nm^3 / r^3 (813 kHz at 4 nm);
  - the same-class T-S coupling with its flip-flop, J[S_z S_z - (S+ S- + S- S+)/4];
  - S_z S_z between S and F.

**Pulse sequence:**
1. F is in its reference state.
2. Two Gaussian pi pulses on F at its lines for m_T = +3/2 and -3/2 (each 2/J long). The lines
   are J apart because F's transition shifts by J m_T.
3. Two Gaussian pi pulses on T's satellite transitions (+3/2 <-> +1/2 and -3/2 <-> -1/2) at
   their frequencies with F flipped (each 2/J; the drive at ±2D' ≈ 34 MHz is time-resolved).
4. F is read (the flag, 206 us majority readout) and reset.

**The response to a leakage event:** T ends in a random computational state and F is flagged.
That is an erasure at a known location if the flag is read.

**Noise:** quasi-static detuning of F (NV 20-80 kHz; molecule 12.6 kHz) and of T and S
(12.6 kHz), by 3x3-point Gauss-Hermite.

**Results** (pulse length 2/J):

| quantity | NV flag, reference 0 | NV flag, reference -1 | molecule flag |
|---|---|---|---|
| detection probability (incl. 0.49 % flag readout error) | 0.972 | 0.972 | 0.994 |
| false positive | 5.1e-3 | 5.1e-3 | 4.9e-3 |
| false negative | 2.8e-2 | 2.8e-2 | 6.4e-3 |
| repair success | 0.975 | 0.972-0.975 | 0.997 |
| induced leakage, isolated | 1.8e-4 | 1.8e-4 (50 nm row) | 3.0e-5 |
| induced leakage, parked same-class spectator at 25 / 35 / 50 nm | 8.9e-3 / 1.35e-3 / 3.2e-4 | 1.84e-4 / 1.81e-4 / 1.80e-4 | 8.0e-5 / 3.6e-5 / 3.1e-5 |
| qubit infidelity (1 - F, deterministic phases calibrated out), isolated | 1.8e-4 | 1.8e-4 (50 nm row) | 3.0e-5 |
| qubit infidelity, active same-class neighbour at 25 nm | 1.9e-2 | 2.0e-4 | 1.1e-4 |
| spectator disturbance, parked, at 25 / 35 / 50 nm | 1.8e-2 / 2.4e-3 / 2.8e-4 | 3.3e-5 / 4.4e-6 / 5e-7 | 2.4e-4 / 3.1e-5 / 3.7e-6 |
| coherent time (flag + repair pulses + reset) | 14.8 us | 14.8 us | 14.8 us |
| with the flag readout | +206 us | +206 us | +206 us |

`repair_induced_error` in the JSON is the sum of induced leakage and qubit infidelity: at most
3.8e-4 with the NV flag referenced in -1 and 2.3e-4 with the molecule flag.

**Noise sensitivity (NV flag, reference 0, no spectator):**

| pulse length | detection at 20 / 50 / 80 kHz NV noise | induced leakage at 20 / 50 / 80 kHz |
|---|---|---|
| 1.5/J | 0.993 / 0.982 / 0.962 | 2.4e-2 / 2.6e-2 / 3.0e-2 (not selective enough) |
| **2/J (chosen)** | **0.991 / 0.972 / 0.939** | **4.3e-5 / 1.8e-4 / 5.5e-4** |
| 3/J | 0.987 / 0.945 / 0.880 | 1.6e-5 / 2.2e-5 / 7.8e-6 |

The Gaussian pulses cannot be both selective and robust to detuning at the bandwidth the J
spacing allows. Composite or adiabatic pulses are the obvious next step (not modelled).

**A design improvement found by the simulation.** With the NV flag in mS = 0, T has no
dipolar shift, and its resonant flip-flop with a parked same-class neighbour leaks it (8.9e-3
at 25 nm). Referencing the NV flag in mS = -1 shifts T by J_TF (813 kHz) and suppresses this
to the isolated level, 1.8e-4. The molecule flag (m_F = +1/2) shifts T by J/2 and shields it the
same way (8.0e-5 at 25 nm, against 3.0e-5 isolated). Consequence: the repair needs no exclusion
radius beyond the gate schedule's 25 nm.

**What makes it physically specified:**
- **Interaction types already demonstrated:**
  - NV-DEER coupling to a single N@C60 at 4.7 K (Pinto 2020 [M]);
  - selective satellite pulses on S = 3/2 ensembles (EPR [M]);
  - single-NV resonant readout at low temperature (Robledo 2011 [M]).
- **Not demonstrated** [H]: J ≈ 0.8 MHz at a controlled 4 nm; single-molecule spectral
  resolution of the four NV lines; NV quasi-static noise ≤ 50 kHz next to the molecules;
  molecule-molecule flags.

## 3. B3: the island with the explicit operation

**Model:**
- The Phase II island (H1-H9 at plausible values, leakage-aware sampling, pymatching) with the
  free p_LRU replaced by the improved-design operation: NV flag referenced in -1 for ancillas;
  molecule flag for data.
- **Per application** (`operating_point` in the JSON; the average of the two flags):
  - repair 0.986;
  - induced leakage 2.4e-4: 1.05e-4 isolated plus 1.32e-4 from a parked neighbour at 25 nm,
    a conservative double count;
  - depolarising error 2.4e-4: qubit infidelity 1.05e-4 plus neighbour disturbance 1.35e-4.
- **Time.** Every molecule receives the operation once per k rounds, multiplexed into the
  25 nm schedule's 14.6 sub-layers. That is 290 us per pass (14.8 us coherent + 5 us reset per
  sub-layer), which lengthens the round and every storage error with it.
- **Decoding:** without flags (conservative). An erasure-aware decoder would only improve the
  result.
- **Distances:** d = 3, 5, 7, 9 with rounds = d; shots 120k / 80k / 48k / 24k.

### 3.1 Results (`island_lru.json`)

| scenario | round (us) | Lambda 3→5 | Lambda 5→7 | Lambda 7→9 | eps_L(9) per round | matched one-15N memory per round |
|---|---|---|---|---|---|---|
| no leakage removal | 323 | 0.96 [0.95, 0.97] | **0.92 [0.91, 0.93]** | 0.48 [0.47, 0.48] | (saturating) | 2.3e-3 |
| explicit repair, every round | 613 | 5.05 | **1.90 [1.74, 2.06]** | **2.00 [1.74, 2.30]** | 1.16e-3 | 4.4e-3 |
| explicit repair, every 2 rounds | 468 | 5.41 | **1.96 [1.79, 2.15]** | 1.81 [1.56, 2.10] | 1.09e-3 | 3.4e-3 |
| explicit repair, every 4 rounds | 396 | 5.06 | 1.98 [1.81, 2.16] | 1.54 [1.35, 1.77] | 1.31e-3 | 2.8e-3 |
| (Phase II, hypothetical 50 % LRU) | 323 | — | 2.19 [2.00, 2.41] | — | — | 2.3e-3 |

The matched memory is t_round x (1 / (2 T2n) + 1 / (2 t_exit)) with T2n = 0.1 s and t_exit =
0.227 s (H2). The repair holds the stationary leaked fraction per molecule at 5.3e-4 / 8.2e-4 /
1.4e-3 (every 1 / 2 / 4 rounds), against 0.17 without removal.

**Larger exclusion radii during the repair.** Fewer neighbours mean smaller induced errors, but
more sub-layers are needed: 28.7 at 35 nm and 58.6 at 50 nm, i.e. 569 and 1161 us per pass.

| R_LRU, repair every | round (us) | Lambda 3→5 | Lambda 5→7 | Lambda 7→9 | eps_L(9) per round | matched one-15N memory per round |
|---|---|---|---|---|---|---|
| 35 nm, 1 round | 892 | 4.66 | 1.91 [1.77, 2.06] | 1.62 [1.43, 1.82] | 1.77e-3 | 6.4e-3 |
| 35 nm, 2 rounds | 608 | 5.10 | 2.00 [1.83, 2.18] | 1.70 [1.48, 1.95] | 1.30e-3 | 4.4e-3 |
| 35 nm, 4 rounds | 465 | 4.79 | 1.76 [1.62, 1.91] | 1.70 [1.49, 1.94] | 1.43e-3 | 3.4e-3 |
| 50 nm, 1 round | 1485 | 3.77 | 1.63 [1.54, 1.73] | 1.54 [1.41, 1.67] | 3.38e-3 | 1.1e-2 |
| 50 nm, 2 rounds | 904 | 4.33 | 1.84 [1.72, 1.98] | 1.92 [1.71, 2.16] | 1.71e-3 | 6.5e-3 |
| 50 nm, 4 rounds | 613 | 4.93 | 1.72 [1.59, 1.86] | 1.67 [1.48, 1.88] | 1.68e-3 | 4.4e-3 |

They lengthen the round without raising Lambda:
- **The script's `best_scenario`** (the largest Lambda 5→7 point estimate) is 35 nm every 2
  rounds, 2.00 [1.83, 2.18].
- **It is statistically indistinguishable from the 25 nm rows,** and its eps_L(9) is higher
  (1.30e-3 against 1.09e-3) because its round is longer.
- **So with the shielded flag the 25 nm schedule is the operating point.**

**Reading:**
1. **The architecture does not fail on leakage.** With a physically specified repair, Lambda
   ≈ 1.9-2.0 from d = 5 to 9, against 0.92 → 0.48 without removal. The repair helps far more
   than it hurts: the errors it induces (about 4.8e-4 per application, half leakage, half
   depolarising) cost much less than the leakage it removes.
2. **The cost is time.** Rounds grow from 323 us to 396-613 us. Applying the repair every 1-2
   rounds keeps Lambda flat to d = 9. Every 4 rounds lets leakage accumulate (Lambda 7→9 =
   1.54).
3. **eps_L(9) ≈ 1.1e-3 per round lies below the matched single-15N memory** over the same
   (longer) round (2.8-4.4e-3). That is model-internal break-even only: the matched memory uses
   H2 (T2n = 0.1 s).
4. **Status: CONDITIONAL.** The result holds under:
   - H1-H9;
   - the LRU's physical assumptions (J ≈ 0.8 MHz at 4 nm, single-molecule spectral
     resolution, NV quasi-static noise ≤ 50 kHz, molecule-molecule flags);
   - the Pauli-twirl approximation for coherent errors. The 5-molecule trajectory bracket
     (x2.5 on the quasi-static term) lowered the Phase II Lambda from 2.19 to 1.73. A similar
     reduction is expected here; it is not validated for large d.

**Domain of validity of the large-d approximation:**
- The leakage-aware Stim sampler is exact for the Pauli, leakage and seepage channels it
  contains.
- Coherent quasi-static errors are twirled per gate. Literature results (Bravyi et al., npj QI
  2018; Iverson and Preskill 2020) support the decoherence of coherent errors by repeated
  syndrome measurement at large d. The 5-molecule trajectories show the within-round coherent
  addition (1.9-2.5x), which the twirl misses.
- The B3 Lambda values are therefore upper bounds within this model.
