# Independent QEC cross-validation (Phase IV, Task 5)

Date: 2026-10-13.

**Code:**
- `alphaqchip.phase4.frames` (an independent Pauli-frame simulator and decoder graph);
- `alphaqchip.phase4.coherent_rep` (exact state-vector repetition codes);
- `alphaqchip.phase4.nv_register` (exact density-matrix NV register round).

**Script:** `scripts/phase4_independent_qec.py`.

**Data:** `docs/phase4/data/independent_qec.json`; the coherent bound is in
`island_repair_G7.json`.

**What "independent" means here.** The second implementation shares no simulation or decoder
code with the Stim pipeline:
- its own code layout, CNOT schedule and Pauli-frame propagation;
- its own decoder graph, built by injecting every single fault into its own simulator.

It shares only the physical channel inputs, so both answer the same physics question.
Reproducing identical code is not counted as validation.

**Tags:** [V] measured, [D] derived, [N] numerical (this phase), [A] assumption, [—] missing.

## 1. The surface-code island: two implementations, common assumptions

### 1.1 No leakage (the base island noise)

| d | frames (independent) | Stim pipeline | agreement |
|---|---|---|---|
| 3 | 6.16e-3 | **1.79e-2** | no: a decoder artefact (§1.3) |
| 5 | 2.52e-3 | 2.48e-3 | yes (747 vs 736 errors) |
| 7 | 9.72e-4 | 9.34e-4 | yes |
| 9 | 4.25e-4 | 4.67e-4 | yes (61 vs 67 errors) |
| 3, ZZ channel off | 5.43e-3 | 5.73e-3 | yes |

All values are per round.

### 1.2 Leakage and periodic explicit repair

| configuration | d | frames | Stim periodic sampler |
|---|---|---|---|
| Phase III operating point, every round | 5 / 7 / 9 | 4.20e-3 / 2.07e-3 / 1.16e-3 | 4.05e-3 / 1.98e-3 / 1.04e-3 |
| Protocol A design (b), every 2 rounds (complete channel) | 5 / 7 / 9 | 7.90e-3 / 5.13e-3 / 3.53e-3 | 8.09e-3 / 5.06e-3 / 3.40e-3 |

**The two implementations agree within statistics** under leakage, periodic repair and flag
residuals [N].

### 1.3 The d = 3 artefact in the Stim pipeline

**Mechanism.** With the island's correlated ZZ channel on neighbouring data, a ZZ fault on two
qubits of a row has the same detector signature as a single Z on the third, with the opposite
logical effect. Stim's detector error model holds both, correctly:
- `error(0.0001) D0`;
- `error(0.012) D0 L0`.

**The failure.** pymatching merged the two parallel boundary edges into one with
`fault_ids: []` and the combined probability 0.0125. The dominant single-Z error is then
decoded with the wrong logical label. This caps the d = 3 point at O(p).

**Consequences:**
- **Phase II/III's "Lambda 3->5 ~ 5, pre-asymptotic" is this artefact.** The independent
  decoder (majority logical label per symptom) gives Lambda 3->5 ~ 2.5-2.7. Every Stim-based
  d = 3 point with the ZZ channel, including those in this phase's island tables, carries the
  artefact.
- **d >= 5 is unaffected:** no ZZ + Z combination spans a row there.

**Rule for the repository:** build the matching graph with an explicit merge, or check
`fault_ids` of merged edges, whenever correlated channels are present.

## 2. Coherent errors: exact repetition codes, d = 3-9

**Model.** Each molecule's quasi-static detuning is frozen over the whole memory (shared
across all rounds). Exact state vectors (2^d amplitudes, per shot), projective parity checks,
measurement flips 0.5 %, matching decoder.

| p (twirled per round) | windows per round | d = 3 | d = 5 | d = 7 | d = 9 |
|---|---|---|---|---|---|
| 0.03 | 1, coherent | 3.80e-3 | 4.26e-4 | 4.8e-5 | 1.5e-5 |
| 0.03 | 1, Pauli (frozen rates) | 3.30e-3 | 5.46e-4 | 6.7e-5 | 7.4e-6 |
| 0.03 | 4 coherent | 3.24e-2 | 9.86e-3 | 3.74e-3 | 1.59e-3 |
| 0.03 | 4, Pauli with the coherent per-round angle | 2.91e-2 | 9.32e-3 | 3.68e-3 | 1.44e-3 |
| 0.03 | 4, independent windows (island-style twirl) | 3.32e-3 | 4.51e-4 | 8.6e-5 | 7.4e-6 |
| 0.015 | 4 coherent | 1.13e-2 | 2.21e-3 | 5.21e-4 | 1.45e-4 |
| 0.015 | 4, Pauli with the coherent per-round angle | 1.02e-2 | 2.25e-3 | 5.16e-4 | 1.41e-4 |
| 0.015 | 4, independent windows | 9.18e-4 | 8.0e-5 | 4.8e-6 | < 4e-6 |

**Findings [N]:**
1. **A detuning frozen across rounds adds no large-d coherent effect.** Once each round's
   rotation is taken as the coherent sum of its windows, the Pauli model with that per-round
   rate matches the exact coherent memory at every d from 3 to 9. The stabiliser
   measurements project the coherence every round.
2. **Coherent addition within a round is what matters.** If a round's n windows add their
   quasi-static phases with one sign, the physical error is ~n x the independent-window
   twirl. The logical error is then underestimated by a factor growing with d: ~10x at d = 3,
   ~200x at d = 9, for n = 4.
3. **Consequence for the island.** Its quasi-static term (12.6 kHz rms, 626 ns CZ windows) is
   twirled per window. Bounding it requires knowing whether the windows are echoed relative
   to each other. `G7` reruns the best protocol with the per-round quasi-static error x4,
   the full coherent-addition upper bound. Result: Lambda 1.32 / 1.25 and eps_L(9) 6.9e-3,
   against 1.61 / 1.35 and 3.6e-3 with the twirl. The island keeps Lambda > 1 but loses
   model-internal break-even (1.45x the matched memory) [N, `island_repair_G7.json`].
4. **This replaces Phase II's single scalar (x2.5 from 5-molecule, 3-round trajectories).** The
   validated statement is a per-round, schedule-dependent multiplier between 1 (windows
   echoed) and n_windows (no echo), not a large-system scalar.

## 3. The NV register: an exact round with the corrected gates

**Model.**
- **Code:** the phase-flip code on three pairs (site 1478) in each pair's X_L(alpha) frame,
  where alpha is set by the gate.
- **Gates:** the DD-only CNOT (Task 2; Phase III's construction is coherently wrong), as exact
  unitaries.
- **Readout:** the exact readout-block channel on all pairs, twice per round.
- **Syndrome:** ideal projective electron readout, Pauli-frame correction.
- **T1:** added as the per-CNOT floor of Task 2.
- **Matched memory U:** Maurer's measured illuminated memory over the same round.

| field | CNOT | round | gates only: memory basis / arbitrary | with readout: memory basis / arbitrary |
|---|---|---|---|---|
| 0.5 T | 1133 us | 5.53 ms | 1.04e-3 / 1.16e-3 | 1.59e-2 / 1.62e-2 |
| 1.0 T | 2568 us | 11.27 ms | 1.59e-3 / 2.27e-3 | 6.44e-3 / 7.33e-3 |

| T | Q/U at 0.5 T | Q/U at 1 T |
|---|---|---|
| 300 K | 376 | 288 |
| 200 K | 104 | 98 |
| 150 K | 36 | 29 |
| 100 K | 13.5 | 4.4 |
| 77 K | 11.9 | **2.6** |

**Readings [N]:**
- **The phase-flip memory loses to the matched memory at every temperature studied**, at both
  fields.
- At 77 K the loss is no longer the gates. It is the readout leakage of the code states
  (below) plus the long rounds the DD-only gates force.
- **Phase III's "within 10 % of U at 77 K" does not hold** with physically correct gates.
- The arbitrary-state error exceeds the memory-basis error by the uncorrected X_L component.
  That is small here (the phase-flip code is a memory demonstration, not arbitrary-error
  QEC).

**State-dependent leakage (the dark state) [N].**
- Readout leakage of (|01> + e^{ia}|10>)/sqrt2 is a sinusoid in a.
- The minimum lies at a = dphi + 180 degrees, as predicted:

| orbit and field | predicted dark phase | found | min / max per block |
|---|---|---|---|
| 1478, 0.5 T | 60 | 60 | 3.8e-9 / 4.9e-3 |
| 1419, 0.5 T | 226.8 | 225 | 6.8e-7 / 1.1e-3 |
| 904, 0.5 T | 267.8 | 270 | 9.7e-7 / 2.6e-3 |

- The mean over a equals the leakage of |01>.
- A pair protects one state against readout leakage, not a qubit subspace. In the phase-flip
  code the X_L(alpha) eigenstates are the dark and the bright state, so |1_L> leaks ~200x more
  than |0_L> per round.

## 4. What remains a bound, not a simulation

| item | why not simulated | bound used |
|---|---|---|
| Surface code d >= 5 with coherent multilevel dynamics | 2^(2d^2) amplitudes | per-round coherent multiplier 1 to n_windows (§2), the G7 upper bound |
| NV register with T1 jumps inside gates | trajectory branching per jump | the per-gate floor (Task 2), a lower bound on the error |
| Correlated readout leakage of several pairs through one electron | not modelled | independent per pair (optimistic) |
