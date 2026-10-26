# N@C₆₀–C₉H₈O: what the full preprint changes (2026-10-12)

**Source.** Chen, Fu, Yuan, Zhang, Wang, Zhou, *Room-Temperature Quantum Sensing based on Endohedral
Fullerene Spin Qudits*, ChemRxiv (2026), doi 10.26434/chemrxiv.15006604/v1. The user supplied the
full text. It is a preprint, not peer reviewed. All measurements are ensemble pulsed EPR at X band
on a powder containing about 7×10⁻³ % N@C₆₀–C₉H₈O.

**Reproduce.** `PYTHONPATH=src:scripts python scripts/rt_c9h8o_update.py` writes
`results/rt_program/c9h8o_update.json`; the T2 scan is at the end of this document.

## 1. Evidence: three unusable records became eleven full-text records (nine usable)

| quantity | value | note |
|---|---|---|
| D (axial ZFS) | **17.17 MHz**, D > 0 | principal axis along the addend; sign from room-temperature ENDOR |
| E | 0.39 MHz | |
| ¹⁴N hyperfine A | 15.86 MHz | same as pristine N@C₆₀ |
| g | 2.00165 | |
| T1, room temperature | **174–273 µs** (four transitions) | 0.34–1.19 s at 5 K; 1/T1 ∝ T²·² above 20 K (Raman) |
| T2 Hahn, room temperature | **7.63 µs** | solid state; far below the T1 limit (⅔T1 ≈ 116 µs) |
| T2 CPMG, room temperature | 38.2 µs | T2 ∝ n⁰·⁶²; **this is the abstract's "~38 µs"** |
| double-quantum T2 | 3.68 µs | Δm = 2 |
| triple-quantum (cat) T2 | 2.27 µs | Δm = 3 |
| control | four-level nutation, cat states, phase interferometry | ensemble; no gate fidelity, no randomized benchmarking |
| readout and initialisation | inductive EPR on an ensemble; thermal polarisation (~1.5e-3 at X band) | no single-molecule readout (recorded as unknown) |

**The abstract's headline number was a decoupled coherence.** The evidence rule that abstract-only
values never become parameters kept it out of the model. The Hahn T2 is five times shorter.

## 2. The register Hamiltonian reproduces the paper's own spectra

| observable | paper | model (`spin.registers`, paper's g, A, D, E) |
|---|---|---|
| ENDOR lines at 3441–3463 G | 6.8, 9.0, 22.8, 24.9 MHz | 6.8, 9.0, 22.7, 24.9 MHz |
| outermost satellite powder peaks | 22 G apart | 22.7 G (field ⟂ addend, along x); 24.4 G (along y) |

This is now a regression test (`tests/unit/test_registers.py`).

## 3. Addressability: one failing screen becomes a requirement, if the molecules are aligned

The device screens' level-structure requirement is an axial splitting along the field of at least
10.8 MHz (R4) or 12.4 MHz (R1–R3). The derivative supplies D' = D(3cos²θ−1)/2 + (3/2)E sin²θ cos2φ:

| | value |
|---|---|
| addend axis along B₀ | D' = 17.17 MHz: **passes** (R4-C1: level structure fail → requirement) |
| perpendicular, the most probable powder orientation | \|D'\| = 8.6 MHz: **fails** (R4-C1p: gate-set error 0.013 > 0.0024) |
| fraction of a random powder meeting 10.8 / 12.4 MHz | **13 % / 10 %** (cone half-angle 29.8° / 25.5°) |
| median \|D'\| over a powder | 6.7 MHz |

**New requirement: orientation control.** The molecules must sit in a crystal or oriented film
with the addend axis within ~30° of B₀; no such sample is demonstrated. The other
level-structure requirement (a known nitrogen nuclear state) is unchanged.

## 4. Coherence: the derivative loses most of the coherence budget

R4 is the best strict design, with bound 1.43. Here it is rerun with the derivative's measured
values: ZFS aligned, the ¹⁵N isotopologue assumed, ZFS and relaxation transferred from the ¹⁴N
measurement, and the pipeline's Orbach law scaling from 295 to 250 K.

| case | strict bound | level structure | crowding | frequency plan | device QEC |
|---|---|---|---|---|---|
| R4 (pristine, T1 120 µs, T2 80 µs) | 1.43 | fail | fail | fail | fail |
| R4-C1 (+ derivative ZFS, aligned) | 1.43 | **requirement** | fail | fail | fail |
| R4-C2 (+ derivative T1 174 µs, Hahn T2 7.63 µs) | **0.61, below threshold** | requirement | fail | fail | fail |

**Required value.** The scan in section 7 finds the Hahn T2 at which the bound returns to
threshold. It is about 20 µs at T1 = 174 µs, or about 15 µs at 273 µs: 2–3× the measured
7.63 µs. With the CPMG value (38.2 µs) as the idle coherence, the bound would be 1.3–1.7. That
would need every idle period decoupled, which the pipeline does not model.

**The trade-off is visible in the data, and the cause is an interpretation:**
- The ZFS that gives addressability comes with a Hahn T2 far below the T1 limit, unlike pristine
  N@C₆₀ (T2 ≈ ⅔T1).
- Whether the cause is ZFS modulation by lattice motion or the addend's eight protons cannot be
  told from this paper. The two tests below separate them: a deuterated addend, and T2 against
  temperature and host.

## 5. Qudit operations: an embedded code helps little under the measured noise

- **The code.** The paper shows full four-level control at room temperature. The S = 3/2 code
  |0_L⟩ = (|+3/2⟩ + √3|−1/2⟩)/2, |1_L⟩ = (√3|+1/2⟩ + |−3/2⟩)/2 satisfies the Knill–Laflamme
  conditions for {I, S_z}, so it corrects one dephasing kick.
- **The noise.** The measured coherences decay exponentially (Hahn), with T2 ∝ (order)^−1.10
  (7.63, 3.68, 2.27 µs). A Lorentzian (Cauchy) phase distribution gives both features.
  Gaussian noise does not: white Gaussian noise gives order^−2, quasi-static noise gives
  non-exponential decays and is refocused by an echo.
- **Under that noise**, ideal instantaneous recovery (code capacity) lowers the logical
  infidelity only to **0.75–0.84×** the bare central-transition qubit's, at t/T2 = 0.01–0.3. The
  heavy tail keeps the error linear in t. Under Gaussian noise it would fall quadratically
  (0.04× at t/T2 = 0.01): the measured noise statistics decide the value of qudit encodings.
- **Where that leaves the code.** It corrects dephasing only; it is not arbitrary-error
  correction. It also needs a single-molecule syndrome measurement and reset, which do not exist
  at room temperature.

## 6. Verdict

**Unchanged: no-go at 300 K.**

| gate criterion | N@C₆₀–C₉H₈O |
|---|---|
| C1, C2 | **insufficient evidence**: ensemble inductive readout, thermal initialisation |
| best strict design | **below threshold** (0.61) with the derivative's measured coherence |
| device screens | 3 of 4 still fail: crowding, frequency plan, device QEC |

**What the paper moved:**

| status | items |
|---|---|
| answered | D, E, sign, T1, T2 (Hahn and CPMG), multi-quantum T2 |
| new requirements | orientation within ~30°; Hahn T2 ≥ ~15–20 µs in the device host |
| unchanged | single-molecule readout and initialisation at room temperature; a 2D frequency plan; crowding |

**Cheapest next experiments (ensemble EPR, days each):**
1. T2 (Hahn) of a deuterated-addend analogue, or of the derivative in a proton-free matrix.
   - Tells whether the protons limit T2.
   - Target: ≥ 15–20 µs.
2. T2 against concentration (instantaneous diffusion) and in CS₂ solution: a like-for-like
   comparison with pristine N@C₆₀ (80 µs).
3. An oriented sample (single crystal or aligned film): the satellite lines resolved at a single
   orientation.

## 7. T2 scan (R4 with the derivative's ZFS, aligned)

| T1 (µs, 295 K) | Hahn T2 (µs) | strict bound |
|---|---|---|
| 174 | 7.63 | 0.61 |
| 174 | 15 | 0.81 |
| 174 | 25 | 1.12 |
| 174 | 38.2 | 1.32 |
| 174 | 80 | 1.90 |
| 273 | 7.63 | 0.63 |
| 273 | 15 | 1.03 |
| 273 | 25 | 1.19 |
| 273 | 38.2 | 1.68 |
