# M4a specification: specimens, spectroscopy and laboratory requirements (WS6-C)

**CONFIDENTIAL.** Share only after the steps in `collaboration_gating.md`.

**Version 1.0, 2026-10-13.** It refines `docs/phase4/m4a_lab_protocol.md` (kept as
history) with the corrections in `fullerene_gate.md`.

**Status:**
- **Not authorised.** M4a can be authorised only when all of these hold:
  - a cleared source of the derivative exists (§1);
  - a laboratory meeting §3 has returned a quotation;
  - IP and export-control review is complete.
- **No specimen access, partner or quotation exists.**
- The cost (EUR 10-20k, spectrometer time plus control samples) is a planning estimate.

## 1. Specimens

From `configs/registry/specimens.yaml`.

| sample | specimen | role | form | must be confirmed before ordering |
|---|---|---|---|---|
| a | S-15N-C60-PRISTINE | calibration control: reproduce Brown 2011 (T2n 135 ms at 10 K, the transfer QPT) before measuring anything new | dilute in C60, 1e15-1e16 cm^-3, degassed quartz tube | source, purity (HPLC), concentration |
| b | S-14N-C60-C9H8O | target (the island's molecule class, protonated) | as supplied (powder, ~7e-3 % filled), plus a solution in a deuterated glass (toluene-d8 or CS2) at two concentrations 10x apart | a cleared source (`collaboration_gating.md` §2), amount (>= 0.1 mg of precursor powder per tube is typical for X-band at this fill [A]), purity, storage history |
| c | S-14N-C60-PRISTINE | isotope comparison | as sample a | source |

**Rule.** No number from a or c is used for b. The island's deuterated derivative does not
exist. A pass on b is necessary before synthesising it, and not sufficient for it.

## 2. Measurements (X-band, 5-20 K)

**Frequencies at 0.35 T.** First-order ENDOR is |m_S A - nu_n|.
- **14N in the derivative** (A = 15.86 MHz, nu_n = 1.08 MHz), measured at room temperature
  [V]:
  - m_S = +1/2 / -1/2 / +3/2 / -3/2: 6.8 / 9.0 / 22.8 / 24.9 MHz;
  - a 14N quadrupole term is possible in the derivative [—]; resolve it in step 1.
- **15N** (A = 22.0 MHz, nu_n = 1.51 MHz): ~9.5 / 12.5 MHz (+-1/2) and ~31.5 / 34.5 MHz
  (+-3/2).

| step | measurement | sequence | samples | output |
|---|---|---|---|---|
| 1 | field-swept echo; 14N / 15N line assignment; Davies ENDOR spectra in all manifolds; orientation selection of the derivative's powder pattern (D' = 17 MHz) | 2-pulse echo; Davies ENDOR | a, b, c | spectral assignment; quadrupole term; which molecules are addressable (orientation fraction) |
| 2 | T1e and T2e at 5, 7, 10, 15, 20 K, with the instantaneous-diffusion series (theta2) | inversion recovery; Hahn echo | a, b | T2e(theta2 -> 0): **sets the swap floor** |
| 3 | nuclear Rabi in each manifold, at the highest available B1 | Davies ENDOR, variable rf length | a, b | the shortest rf pi (t_rf) |
| 4 | **T2n in m_S = +-1/2** | Brown 2011 transfer (store 2 tau_n, retrieve), phase-cycled | a (must reproduce 135 +- 13 ms at 10 K), b | T2n(+-1/2, T) |
| 5 | **T2n in m_S = +-3/2 (the island's storage manifold)** | Brown 2011 supplement: rf pi/2 on the +3/2 manifold, store, rf pi/2, selective echo (valid while T1e > T2n) | b (a as a check) | **T2n(+-3/2, 5 K): the go/stop number** |
| 6 | nuclear CPMG (1, 2, 4, 8 refocusing pulses) | step 4 or 5 with nuclear pi trains | b | quasi-static vs Markovian nuclear noise |
| 7 | concentration series (two dilutions) | step 5 | b | intermolecular flip-flops |
| 8 | **transfer QPT with an error budget** | Brown 2011 two-way transfer; inputs +-X, +-Y, +-Z; plain, BB1-mw and composite-rf pulse sets; the shortest t_rf from step 3; Hahn reference with the same tau | a, b | process fidelity per pulse set; the T2e floor exp(-2 t_rf / T2e) from step 2; the residual pulse error |
| 9 | shelving fidelity in the powder | selective pi pulses, then an echo population readout | b | the fraction of molecules shelved in +-3/2 |
| 10 | T1n | Davies ENDOR recovery | b | upper bound on T2n |

## 3. Laboratory requirements (the capability list for quotations)

| item | requirement | why |
|---|---|---|
| spectrometer | pulsed X-band EPR with an ENDOR resonator (Bruker E580 class or equivalent); W-band optional | Davies ENDOR, QPT, orientation selection |
| cryostat | helium flow or closed cycle, 4-20 K, stable to 0.1 K | T2n(T); 5 K is the island temperature |
| microwave | TWT >= 1 kW (or equivalent): mw pi <= 80 ns, composite pulses (BB1) | transfer and QPT |
| rf | >= 500 W, preferably a high-B1 ENDOR resonator, with **the shortest possible rf pi** and composite-rf capability | the T2e floor scales with t_rf |
| control | arbitrary phase cycling; an AWG for composite and shaped pulses | QPT and phase cycling |
| sample handling | degassing, flame sealing, inert atmosphere; low-temperature loading | O2 removal; derivative stability |
| analysis | process tomography (raw echo integrals delivered) | an independent re-analysis |
| experience | published pulsed ENDOR or quantum-memory work on endohedral fullerenes or similar molecular spins | calibration against sample a |

## 4. Decisions

Thresholds follow `fullerene_gate.md` §4-5. The requirement scan is model-internal and
conditional on H1-H9.

| result on sample b at 5 K | decision |
|---|---|
| sample a does not reproduce Brown 2011 (T2n 135 +- 13 ms at 10 K, two-way process fidelity ~0.88) | stop and debug: the laboratory set-up is not validated |
| T2n(+-3/2) < 17 ms | **stop the island** |
| intrinsic swap floor t_swap(island, 5 us) / (2 T2e(theta2 -> 0)) > 4e-3, i.e. T2e < 0.63 ms | **stop the island**: Lambda < 1.35 even with perfect pulses |
| T2n >= 0.1 s and floor <= 1e-3 (T2e >= 2.5 ms) | the island stays conditional; next, synthesise the deuterated derivative (H1) and repeat steps 2, 4, 5 and 8 |
| anything between | conditional; repeat on the deuterated derivative before any single-molecule spend |

**What M4a can and cannot authorise.**
- An ensemble M4a never authorises single-molecule work (M4b) on its own. M4b also needs
  stop rule 5 (`collaboration_gating.md` §4) cleared.
- M4a does not test single-molecule readout, placement or the molecular flag reset.
