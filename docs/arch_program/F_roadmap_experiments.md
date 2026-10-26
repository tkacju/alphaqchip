# Deliverable F: experiments M1-M5 and the 3/6/12/24-month roadmap

**Costs and durations** are planning estimates in EUR, assuming access to partner labs. They are
not quotes.

**Predictions** come from this program's models: [C] computed, [T] transfer, [H] hypothesis.

**Every experiment states the decision it changes.** If an experiment cannot change a decision,
it is not on this list.

## M1: fullerene coherence engineering (cheapest and most decisive)

**Hypotheses:**
- **H1a.** The fast dephasing bath is paramagnetic implantation byproducts:
  - concentration 0.6-1.0e18 cm^-3, about 0.05-0.08 % of molecules and about 10x the N@C60
    count;
  - this reproduces both the fitted rms (84-124 kHz) and the correlation time (about 8 us) [C].
- **H1b.** The proton bath causes 31-98 % of the Hahn decay; the range comes from the unknown
  structure [C].
- **H1c.** Magnetic noise, not hyperfine modulation, dominates. Under hyperfine modulation the
  m_I = 0 lines would be spared.
- **H1d.** T2(T) below 295 K either tracks T1 (the preprint's statement) or saturates at the
  proton limit (CCE). This resolves the F11 contradiction.

**Measurements:**
1. **Spin counting.** cw X-band EPR with a calibrated spin standard, counting every g ~ 2
   species in the existing powder.
2. **Purification.** HPLC purification, then Hahn and CPMG (n = 1-16) at 295 K and 250 K.
3. **m_I-resolved T2.** Hahn T2 of the central line in each 14N manifold.
4. **T2(T)** from 20 to 295 K.
5. **Deuteration.** A deuterated addend (C9D8O) derivative: synthesis, implantation, then T2.

**Predictions:**

| measurement | prediction | tag |
|---|---|---|
| 1 | byproduct electrons at 0.6-1e18 cm^-3 | [C] |
| 2 (purified, protonated, 295 K) | Hahn 12-25 us; CPMG-16 100-160 us | [C] |
| 2 (ensemble self-bath) | a further floor of about 40-110 us from N@C60-N@C60 coupling at 70 ppm (half-width 11 kHz) | [C] |
| 3, magnetic noise dominates | T2(m_I = 0) / T2(m_I = +-1) about 1 | [C] |
| 3, hyperfine modulation dominates | ratio >= 2 | [C] |
| 4 | proton saturation <= 25 us below 150 K, or T1 tracking (146 us at 77 K) | [C] bracket |
| 5 (deuterated, unpurified) | Hahn about 13 us at 295 K | [C] |
| 5 (deuterated + purified) | set by the N@C60 self-bath | [C] |

**Success criteria:**
- **H1a accepted** if the purified Hahn T2 >= 15 us at 295 K and the counted byproduct density
  is >= 3e17 cm^-3.
- **H1a rejected** if the purified Hahn T2 <= 9 us, or the density is < 1e17 cm^-3.

**Equipment.** cw and pulsed X-band EPR with a 4-300 K cryostat; HPLC (Buckyprep-type column);
synthesis and N implantation through a partner.

**Cost and duration:**
- measurements 1-4: about EUR 30-60k, 2-4 months;
- measurement 5: about EUR 40-60k more, 6-9 months.

**Decision changed:**
- whether coherence is a chemistry problem (purify, deuterate) or intrinsic;
- whether clock transitions are worth pursuing (measurement 3);
- which T2(T) bracket every species model uses (measurement 4).

## M2: oriented material

**Hypothesis H2.** A film or matrix orients C60-C9H8O so that D' is single-valued along the
field, with an orientation spread of <= 10 degrees FWHM.

**Prediction:**
- the powder pattern collapses to 12 resolved lines (4 transitions x 3 m_I);
- satellite broadening from orientation, 1.5 D (delta theta)^2, stays at <= 0.8 MHz for 10
  degrees [C];
- the central-line class gaps of 11-16 MHz survive.

**Criteria:** order parameter >= 0.9; satellites resolved; class gaps preserved.

**Equipment.** EPR with a goniometer; a liquid-crystal host, stretched polymer or templated
epitaxial film; XRD/AFM.

**Cost and duration:** about EUR 40-100k, 6-9 months.

**Decision changed.** Whether island registers can assume one D'. If not, they need
molecule-by-molecule orientation control, which is a much harder fabrication route.

## M3: concentration vs coherence

**Hypothesis H3.** 1/T2 grows linearly with the total electron-spin concentration, with slope
K_ID f (K_ID = 8.26e-13 cm^3/s). This validates the electron-bath model behind the crosstalk
budget.

**Prediction:** linearity over >= 1 decade, and the extracted slope within 2x of the K_ID law
[C].

**Equipment.** A dilution series in a protonated and a deuterated host; pulsed EPR.

**Cost and duration:** about EUR 20-40k, 3-4 months (shares samples with M1).

**Decision changed.** The maximum spin density of ensembles and films, and confidence in the
crosstalk numbers used in Stage 3.

## M4: hybrid spin interface (the go/no-go for the only surviving architecture)

### M4a: ensemble pulsed ENDOR at 5-20 K (cheap pre-step)

**Hypotheses H4a:**
- 14N T2n >= 17 ms at 5 K: the Lambda = 2 minimum [C];
- >= 100 ms for margin;
- T2n <= T1e (0.34 s) by physics.

**Measurements:**
- nitrogen T1n and T2n;
- the ENDOR enhancement vs field;
- an ensemble electron-nitrogen transfer.

**Predictions** [C]:
- enhancement 6.6 (m_s = +1/2) and 8.5 (m_s = -1/2) at 0.34 T; 16 at 0.15 T; 25 at 0.1 T;
  52 at 0.05 T;
- at 0.15 T and the 5 K deuterated T2_dd, a swap costs about 1 % at B1 = 0.7 mT, 0.3 % at 2.3 mT and 0.12 % at 6 mT.

**Criteria:**
- **go:** T2n >= 17 ms and an enhancement within 30 % of the prediction;
- **strong go:** T2n >= 100 ms.

**Cost and duration:** about EUR 10-20k, 1-3 months.

### M4b: one molecule through one NV at <= 10 K (partner lab)

**Hypothesis H4b.** Single-shot NV-DEER readout of one derivative molecule is possible:
- resonant NV readout with a majority of 5-7;
- NV T2 >= 20 us next to the molecules.

**Predictions** [C]:
- coupling 0.3-4 MHz at 3-6 nm;
- 0.2-0.3 ms for 0.5 % error.

Pinto 2020 detected one N@C60 at 4.7 K [M]. Single-shot readout has not been demonstrated.

**Criteria:**
- readout >= 99.5 % in <= 300 us;
- the molecule survives >= 1e5 readouts.

**Equipment.** A cryogenic confocal microscope with resonant 637 nm lasers; SIL diamond with
shallow implanted NVs; MW/RF lines; molecule deposition.

**Cost and duration:** about EUR 250-500k, 12-18 months, with a partner group that has done
NV-endofullerene work.

### M4c: photostability vs temperature and wavelength

**Hypothesis H4c.** Some combination of temperature (77-250 K), illumination wavelength (green,
orange, near-IR) and duty cycle leaves N@C60 intact. It was lost at 300 K [M].

**Criterion:** < 1 % signal loss per 1e6 readout-equivalent doses.

**Cost and duration:** about EUR 15-30k, 2-3 months (ensemble).

### Decision changed

- **M4a + M4b** decide go/no-go for the nuclear-memory island architecture.
- **M4c** decides whether any 77-250 K hybrid readout exists. If it does, the F1 bound still
  applies, so it would serve sensing, not QEC.

## M5: controlled two-spin entanglement

**Hypothesis H5.** Two molecules 4-5 nm apart in distinct classes give a free-evolution CZ with:
- coherent error 4.6e-4 to 1.5e-3;
- total error 2.3e-3 to 3.9e-3 including the 5 K bath;
- leakage <= 1e-3 [C].

**Vehicles:**
1. Chemically linked fullerene dimers (4-5 nm), labelled with mixed 14N/15N. This needs N@C60
   enrichment before dimerisation, because single-cage filling is about 1e-4 [H].
2. Easier, after M4b: an NV-molecule CZ at <= 10 K.

**Predictions** [C]:
- dipolar oscillation at J = 0.4-0.8 MHz (field normal) or 0.8-1.6 MHz (field along the bond);
- conditional phase pi after 0.63-1.26 us.

**Criteria:**
- conditional phase calibrated within 2 %;
- ensemble two-qubit process fidelity >= 99 % at 5 K (minimum 97 %);
- leakage <= 1e-3.

**Equipment.** Multi-frequency pulsed EPR with an AWG (as used by Chen et al. 2026), 4-20 K;
synthesis.

**Cost and duration:** about EUR 100-200k, 12-18 months.

**Decision changed.** Whether the Stage-2 gate model (scaling with r and class offset,
satellite leakage) holds, and whether island registers are worth fabricating.

## Roadmap by temperature track

The 300 K and 250 K tracks are kept for completeness and for sensing; their QEC verdict is
already NO-GO.

| month | 300 K | 250 K | 77 K | 5-10 K (the viable track) |
|---|---|---|---|---|
| 3 | M1 measurements 1-3 done. Target: purified Hahn >= 15 us, CPMG >= 100 us | T1 and T2 at 250 K (M1, 4) | T2(77 K): resolves F11 | M4a: nitrogen T2n (go >= 17 ms, strong go >= 100 ms); enhancement validated |
| 6 | M4c photostability vs wavelength; deuterated T2 if made | M4c at 250 K | M4c at 77 K | deuterated + 15N-labelled derivative; T2 at 5 K: Hahn >= 100 us, CPMG >= 1 ms; M3 dilution series |
| 12 | Decision: QEC stays closed unless a <= 1 us molecular readout or T1e >= 100 ms appears. Pivot to sensing and diagnostics | Decision: closed for QEC (T1e = 250 us bounds storage) | Decision: closed for QEC unless a readout <= 30 us exists | M4b: single-molecule readout >= 99 %; ensemble swap <= 1 %; crosstalk scheme S1/S2 simulated (<= 1e-4 per pair per round, or redesign) |
| 24 | reopen only on external evidence | as 300 K | as 300 K | M5: two-molecule CZ >= 99 %; first 3-molecule island; phase-flip repetition code d = 3 with storage, showing suppression of dephasing; go/no-go for a 2D island array |

## Critical path

M1 (measurements 1-3) and M4a run in parallel in months 0-3 for about EUR 40-80k. Together they
decide:
- the coherence mechanism, which fixes the chemistry route;
- nitrogen storage, the linchpin of the only surviving architecture.

M4b (single-molecule readout) is the long pole: 12-18 months and the largest cost. It should
start only after M4a passes.
