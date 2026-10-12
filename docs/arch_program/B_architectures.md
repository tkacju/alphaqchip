# Deliverable B: five architectures, one per family

Tags as in `A_failure_map.md`: [M] measured, [T] transfer, [C] computed here, [A] assumption,
[H] hypothesis. All Lambda values are projections: **conditional** on the listed hypotheses,
never claims of achievement. Lambda = p_th / p_eff with p_th = 1.1 % (Stim calibration), or
the Stim ratio eps(d) / eps(d + 2) where stated.

## Summary

| # | architecture | family | 300 K | 250 K | 77 K | 5-10 K |
|---|---|---|---|---|---|---|
| 1 | dense frequency-addressed S = 3/2 array | A | rejected | rejected | rejected | rejected (122-3998 classes) |
| 2 | **nuclear-memory islands, one NV per ancilla** | B (+C readout, +D chemistry) | rejected (F1, F2) | rejected (F1) | rejected (F1) | **conditional: Lambda 2.4-3.7** |
| 3 | NV-hub register, NV as ancilla | C | rejected (F2, readout) | rejected | rejected | rejected as QEC (6.8 % readout); kept as the M5 demonstrator |
| 4 | chemically engineered species | D | gate-level only: Lambda 1.7 with an ideal readout | 2.3 with an ideal readout | blocked by F1 | the enabler of #2 |
| 5 | spin-1/2 molecules with global decoupling | E | rejected | rejected | rejected | rejected as an array (Rabi >= 33 J_nn; 101 classes with a real readout) |

## 1. Dense frequency-addressed S = 3/2 array (family A)

- **Layout.** Square arrays at 1.5-30 nm with the field normal to the plane. Every ancilla is
  read through a sensor; gates are selective pulses plus echoed dipolar CZ.
- **Best point** [C] `stage1.json`: deuterated + purified, ideal readout, p_eff 2-9e-4.
- **Why it is rejected.** It needs 260-310 spectral classes (46-160 GHz). With the real 5 K
  readout round it needs 122-3998 classes (F3). The S = 3/2 constraint J_nn < D'/4 removes
  pitches below about 2.3 nm.
- **Verdict.** Rejected at every temperature in all 2,800 Stage-1 points and in the discovery
  engine.

## 2. Nuclear-memory islands with one NV per ancilla (family B; the strongest)

**Layout:**
- deuterated N@C60-C9H8O molecules 4-4.5 nm apart, in a film with the field normal to the
  plane;
- aligned D' = 17.17 MHz along B [A: oriented film, M2];
- 2-3 spectral classes, from mixed 14N(m_I = 0) + 15N [T, H] or from prepared 14N m_I 0/+1;
- one shallow NV (about 3 nm deep) under each ancilla.

**Operation of one round:**
1. Free-evolution CZ (626 ns at 4 nm), with virtual-Z corrections and slow-bath frequency
   tracking.
2. Single-qubit Gaussian pulses at the class-limited Rabi frequency (0.9 us).
3. Before readout, every data electron is swapped into its own 14N:
   - B0 about 0.05-0.15 T, where the ENDOR enhancement is 18-52 [C];
   - RF 6 mT;
   - 1.2e-3 per swap [C].
4. The ancillas are read by resonant NV readout with a majority of five (206 us, 0.5 %) [C from
   M: Robledo 2011].
5. The data are swapped back.

**Numbers:**
- **Stage 1:** conditional, Lambda 2.30, limited by readout (136 conditional points, all at
  5 K) [C].
- **Stage 2** [C]:
  - CZ 2.3e-3 including the quasi-static bath;
  - nitrogen storage back-action 1e-3 rad per dwell;
  - swap error 1.1e-3 to 3.4e-3 at 2-6 mT.
- **Stage 3** (Stim, surface code) [C]:
  - baseline: Lambda(5->7) 2.4-2.7 (rounds = 3d and d), with per-round logical error 7-8e-4
    at d = 7;
  - plausible best (T2n 1 s, 3x tracking, 17 mT swap): Lambda 3.4, with 2.9e-4 at d = 7;
  - stress cases: Lambda 1.9 if T2n is only 17 ms, 2.05 with Z Z crosstalk of 1e-3, 1.07
    without storage.
- **Discovery engine** [C]:
  - best median Lambda 3.68 at 5 K and 3.70 at 10 K (P10 about 1.9);
  - simplest variant: Lambda 3.0 (P10 2.0);
  - robust to 0.5 nm positional disorder (median 2.8-3.6).

**Hypotheses it needs** (9; none measured):
- the deuterated derivative and its 2H-limited coherence;
- 14N T2n >= 17 ms at 5 K (>= 100 ms for margin);
- the electron-nitrogen swap as modelled;
- single-shot NV-DEER readout of one molecule;
- low-strain shallow NVs with resonant readout and NV T2 >= 20 us next to molecules;
- the 15N label, or 14N m_I preparation;
- slow-bath tracking, if used;
- crosstalk isolation of parked molecules in 2D (open, F8).

**Verdict.** The only family with any feasible design. It works at <= 10 K only.

**Competitive position.** NV-13C registers have already run a fault-tolerant logical qubit at
cryogenic temperature, with the 5-qubit code plus flags on 7 qubits [M] (Abobeih et al.,
Nature 606, 884 (2022); logical error not yet below physical). This architecture must
therefore offer something extra:
- registers defined by chemistry and deterministic in placement;
- MHz electron-electron gates instead of kHz nuclear couplings;
- more qubits per NV.

## 3. NV-hub register, NV as the ancilla (family C)

- **Layout.** Molecules 1 nm lateral from an NV at 2-5 nm depth. NV-molecule DEER CZ at
  0.7-6.5 MHz; the NV is read optically.
- **Why it fails** [C] `stage1.json`; best p_eff: 14.9 at 300 K, 10 at 250 K, 1.5 at 77 K,
  0.068 at 5 K.
  - **Above 10 K:** the NV electron is not single-shot readable. Its repetitive nitrogen readout
    is 83 % in 20 ms [M] (Dréau 2013), so the data idle for milliseconds.
  - **At 5 K:** the single-shot readout of 93.2 % [M] gives a surface-code Lambda of 1.2 [C].
    Shallow NV T2 of 2.5 us next to molecules [M] (Pinto 2020) adds 5 % per CZ.
  - **At 300 K:** F2.
- **Verdict.** Rejected as a QEC architecture. Kept as the experimental vehicle for M4/M5
  (readout and two-spin entanglement), where an ensemble or post-selected demonstration
  suffices.

## 4. Chemically engineered species (family D)

The levers, each a species model in `designs.py`:

| lever | effect | tag |
|---|---|---|
| deuteration | proton bath -> deuteron bath; CCE Hahn 219 us, CPMG-16 2.1 ms | [C], [H] that it can be made |
| byproduct removal (HPLC) | removes the fast electron bath: 0.6-1e18 cm^-3 reproduces b and tau_c | [C] consistency, [H] |
| orientation (film) | single D', clean classes, clock transitions accessible | [H] M2 |
| 15N labelling | two clean classes; with 14N(m_I = 0), three | [T] |

Results:
- **At 295 K, purified + deuterated** (2H bath and T1 only): Hahn 219 us and CPMG 335 us,
  capped by 2 T1 [C what-if]. Against the measured 7.63 / 38.2 us, that is a 9-29x lever.
- **The lever does not reach a room-temperature logical qubit.** Even with an idealised 1 us
  readout, Stim gives Lambda 1.7 at 300 K and 2.3 at 250 K, and that readout is blocked by
  F1 and F2.
- **At 5 K** it is what makes architecture 2 work.

Verdict: the lever with the highest ratio of value to cost (M1), and a requirement for #2.

## 5. Spin-1/2 molecules with global decoupling (family E)

- **Idea.** A spin-1/2 qubit has no isotropic exchange, so WAHUHA/MREV can average same-class
  couplings (residual 1e-3) and cut the class count to 2-5 [C].
- **Why it fails** [C] `stage1.json`:
  - decoupling needs Rabi >= 33 J_nn: 509 MHz at 1.5 nm, 64 MHz at 3 nm, 14 MHz at 5 nm;
  - CZ is 3x slower under decoupling;
  - with a real readout (0.3 ms round), the same-class tolerance tightens and 101 classes are
    needed again.
- **What would revive it.** A spin-1/2 molecule with:
  - ms coherence at <= 10 K;
  - a nuclear memory;
  - a fast readout (<= 10 us).

  That is a different molecule [H] and outside the N@C60 evidence base.
- **Verdict.** Rejected with N@C60. A high-upside direction only if such a molecule is found.
