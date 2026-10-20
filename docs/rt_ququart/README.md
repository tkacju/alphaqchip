# A room-temperature ququart processor from N@C60-C9H8O? Evidence, model and experimental programme

Date: 2026-10-20. Branch `rt-ququart` (stacked on `near-rt-architectures`, PR #19).

**Status.**
- This is a literature analysis plus model calculations.
- No laboratory measurement exists for this project. Every experiment below is **[proposed]**.
- Nothing here is externally reviewed.
- The starting paper is a preprint (Chen et al., ChemRxiv 2026, v1) whose supplementary
  information was not available.

**Labels.**
- [M] measured in the cited source;
- [C] computed here;
- [I] illustrative parameter;
- [T] engineering target.

**Reproduce:**

```
PYTHONPATH=src python scripts/rtq_spin_model.py      # loop 1-2: 12-level model, control, coherence
PYTHONPATH=src python scripts/rtq_route_a.py         # loop 3-4: NV pumping and readout
PYTHONPATH=src python scripts/rtq_pair.py            # loop 5: two ququarts, |Phi4>, witness
PYTHONPATH=src python scripts/rtq_routes_compare.py  # loop 6-7: routes B/C, clock transitions, fair comparison
PYTHONPATH=src python scripts/rtq_figures.py         # figures 1-6 (from docs/rt_ququart/data)
PYTHONPATH=src python scripts/rtq_world_model.py     # validates the world model, figure 7
python scripts/rtq_evidence_table.py                 # evidence_matrix.md from the YAML
pytest tests/unit/test_rt_ququart.py                 # 17 tests
```

**Code.** `src/alphaqchip/realphys/ququart.py`, `ququart_nv.py` and `ququart_pair.py`.

**Files.**
- Evidence: `evidence_matrix.yaml` / `.md`.
- World model: `world_model.yaml`.
- OODA log: `ooda_log.md`.
- Data: `data/`.
- Figures: `figures/`.

---

## 1. Feasibility at 295-300 K (deliverable 1)

**Verdict.** The evidence and the calculations do not support a useful room-temperature
ququart processor built from N@C60-C9H8O. Only the first three rungs of the seven are
demonstrated at room temperature, and only for ensembles. Two rungs are contradicted. The rest
depend on an untested optical-compatibility property, or are reachable only under engineering
targets far beyond today's numbers.

![ladder](figures/fig1_rt_ladder.png)

| rung (295-300 K) | status | basis |
|---|---|---|
| material stability, dark | **demonstrated here**: sealed powder, measured at 295 K | Chen 2026 [M] |
| stability under an optical interface | **contradicted** for pristine N@C60; **untested** for the derivative | Pinto 2020, Eckardt 2015 (abstract), Liu 2011 (abstract) [M] |
| ensemble spectroscopy | **demonstrated here** | Chen 2026 [M] |
| control of a selected transition | **demonstrated here** (ensemble, orientation subset) | Chen 2026 [M] |
| arbitrary four-level control | **supported by calculation** (SU(4) controllable); fidelity not demonstrated. Gate time 1.4-4.9 us = 0.18-0.64 of the Hahn T2 | C1 [C] |
| single-device initialisation and measurement | **supported by calculation only**, conditional on optical compatibility: P0 0.86-0.93; readout assignment 0.52 (literature components) / 0.90 [T] | C3, C4 [C] |
| entanglement between molecules | **contradicted** for thermal ensembles (proof); **supported by calculation** only for pumped 15N pairs with protected gates | C5 [C] |
| repeated computation / error correction | **contradicted**: readout 0.12 s, about 700 x T1, so no mid-circuit measurement | C4 [C] |

**The justified, narrower demonstrator** is a room-temperature ensemble four-level testbed:
- **Sample:** oriented N@C60-C9H8O (aligned film or cocrystal).
- **Initialisation:** thermal.
- **What it measures:**
  - full four-level state tomography;
  - per-coherence T2* and T2;
  - randomized benchmarking of selective gates.
- **Why it is justified:** every component exists.
  - Pulsed EPR with multi-tone AWG control was used at 295 K by Chen 2026.
  - Orientation control has been shown at 80 K (Zhou 2022) and 250 K (Xiong 2025).
- **Value:** it delivers the gate-error and noise numbers that every processor route needs, and
  it is a qudit sensor in its own right.
- **Limit:** it is not a processor.

**The experiment most likely to change this verdict is X1, optical compatibility** (section 7).
- **If X1 passes:** NV-assisted initialisation (P0 ~0.9) and four-outcome readout become
  physically possible at 295 K. The derivative's N spin must survive NV-reset illumination with a
  destruction probability far below 1e-4 per cycle and a scrambling probability of at most about
  0.3-5 % per absorbed photon.
- **If X1 fails:** every NV- or chromophore-based room-temperature protocol for this molecule
  closes. The fullerene ququart then remains a cryogenic platform (the ~13 K ceiling of PR #19)
  or an ensemble sensor.

---

## 2. Evidence matrix (deliverable 2)

The full matrix is in `evidence_matrix.md`, generated from `evidence_matrix.yaml`. It records,
per source:
- material, isotope, host, concentration and orientation;
- temperature and field;
- ensemble vs single measurement, and ground-state vs photoexcited manifold;
- T1, T2*, echo T2, protected coherence and state lifetime, kept separate;
- transitions and coherence orders;
- initialisation and readout;
- what was demonstrated, simulated or proposed;
- exposure and degradation.

It also records what was actually read (full text, supplied text, abstract or secondary).

**Corpus:**
- 10 directive sources, read as follows:
  - 6 in full: Pinto 2020; Gorgon 2023; Privitera 2025, published version, with the arXiv v1
    counted as the same work; Mena 2024, arXiv v1, with the published PRL abstract; Soltamov
    2019; Brown 2011, arXiv v2.
  - Chen 2026 from the text supplied on 2026-10-12.
  - 3 at abstract or secondary level: Eckardt 2015; Xiong 2025, plus its free SI contents list;
    Farrington 2012, plus Macpherson 2018 full text.
- 13 forward-cited or related primary studies.
- Paywalled papers, bot checks and HTTP 403 pages were not bypassed.

| source | conditions | measured (room-temperature relevant) | simulated / proposed | caveat |
|---|---|---|---|---|
| Chen 2026 (ChemRxiv v1) | 14N derivative, powder ~7e-5, 295 K, X band, ensemble | T1 174-273 us; Hahn 7.63 us; CPMG 38.2 us; DQ 3.68 us; TQ 2.27 us; four-level nutation; cat state; 4e-8 T/sqrt(Hz) | EasySpin fits; "QIP" proposed | preprint; SI missing; thermal init; 'beyond SQL' is not entanglement |
| Pinto 2020 | single pristine N@C60 on diamond, UHV | 4.7 K: DEER Rabi and echo, T2 >= 1 us, coupling 0.29 MHz at 5.6 nm. **300 K: signal lost under the laser** | causes proposed: photoreaction or fast dephasing | laser dose at 300 K not given |
| Eckardt 2015 | N@C60 ensembles | complete decay within minutes under high-power CW 532 nm; less with pulsed light | mechanism proposed | abstract only: no intensities |
| Xiong 2025 | 14N@C60 cocrystal, 250 K | three-level superposition; T2 5.47 us | **C-phase gate: simulation (SI contents)** | same group as Chen; full text inaccessible |
| Zhou 2022 | aligned derivatives (MBBA), 80 K | all transitions resolved; geometric phase | fidelity not evaluated | same group |
| Brown 2011 | 15N@C60 in C60, 10 K | **qubit** stored in the 15N, T2n 135 ms; two-way fidelity 0.88 (94 % with BB1) | | not a ququart; cryogenic |
| Farrington 2012 / Plant 2013 | N@C60 dimers | synthesis; cw-EPR dipolar coupling | entanglement proposed | no gate executed |
| Gorgon 2023 | radical-anthracene quartet, PMMA, 295 K | ODMR and trESR at 295 K; T_m 1.5 us only at 80 K | qudit use proposed | "echoes detectable to 10 us" is not a T2 |
| Privitera 2025 | VO-FP, toluene, room temperature | photoexcited quartet polarised; ground state **not** polarised | ground-state polarisation proposed | triplet lifetime 46 us |
| Mena 2024 | pentacene triplet, 293 K | ODMR Rabi; T2* 0.39 us; T2 1.17-1.56 us; contrast >10 % (v1) / >15 % (PRL) | single-chromophore readout proposed | version difference noted |
| Soltamov 2019 | SiC V_Si ensemble, room temperature | qudit modes; Rabi; T2* 168-357 ns | theory of modes | initialisation into the +-1/2 pair only |

**Independence.**
- Four of the N@C60 sources share an author group: Chen 2026, Xiong 2025, Zhou 2022 and Fu 2022.
  They are correlated evidence.
- Preprint and published versions are counted once.

---

## 3. Model and calculations (deliverable 5)

### 3.1 Full 12-level Hamiltonian (before any reduction)

The Hamiltonian is H0 = nu_e S_z + S.D_lab(theta, phi).S + A S.I - gamma_n B0 I_z, with:
- S = 3/2, I = 1;
- the ZFS tensor rotated to the field direction;
- every term kept.

**Measured inputs.**
- From Chen 2026 [M]: g = 2.00165, D = +17.17 MHz, E = 0.39 MHz, A = 15.86 MHz.
- Not measured, set to 0: 14N quadrupole, hyperfine anisotropy, g anisotropy.
- 15N variant: A = -22.25 MHz from the moment ratio [I]; the derivative has not been
  synthesised.

**Validation.**
- The computed ENDOR lines at 3441 G are 6.82 / 9.03 / 22.69 / 24.85 MHz, against measured
  6.8 / 9.0 / 22.8 / 24.9 MHz.
- At theta = 0 the model agrees with the validated island model of PR #18/#19 to 1e-5 Hz.

![spectrum](figures/fig2_spectrum_crowding.png)

**Spectral crowding and selectivity.** The table gives the slowest Gaussian selective pi pulse
that keeps first-order crosstalk below 1e-3.

| | best orientation | fraction of orientations <= 0.5 us | fraction <= 1 us | magic angle |
|---|---|---|---|---|
| 14N | 0.35 us (theta 27 deg) | 5 % | 40 % | unusable (satellites merge) |
| 15N [I] | 0.23 us (theta 0) | 39 % | 73 % | |

- **Exact 12-level pulses** (rotating-wave approximation, all Delta m_S = +-1 lines) at the
  design length:
  - infidelity 3e-5 to 1e-3 after free phase corrections (3.7e-3 at the magic angle);
  - leakage out of the target nuclear manifold <= 2e-7.

  At half the length the error is 1-7 %.
- **For a randomly oriented single molecule** (drop-cast, as in Pinto 2020), a 14N derivative
  needs > 1 us selective pulses in 60 % of cases.

**SU(4) controllability.** Dimension of the dynamical Lie algebra:

| control | dimension | meaning |
|---|---|---|
| one carrier with I/Q, D' = 17.17 MHz | 15 | su(4): arbitrary four-level control |
| one carrier, D' = 0 (magic angle, pristine N@C60) | 3 | su(2): only spin rotations |
| 12 levels, microwave on the 9 allowed lines | 48 | 3 x su(4) + phases: nucleus untouched |
| 12 levels, + forbidden lines (matrix elements 2e-6 to 7e-3) | 144 | u(12) in principle; impractically slow |
| 12 levels, + rf on the ENDOR lines | 144 | u(12) |

**What this means at room temperature.** A general SU(4) needs 6 adjacent two-level
rotations. As 4 parallel layers they take 1.4 us at the best 14N orientation and 2.5-4.9 us
elsewhere; with 15N, 0.9 us. That is 0.12-0.64 of the 7.63 us Hahn T2 and longer than the
2.27 us triple-quantum T2. **Without gate protection, SU(4) errors at 295 K are of order
10-50 % [C, Markovian estimate].**

**Nuclear memory: contradicted.**
- Dimension: a 3-level 14N (or 2-level 15N) cannot hold an arbitrary four-level state. At most
  it holds a qutrit (qubit) subspace.
- Timing: ENDOR pi pulses take 3.2-11.7 us at 3 mT rf and 27-35 us at 1 mT on the
  m_S = +-1/2 lines. The electron T2 at 295 K is 7.6 us.
- Precedent: Brown 2011 stored a **qubit**, at **10 K**.

### 3.2 The six coherences and room-temperature coherence engineering

![coherence](figures/fig3_coherence.png)

**First-order sensitivities of the six coherences.** Field noise couples to Delta m; ZFS noise
couples to Delta(m^2).

| coherence | Delta m | Delta(m^2) | measured T2 at 295 K |
|---|---|---|---|
| -3/2 <-> -1/2 | 1 | -2 | Hahn 7.63 us (transition not stated) |
| -1/2 <-> +1/2 | 1 | 0 | Hahn 7.63 us (transition not stated) |
| +1/2 <-> +3/2 | 1 | 2 | Hahn 7.63 us (transition not stated) |
| -3/2 <-> +1/2 | 2 | -2 | DQ 3.68 us (which DQ pair: not stated) |
| -1/2 <-> +3/2 | 2 | 2 | DQ 3.68 us (which DQ pair: not stated) |
| -3/2 <-> +3/2 | 3 | 0 | 2.27 us (cat, five refocusing pulses) |

**Findings:**
- **Field noise dominates.** The order scaling fits T(k) = T(1) k^-alpha with alpha = 1.05 (DQ)
  and 1.10 (TQ).
  - That fits slow field noise and excludes Markovian field noise (alpha = 2).
  - ZFS noise cannot be dominant: it would spare the Delta(m^2) = 0 cat, which is the
    shortest-lived coherence.
- **Phonon floor.** Population relaxation alone caps the coherences at 50-182 us (rank-1
  operator) or 174-273 us (rank-2), scaled to the measured T1. The CPMG T2 of 38.2 us is
  already within 1.3-7x of it.
- **Clock transitions.**
  - Found only below 2.6 mT (searched to 60 mT; none at X band).
  - Curvature 9-2500 MHz/mT^2; median |df/dD| 0.3-0.4.
  - Unusable for the m_S ququart: they live in hyperfine-mixed bases and cannot coexist with the
    51 mT NV resonance.
  - The best one (2.15 mT, 30.6 MHz, curvature 9 MHz/mT^2, |df/dD| 0.04) is a memory or sensing
    transition.

| intervention | addresses | does not address | expected effect (295 K) |
|---|---|---|---|
| dynamical decoupling (CPMG / XY) | slow field noise | T1, Raman phonons | measured: 7.63 -> 38.2 us; floor 50-273 us |
| purification (fewer paramagnetic by-products; HPLC) | electron-spin bath (if that is the bath) | phonons | unknown: the bath identity is unresolved (U-bath) |
| deuteration (C9D8O, deuterated matrix) | 1H spectral diffusion | electron bath, phonons | unknown at 295 K; Chen attributes the low-T bath to nuclei |
| 12C cage | 13C hyperfine inhomogeneity | dynamics | small (static) |
| rigid host (cocrystal, MOF) | librations: T1 (T^2.2 Raman) and ZFS modulation | field noise | raises the floor; cocrystal T2 at 250 K is 5.47 us (not better yet) |
| field stabilisation (permanent magnet, lock) | drift, T2* (Chen: 10 ppm electromagnet) | intrinsic noise | needed for NV matching (~8 uT tolerance) |
| clock transitions | first-order field noise | ZFS noise; the ququart basis | not applicable at the operating fields |
| gate protection (dynamically corrected gates) | noise during gates | T1 | needed: SU(4) at 0.2-0.6 x T2 |

**Suppressing nuclear-spin noise does not touch the phonon-limited T1. Only a stiffer host or a
lower temperature moves that floor.**

### 3.3 Nonthermal initialisation: NV-assisted dissipative pumping (route A)

**Primitive.** |j>_F |0>_A <-> |j-1>_F |-1>_A, then an NV optical reset, for j = 3, 2, 1. Here
j = 0 is m_S = -3/2 and the field lies along the NV axis.
- **Selection rule.** The pair is energy-matched when the fullerene line equals the NV 0 <-> -1
  line, D_NV - gamma B. That happens near **51 mT**: a level crossing in the lab frame.
- **Coupling.** The S_F^- S_A^- (double-flip) dipolar term provides the matrix element, which
  scales as **sin^2(theta_r)**:
  - it vanishes for an NV-molecule vector along B0;
  - the secular readout coupling vanishes at 54.7 deg;
  - so the geometry must have r roughly perpendicular to B0.
- **Matching fields [C].**
  - Nine conditions (three steps x three 14N manifolds) between 50.30 and 52.10 mT.
  - Tolerance about 8-9 uT, and about 6 K in NV temperature (dD/dT = -74.2 kHz/K).
- **A correction found by the exact check.** The resonance must include the first-order dipolar
  shift J(1 - 3cos^2 theta_r) m_(j-1) of the target state. Without it the j = 1 step transfers
  only 0.84 in the exact 36-level propagation; with it, all steps reach >= 0.995 (tested).
- **Coupling strength.** g = 0.44 / 0.51 / 0.44 MHz for j = 3 / 2 / 1 at 6 nm (r perpendicular
  to B0). It scales as r^-3: 0.11 MHz at 10 nm.
- **Leakage to other nuclear manifolds.** At most 1.5e-5 per step.
- **The NV excited-state anticrossing.** The resonance window coincides with the NV
  excited-state level anticrossing near 51 mT.
  - There, excited-state mixing polarises the NV nitrogen nucleus optically (up to 96 +- 2 %
    reported). That removes the NV hyperfine splitting from the matching condition.
  - Its effect on the NV electron reset polarisation p0 at these exact fields is not quantified
    here. The p0 scan (0.7-1.0) covers it, and X3 measures it (U-eslac).

![pumping](figures/fig4_pumping.png)

**Steady state and time [C].** Population model with:
- reverse pumping from the NV |-1> population left by an imperfect reset;
- fullerene T1 calibrated to the measured slow component;
- quasi-static and Markovian dephasing;
- optical scrambling per reset.

| NV m_S = 0 after reset | P0, no backaction | P0, 3 % scramble per reset | P0, 10 % scramble |
|---|---|---|---|
| 0.80 | 0.86 | 0.81 | 0.72 |
| 0.85 | 0.90 | 0.85 | 0.77 |
| 0.90 | 0.93 | 0.89 | 0.81 |
| 1.00 (ideal-reset baseline, not a resource) | 0.995 | 0.96 | 0.89 |

**Sensitivity of the steady state:**

| variant | P0 | 90 % time | note |
|---|---|---|---|
| base (6 nm) | 0.90 | 18 us | |
| 4 nm | 0.90 | 10 us | |
| 10 nm | 0.81 | 72 us | |
| T2* of 0.5 us (either spin) | 0.88 | 24 us | |
| 10 us field steps | 0.82 | 108 us | |
| rank-2 relaxation | 0.89 | 18 us | |
| all three 14N manifolds pumped in turn | 0.80 | 18 us rounds | 0.65 with 3 % scrambling |

The steady state is set by **reverse pumping** (limit P_j proportional to r^j, r = p_-1/p_0) and
by **backaction**, not by T1.

**Optical backaction ([I] cross-sections: NV 3.1e-17 cm^2; C60 940 M^-1 cm^-1 at 532 nm).**
- **Per reset.** The fullerene absorbs about 0.12 photons for every photon the NV absorbs: 0.6
  / 2.3 / 12 photons for 5 / 20 / 100 NV photons.
- **Requirement.** Keeping scrambling at or below 1-3 % per reset needs a per-photon scrambling
  probability of about 0.003-0.05.
- **Unknown.** No paper reports how a photoexcited C60 cage affects the encapsulated N spin.
- **Destruction.** Pristine N@C60 data are negative (Pinto 2020, Eckardt 2015).

**Nuclear manifolds.** The 14N is unpolarised at 295 K. There are three options:
- pump one manifold, which succeeds in 1/3 of shots unless the nucleus is heralded;
- pump all nine conditions (P0 0.80), with every later gate multiplexed over three manifolds;
- use a 15N label: two manifolds, six conditions.

**Alternative mechanism.** Dressed-state Hartmann-Hahn transfer works at any field using the
secular coupling. Its exchange time is about 1/J_zz, 4.1 us at 6 nm: slower, but it spin-locks
against slow noise.

### 3.4 Four-outcome readout

![readout](figures/fig5_readout.png)

The four readout levels are kept separate:

| level | route | status at 295 K |
|---|---|---|
| repeated population reconstruction (ensemble) | inductive echoes on the three lines | **demonstrated here** (four-level nutation) |
| full state tomography (ensemble) | 15 parameters via selective rotations | **not demonstrated** at 295 K (phase interferometry of one coherence only) |
| single-shot four-outcome, single molecule | NV DEER two-bit phase estimation -> two NV nuclear memories -> repetitive readout | **calc only**: assignment 0.52 (literature components), 0.90 [T] |
| QND | secular coupling conserves m_S (QND for the spin) | **contradicted** in practice: 1e5-1e6 photons per readout reach the fullerene |

**Protocol (physically specified).**
1. **Round 1 (parity bit).** A DEER echo with J_zz tau = 1/2: NV pi/2, wait, simultaneous NV pi
   and fullerene inversion m -> -m, wait, NV pi/2. The NV phase is 2 pi J_zz m tau.
2. **Store bit 1.** Write the outcome into nuclear memory 1.
3. **Round 2 (high bit).** J_zz tau = 1/4, with the phase corrected in the dark by memory 1
   (hyperfine conditional phase).
4. **Store bit 2.** Write the outcome into nuclear memory 2.
5. **Read both memories** by repetitive single-shot readout: 13C F = 96 % in 120 ms at 0.2 T
   (Dréau 2013 [M]).

**Confusion matrix.**
- Literature components: diagonal 0.50-0.54, condition number 3.9. Inputs: NV preparation 0.85,
  NV echo T2 20 us, 30 us writes, F_nuc 0.96, T1 174 us.
- Targets [T]: diagonal 0.89-0.91. Inputs: preparation 0.98, NV T2 100 us, 5 us writes,
  F_nuc 0.99, J_zz 1 MHz.
- The largest single factor is **NV preparation**: alone it takes the targets back to 0.68.

**Time.** About 0.12 s per readout, i.e. 700 x T1. **No mid-circuit measurement; no
error-correction cycle.**

### 3.5 Two ququarts

![pair](figures/fig6_pair.png)

**Full dipolar coupling** (all alphabet terms), 4-level electrons with secular hyperfine,
X band, r perpendicular to B0. CZ_4 by free evolution, t = 1/(4|J_zz|):

| pair | 2 nm | 3 nm | 4 nm | 5 nm | 6 nm | 8 nm |
|---|---|---|---|---|---|---|
| same 14N manifold, same orientation | 0.53 | 0.49 | 0.48 | 0.48 | 0.48 | 0.48 |
| 14N, m_I +1 / -1 | 0.30 | 0.068 | 0.027 | 7.5e-3 | 3.8e-3 | 6.6e-4 |
| 14N / 15N at the same orientation | 0.36 | 0.36 | 0.31 | 0.084 | 0.028 | 4.8e-3 |
| CZ_4 time | 38 ns | 130 ns | 308 ns | 601 ns | 1.04 us | 2.46 us |

**Findings:**
- **The Ising approximation fails for alike pairs.** Their central lines are resonant whatever
  the orientation, and flip-flops give errors of about 0.5. It also fails at the 1-2 nm
  distances of a linked dimer.
- **Addressability window.**
  - Local gates must not resolve the partner splitting 3|J_zz| (at most 10 % of the
    selective-pulse bandwidth [T]).
  - The CZ_4 must take at most 1-5 % of the gate T2.
  - For 14N the window is **closed** with the Hahn or CPMG T2; it opens only at T2 = 200 us [T].
  - For 15N it opens with CPMG-protected gates: J = 0.13-0.15 MHz, about 7 nm.
- **Thermal states.**
  - At X band and 295 K, ||rho - I/16||_2 = 6.2e-4 (W band: 6.0e-3). The separable radius is
    0.0645 (Gurvits-Barnum).
  - No gate sequence changes this distance, so **thermal room-temperature ensembles cannot be
    entangled by any control.**
  - The normalised deviation matrix of NMR-style analyses hides this; the physical density
    matrix does not.
- **|Phi4> from the physical density matrix.**
  - Ideal gates give F = P0^2 exactly (tested).
  - The fidelity witness needs P0 > 0.5 for entanglement and P0 > 0.866 for certified 4D.

**|Phi4> fidelity with realistic errors:**

| scenario | local SU(4) error | F at P0 = 0.9 | F at P0 = 1 | certified 4D possible? |
|---|---|---|---|---|
| room temperature today, 14N, unprotected gates | 0.26 | 0.39 | 0.47 | no |
| 15N label, Hahn T2 | 0.18 | 0.47 | 0.57 | no |
| 15N + gates protected to the CPMG T2 | 0.04 | 0.72 | 0.89 | yes, if P0 >= 0.95 |
| target: 15N, T2 200 us [T] | 0.007 | 0.79 | 0.97 | yes, if P0 >= 0.9 |

**Witness and measurement assumptions.** W = 1/4 - |Phi4><Phi4| detects entanglement;
W_3 = 3/4 - |Phi4><Phi4| certifies Schmidt number 4. Estimating F needs:
- local measurements in the computational and Fourier bases (two bases suffice; Bavaresco 2018);
- a local QFT on each ququart;
- four-outcome readout of both, or population reconstruction over an identically prepared
  ensemble of pairs.

### 3.6 Fair comparison (matched control, initialisation, readout and noise)

| encoding | qubit-equivalent | init P0 | readout assignment (literature / target) | arbitrary in-register gate | gate / T2 | shortest coherence |
|---|---|---|---|---|---|---|
| native ququart, 14N, one manifold | 2 | 0.90 | 0.52 / 0.90 | 1.4 us | 0.18 | 2.27 us (TQ) |
| qubit {-3/2, -1/2} in the same molecule | 1 | 0.90 | 0.77 / 0.96 | 0.35 us | 0.05 | 7.63 us |
| two physical qubits (two molecules, 5 nm) | 2 | 0.81 | 0.59 / 0.92 | 3.2 us | 0.42 | 7.63 us |
| native ququart, 15N [I] | 2 | 0.90 | 0.52 / 0.90 | 0.9 us | 0.12 | 2.27 us |

- **The ququart trades better gate speed for worse readout and coherence.**
  - It runs operations inside its 4-dim space faster than two coupled molecules do.
  - It pays twice at readout (two bits and two rounds) and exposes the 3x faster-dephasing
    triple-quantum coherence.
  - It needs the same pumping as a qubit.
- **No intrinsic computational advantage follows from having four levels.** Scaling beyond one
  register needs the same intermolecular gates (section 3.5).
- **The possible gain is density:** fewer molecules and NV sites per qubit-equivalent.

### 3.7 Routes B and C (calculations)

**Route B: a chromophore as the pumping ancilla.**
- The cycle time is the triplet lifetime tau_T.
- Ancilla polarisation 0.9 with tau_T = 1 us gives P0 = 0.94.
- With tau_T = 46 us (the VO-FP triplet at room temperature) P0 <= 0.68; with 200 us,
  P0 <= 0.49.
- A triplet at 1.5 nm shifts the N lines by about 15 MHz x m_T. Any excitation during
  computation randomises every coherence.

**Route C: photoexcited quartets.**
- The computational window per excitation is 0.43 us (TTM-1Cz-An emission) or 46 us (VO-FP
  triplet).
- ISC-polarised populations give F_max(|Phi4>) = 0.09-0.16 < 1/4 [I populations].

---

## 4. Comparison of the three routes (deliverable 3)

| | A: fullerene-NV hybrid | B: fullerene-chromophore | C: alternative room-temperature quartet |
|---|---|---|---|
| mechanism | NV double-flip at ~51 mT; optical NV reset; NV-mediated readout | photoexcited chromophore triplet polarises the N spin | photoexcited radical-chromophore quartet (or another S = 3/2) |
| demonstrated at room temperature | nothing for N@C60; NV readout of molecular spins only for stable labels elsewhere (Schlipf 2017) | photoinduced polarisation of **excited** quartets (Privitera 2025); fullerene-triplet qutrit (PdP-C60, 2025, temperature unverified) | ODMR and polarisation of photoexcited quartets (Gorgon 2023); SiC V_Si qudit modes (Soltamov 2019) |
| weakest essential dependency | **optical compatibility** of the N spin under NV resets and readout (F-bk, F-phd) | the same, plus chemistry: a diamagnetic, photostable chromophore with tau_T <= ~1 us | no single-molecule readout; mixed initial states; no T2 at 295 K for the quartet |
| best calculated performance | P0 0.86-0.93; readout 0.90 [T]; pair CZ 7e-3 at 5 nm | P0 0.94 if tau_T ~1 us and 0.9 polarisation [I] | gates per window ~9 (0.43 us) to ~900 (46 us) at 50 ns per gate [I] |
| what it changes in the Hamiltonian | NV coupling 0.1-1.7 MHz (r 10-4 nm) shifts the lines by J m_A: must be decoupled or idle in m_S = 0 | a triplet shifts the lines by ~15 MHz x m_T during excitation; a paramagnetic chromophore ground state suppresses the signal (Liu 2012) | not applicable (different spin) |
| verdict | conditional on X1; the only route that keeps the original objective with a plausible readout | conditional on X1 plus a chemistry programme; initialisation only | benchmark; replaces the molecule, not the objective |

**Recommendation.**
- No route is recommended for a processor before X1 measures the weakest essential dependency
  that routes A and B share.
- Route A is the conditional lead because it alone has a specified four-outcome readout.
- Route C stays a mechanism benchmark.
- Decisions D1-D5 are [Reversible].

---

## 5. World model and OODA log (deliverable 4)

![world model](figures/fig7_world_model.png)

**The world model** (`world_model.yaml`) has 103 nodes and 137 typed edges.
- Node types: 18 claims, 19 evidence, 19 calculations, 12 failure modes, 9 subsystems,
  8 assumptions, 8 uncertainties, 5 experiments, 5 decisions.
- Edge types: supports 32, constrains 49, contradicts 14, requires 26, tests 16.
- `scripts/rtq_world_model.py` validates it:
  - types and dangling references;
  - every claim backed by evidence or a calculation;
  - every experiment tests something;
  - every calculation cites a data file;
  - every evidence node cites a source in the matrix;
  - every decision carries a reversibility label.

**The OODA log** (`ooda_log.md`) records nine loops (0-8). Each was opened by new evidence or a
new discriminating calculation. Loop 3 contains one model correction found by the exact
36-level test.

---

## 6. Staged experimental plan with pass/fail criteria (deliverables 6, 7)

Every stage is **[proposed]**. Costs and durations are [T] estimates, not quotes. Any external
collaboration, sample transfer or exchange of non-public information goes first through
confidentiality, IP and export-control review (see section 8).

| stage | objective | measurement | **pass** | **fail -> consequence** |
|---|---|---|---|---|
| **S1 optical compatibility** (X1) | Does the derivative's N spin survive and stay unscrambled under NV-reset-like light at 295 K? | ensemble pulsed EPR with in-situ pulsed laser (532, 594, 637 nm; peak 0.1-1 MW/cm^2, NV-reset duty cycles); pump-probe: laser between preparation and detection | irreversible loss per absorbed photon <= 1e-11 to 1e-10 (survives >= 1e4 cycles of 1e5-1e6 photons [C]); scrambling per absorbed photon <= 0.003-0.05 [C]; no T1 shortening beyond 10 % at the duty cycle | loss or scrambling above threshold at every wavelength -> routes A and B close at 295 K; keep the ensemble testbed; revisit with a different encapsulated spin or cryogenic operation |
| **S2 initialisation** | NV-assisted pumping of one molecule | single molecule on F-terminated diamond (charge stability, E-surf); 51 mT; field step through the 9 conditions; P0 by repeated NV-DEER population reconstruction | P0 >= 0.85 with p0 ~0.85; 90 % in <= 100 us; molecule survives >= 1e5 cycles | P0 at the thermal value -> no transfer (coupling, charge state or quenching); P0 < 0.6 -> backaction above the S1 estimate |
| **S3 single-ququart control and readout** | SU(4) gates and four-outcome readout | oriented ensemble (X2) for gate benchmarking; single-molecule two-bit phase-estimation readout with NV nuclear memories | ensemble: SU(4) RB error <= 5 % (<= 1 % [T]); per-coherence T2 matches alpha ~1; single: assignment >= 0.8 (0.9 [T]) | SU(4) error > 20 % -> needs 15N and protected gates (D4); assignment < 0.6 -> NV preparation (dark reset) is the blocker |
| **S4 coupled pair** | two-ququart entanglement | m_I-detuned (or 14N/15N with orientations chosen against accidental resonance) pair at 5-8 nm; |Phi4> preparation; fidelity witness in two local bases | F > 1/4 (entangled); F > 3/4 (certified 4D) | F <= 1/4 -> diagnose P0 (S2) vs CZ (Ising failure, C5a) vs local gates (S3) |

**Gating.**
- S2 starts only if S1 passes.
- S4 needs S2 P0 >= 0.95 and S3 gates protected to the CPMG T2 or better, otherwise certified 4D
  is impossible [C].
- S3's ensemble part (X2) can run in parallel with S1: it does not depend on optics.

---

## 7. The three highest-value next experiments (deliverable 8)

**1. X1: optical compatibility of N@C60-C9H8O at 295 K.**
- **Why first:** it is the shared weakest dependency of routes A and B, and nothing in the
  literature measures it for the derivative. For pristine N@C60 the evidence is negative.
- **Setup:** ensemble X-band pulsed EPR with optical access (any time-resolved EPR laboratory)
  [proposed].
- **Two quantities:**
  - irreversible spin loss per absorbed photon, vs wavelength, peak intensity and duty cycle;
  - reversible scrambling: polarisation and coherence after a laser pulse inserted between
    preparation and detection.
- **Outcomes:**
  - **pass:** route A's pumping and readout are physically open; go to S2;
  - **fail at 532 nm only:** test 594/637 nm, where the ratio of NV to fullerene absorption
    improves;
  - **fail everywhere:** routes A and B close at 295 K, and the programme becomes the ensemble
    testbed plus the cryogenic island (PR #19).

**2. X2: oriented-ensemble ququart tomography and per-coherence relaxation at 295 K.**
- **What:** aligned or cocrystallised N@C60-C9H8O, multi-tone AWG pulsed EPR.
- **Measurements:**
  - all six coherences: T2*, Hahn and CPMG T2;
  - T1 per transition;
  - four-level tomography;
  - randomized benchmarking of selective gates;
  - a deuterated addend (C9D8O) and a second host, to identify the bath.
- **Why:** it decides the 14N vs 15N choice, the need for gate protection, and whether
  K4f (<= 1 % SU(4) errors) is reachable. It needs no optics.
- **Outcomes:**
  - SU(4) error <= 5 %: the single-ququart rung is credible;
  - T2 ~ T1 floor after deuteration: the bath was nuclear;
  - unchanged: an electron bath or phonons; then host rigidity is the lever.

**3. X3: a single molecule at room temperature on F-terminated diamond.**
- **Method:** NV-DEER, run at the lowest optical duty cycle allowed by S1.
- **Measurements:**
  - survival time and number of NV cycles before signal loss;
  - single-molecule T1, T2 and T2* at 295 K (unknown today);
  - J_zz;
  - then the 51 mT pumping primitive on one step (j = 1, the largest shift).
- **Why:** the smallest single-device experiment that tests the route-A primitive directly. It
  replaces three assumptions (A-p0 in context, U-single, F-surf) with measurements.
- **Outcomes:**
  - P0 rises above thermal: the primitive works; continue to S2;
  - no rise despite a measured J_zz: backaction or charge state; return to X1;
  - signal lost within minutes: confirms F-phd at the single-molecule level.

---

## 8. Missing data and questions for the authors (deliverable 9)

**Collaboration caveat.**
- The preprint's authors are at the National University of Defense Technology (NUDT, Changsha)
  and SCUT.
- NUDT was added to the U.S. Commerce Entity List on 18 Feb 2015 (80 FR 8527; alias added in
  2019, 84 FR 29371). The current status should be checked on the BIS list.
- Asking about published, public results is ordinary scientific correspondence.
- Anything beyond that needs export-control, confidentiality and IP review first: samples,
  non-public data, joint work.

**Chen et al. 2026 (ChemRxiv v1):**
1. Is the Supplementary Information available? We need Figs S4-S10, Note 4, the EasySpin fit
   with linewidth and D/E-strain distributions, and the TGA data.
2. Which transition gave the Hahn T2 of 7.63 us? Please give T2 (and T2*) for each of the four
   transitions measured for T1, and say which T1 (174-273 us) belongs to which.
3. For the double- and triple-quantum times (3.68, 2.27 us): which pairs and which sequence (the
   five refocusing pulses)? Are they echo-type or free-decay times? Were they decoupled?
4. What is the bath behind the CPMG T2 ~ n^0.62 scaling? The sample is called dilute. Was a spin
   count of paramagnetic by-products from implantation done? How does T2 depend on the N@C60
   fraction and on deuteration?
5. The 1.84x / 1.87x sensitivity gains: what are their uncertainties and repeat counts? Were
   sequence length, readout and averaging matched?
6. Was N@C60-C9H8O ever exposed to light (ambient, laser)? Was spin retention measured after
   illumination or heating?
7. How was the ~7e-3 % N@C60-C9H8O fraction determined? Did HPLC enrichment (Yuan 2026) give a
   higher fraction?
8. Were the CS2 solution samples measured at room temperature (T1, T2)?
9. Is 15N2 implantation feasible on the same platform (15N@C60-C9H8O)?
10. Have oriented samples (single crystal, cocrystal, aligned film) of this derivative been
    made?
11. Was the 14N T1 or T2 measured at room temperature (ENDOR)?

**Xiong et al. 2025 (JPCL):**
12. Which C-phase gate results are experimental and which simulated? The SI lists "simulation of
    the C-phase gate". What does 23.5 MHz refer to?
13. What are T1 and T2 at 295 K in the cocrystal?

**Pinto et al. 2020:**
14. What laser power and exposure preceded the 300 K loss? Did the signal return on cooling?
    Was a low-duty-cycle protocol tried?

**Eckardt et al. 2015:**
15. What were the intensities, fluences and decay constants against wavelength and duty cycle?
    What is the quantum yield of loss?

**Data missing anywhere in the literature (the decision-relevant gaps):**
- how a photoexcited C60 cage affects the encapsulated N spin (scrambling per photon);
- the photodestruction yield of N@C60 derivatives at 295 K;
- single-molecule T1 / T2 / T2* at 295 K;
- the T2 of photoexcited quartets at 295 K;
- any executed N@C60-N@C60 gate.

---

## 9. Classification of the essential subsystems (deliverable 10)

| subsystem / capability | classification | evidence or calculation |
|---|---|---|
| molecule stable at 295 K (dark, sealed) | **demonstrated in this system** | Chen 2026 |
| molecule stable under NV-reset / readout light at 295 K | **contradicted by available evidence** (pristine N@C60); untested for the derivative | Pinto 2020, Eckardt 2015, Liu 2011 |
| ensemble EPR / ENDOR spectroscopy at 295 K | **demonstrated in this system** | Chen 2026 |
| selective single-transition control at 295 K | **demonstrated in this system** (ensemble) | Chen 2026 |
| SU(4) controllability | **supported by calculation** | C1c |
| SU(4) gates <= 1 % at 295 K | **proposed** (calculation says not without protection and 15N) | C1e, C2 |
| orientation control | **demonstrated elsewhere** (80 K aligned LC; 250 K cocrystal) | Zhou 2022, Xiong 2025 |
| 14N nuclear memory for the ququart | **contradicted** (3 < 4 levels; rf pi >= T2e) | C1d, Brown 2011 (qubit, 10 K) |
| nonthermal initialisation (NV pumping) | **supported by calculation**, conditional on X1 | C3a-C3c |
| optical initialisation of an S = 3/2 spin at 295 K | **demonstrated elsewhere** (partial: SiC +-1/2 pair; photoexcited quartets) | Soltamov 2019, Gorgon 2023, Privitera 2025 |
| single-molecule detection of N@C60 | **demonstrated elsewhere** (4.7 K only); contradicted at 300 K | Pinto 2020 |
| room-temperature single-shot nuclear readout (readout chain) | **demonstrated elsewhere** (NV 13C, 96 %) | Dréau 2013 |
| four-outcome single-shot readout of the ququart | **supported by calculation** (targets only) | C4a |
| QND / repeatable readout at 295 K | **contradicted** (optical load, 0.12 s) | C4a |
| two-molecule Ising gate (CZ_4) | **supported by calculation** for detuned pairs at >= 5 nm; **contradicted** for alike or close pairs | C5a |
| entanglement from thermal room-temperature ensembles | **contradicted** (separable ball) | C5d |
| certified 4D entanglement at 295 K | **supported by calculation** under targets | C5c |
| error correction / repeated computation at 295 K | **contradicted** (readout 700 x T1) | C4a, F-rot1 |
| chromophore-based initialisation (route B) | **proposed** (shares X1; tau_T <= ~1 us needed) | C6a, Liu 2012 |
| alternative quartet processor (route C) | **demonstrated elsewhere** (ensemble polarisation / ODMR only); not a processor | Gorgon 2023, C6b |

---

## 10. Limitations of this study

- **Sources.**
  - The ChemRxiv SI, the JPCL full text and SI, and the Carbon 2015 and Angew 2012 full texts
    were inaccessible; they are used at the level read.
  - Literature constants such as the NV cross-section, C60 absorption and NV polarisation enter
    as labelled ranges.
- **Simplifications of the population and readout models:**
  - Markovian dephasing with alpha = 1, fitted to the echo data;
  - generic rank-1 / rank-2 relaxation operators;
  - point dipoles;
  - no NV charge dynamics;
  - no spectral diffusion during pumping.

  The exchange step and the Ising gate were cross-checked against exact propagation. The
  readout model was not.
- **Gate errors.** "SU(4) error" estimates are Markovian t/T2 scalings, not optimal-control
  results. Dynamically corrected gates could do better. X2 measures this.
- **Separability.** The separable-ball argument proves that thermal states are separable. It is
  only a necessary condition for pumped states; the fidelity witness is the operational test.
