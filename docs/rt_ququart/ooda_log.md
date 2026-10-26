# OODA decision log: the room-temperature ququart question (2026-10-20)

**Format.**
- Node IDs refer to `world_model.yaml` (figure: `figures/fig7_world_model.png`).
- Every loop was opened by new evidence or by a new discriminating calculation. No loop repeats
  an earlier one.
- Laboratory actions are **proposed**: no measurement exists for this project.

| loop | trigger | decision-relevant result | world-model change |
|---|---|---|---|
| 0 | corpus | room-temperature evidence is ensemble only; one group supplies all derivative data | K1, K2, K3 demonstrated; K1o contradicted |
| 1 | 12-level model | SU(4) controllable only because of the ZFS; gates 1.4-4.9 us; no nuclear memory | K4 calc; K4f open; KN contradicted |
| 2 | coherence fit | slow field noise dominates; phonon floor 50-273 us; clock transitions unusable | K4f stays unsupported at 295 K |
| 3 | pumping model + exact check | P0 ~0.9 if backaction is negligible; the resonance needs the J m shift | K5i calc (conditional); X1 = weakest dependency |
| 4 | readout model | assignment 0.52 (literature) / 0.90 (targets); 0.12 s readout | K5r calc (target); K5q, K7 contradicted |
| 5 | full dipolar pair | Ising fails for alike pairs; thermal states provably separable | K6 contradicted; K6p calc (target) |
| 6 | routes B, C | B shares A's optical dependency; C starts too mixed | KB proposed; KC elsewhere, not a processor |
| 7 | matched comparison | no intrinsic four-level advantage | KA contradicted |
| 8 | synthesis | no processor; one justified demonstrator; X1 first | D1-D5 |

---

## Loop 0: corpus and framing

**Observe.**
- The strongest evidence is the supplied ChemRxiv text (Chen et al. 2026, v1, not peer
  reviewed; SI missing). It reports, for a powder at 295 K and X band:
  - T1 = 174-273 us;
  - Hahn T2 = 7.63 us, CPMG 38.2 us;
  - double-quantum T2 = 3.68 us, triple-quantum T2 = 2.27 us;
  - four-level nutation and a cat state in one m_I manifold;
  - thermal initialisation only.
- The only room-temperature single-molecule attempt, on pristine N@C60 (Pinto 2020), is
  negative: the signal vanishes under the readout laser.

**Orient.**
- Every room-temperature positive is ensemble spectroscopy or control of the thermal state.
- Initialisation, single-device readout, entanglement and QEC have no room-temperature evidence
  for this molecule.
- Chen 2026, Xiong 2025, Zhou 2022 and Fu 2022 share authors. They are correlated evidence, not
  independent replication.
- The ChemRxiv SI, the JPCL full text and SI, the Carbon 2015 full text and the Angew 2012 full
  text are inaccessible. They are recorded at the level actually read.

**Decide.** First build the full 12-level model. Every later loop needs it, and it decides what
"full coherent control over the four-level manifold" can mean.

**Act.** Retrieved and read 10 full texts (one of them a secondary description of a
paywalled paper), the supplied text and 12 abstracts; built `evidence_matrix.yaml`.

**Update.**
- K1, K2, K3 and KS are demonstrated here (ensemble, preprint).
- K1o (optical stability) is contradicted for pristine N@C60 and untested for the derivative.
- Absences recorded:
  - the cage-triplet / N-spin interaction;
  - room-temperature single-molecule readout;
  - any executed N@C60-N@C60 gate.

## Loop 1: 12-level spin and control model

**Observe.**
- Measured g, D, E and A on the derivative.
- ENDOR lines at 6.8 / 9.0 / 22.8 / 24.9 MHz.
- In the powder the nine lines overlap; an aligned liquid crystal resolves them at 80 K
  (Zhou 2022).

**Orient.** Three open questions:
1. Is SU(4) reachable, or only spin rotations?
2. How long must selective pulses be at room temperature?
3. Can the 14N nucleus serve as a memory?

**Decide.** Compute the exact spectrum against field direction, the Lie algebra, exact
selective pulses, and nuclear-memory timing (calculations C1a-C1e).

**Act.** `scripts/rtq_spin_model.py` -> `data/spin_model.json`.

**Update.**
- **The model is validated.** The computed ENDOR lines (6.82 / 9.03 / 22.69 / 24.85 MHz) match
  the measured values within 0.1 MHz. At theta = 0 the model equals the earlier validated island
  model to 1e-5 Hz.
- **SU(4) controllability.** A single carrier gives su(4) (dimension 15) only because D is
  nonzero; with D' = 0 (magic angle, pristine N@C60) it gives su(2) (dimension 3), i.e. spin
  rotations only.
- **Microwaves alone cannot reach the nucleus.** Microwave-only control of the 12 levels gives
  48 = 3 x su(4) + phases; with rf it gives 144 = u(12). Driving the forbidden lines would work
  in principle but is 1e3-1e6 times weaker.
- **Crowding.**
  - 14N: the slowest Gaussian selective pi takes 0.35 us at the best orientation (theta 27 deg)
    and 0.6-1.2 us elsewhere; only 40 % of orientations stay at or below 1 us.
  - 15N: 0.23 us at the best orientation; 73 % of orientations at or below 1 us.
  - The exact 12-level pulses confirm that the first-order design meets the 1e-3 target with
    margin (3e-5 to 5e-5 infidelity).
- **SU(4) gate time.** 1.4-4.9 us, i.e. 0.18-0.64 of the Hahn T2 and longer than the
  triple-quantum T2. K4 is supported by calculation; K4f (errors <= 1 %) is not.
- **No nuclear memory.**
  - 3 nuclear levels < 4.
  - An rf pi pulse takes 3.2-11.7 us at 3 mT and 27-35 us at 1 mT on the m_S = +-1/2 lines,
    against an electron T2 of 7.6 us.
  - KN is contradicted.

## Loop 2: coherence at 295 K

**Observe.** Single-, double- and triple-quantum times of 7.63 / 3.68 / 2.27 us; CPMG T2
scales as n^0.62; T1 = 174-273 us.

**Orient.** Three questions:
1. Which noise dominates: field noise, ZFS noise or phonons?
2. What can decoupling, deuteration or clock transitions buy?
3. Where is the floor?

**Decide.** Fit the order scaling; compute the population-relaxation floor under two relaxation
operators; search for clock transitions (C2a-C2c).

**Act.** `rtq_spin_model.py`, `rtq_routes_compare.py`.

**Update.**
- **Field noise dominates.**
  - The order exponents are alpha = 1.05 (double quantum) and 1.10 (triple quantum). That fits
    slow field noise (alpha = 1) and excludes Markovian field noise (alpha = 2).
  - ZFS noise would spare the Delta(m^2) = 0 cat, which is the shortest-lived coherence; ZFS
    noise is therefore not dominant.
- **Phonon floor.** 50-182 us (rank-1 operator) or 174-273 us (rank-2). Decoupling can gain at
  most about 1.3-7x beyond the measured CPMG value.
- **Clock transitions are unusable here.**
  - They exist only below 2.6 mT (up to 60 mT searched).
  - Their curvature is 9-2500 MHz/mT^2, and the median |df/dD| is 0.3-0.4.
  - They sit in hyperfine-mixed bases and cannot coexist with the 51 mT NV resonance or with
    X-band selectivity.
- K4f stays unsupported at 295 K.

## Loop 3: nonthermal initialisation (route A)

**Observe.**
- Thermal polarisation is 1.5e-3.
- NV optical reset at room temperature leaves about 80-90 % in m_S = 0.
- Pinto's 300 K signal loss.

**Orient.** Route A's first essential dependency: is the primitive allowed, what does it need,
and what limits the steady state?

**Decide.** Selection rules, matching fields and couplings; a population model with reverse
pumping, T1, dephasing and backaction; a photon budget (C3a-C3c).

**Act.** `ququart_nv.py`, `rtq_route_a.py`.

**Update 1.**
- **The primitive is allowed.** The S_F^- S_A^- (double-flip) dipolar term is energy-conserving
  near 51 mT and scales as sin^2(theta_r).
- **Nine resonance conditions**, between 50.3 and 52.1 mT.
- **Coupling.** g = 0.44-0.51 MHz at 6 nm.
- **Steady state.**
  - P0 = 0.86-0.93 for NV polarisation 0.8-0.9 with no backaction (90 % reached in ~18 us);
    0.80 when all three 14N manifolds are pumped.
  - With 10 % scrambling per reset, P0 = 0.72-0.81.
- **Photon load.** The fullerene absorbs 0.6-12 photons per NV reset ([I] cross-sections).

**New discriminating calculation (exact 36-level propagation).**
- With the matching field from uncoupled energies, the j = 1 step transferred only 0.84.
- Cause: the target state carries a first-order dipolar shift J(1 - 3cos^2 theta_r) m_(j-1) of
  0.12-0.36 MHz, comparable to g.
- With the shift included (field corrections of -2 to +6 uT), all three steps reach >= 0.995.
- The resonance condition was corrected; the population results were unchanged because the
  model already assumed resonance.

**Update 2.**
- K5i is supported by calculation, conditional on U-bk.
- **The weakest essential dependency of route A is optical compatibility:**
  - F-bk (backaction);
  - F-phd (photodestruction).

  Calculation cannot settle it, so the decision goes to X1.

## Loop 4: four-outcome readout

**Observe.**
- Room-temperature 13C single-shot readout: F = 96 % in 120 ms (Dréau 2013).
- 14N readout: 83 %.
- No room-temperature fullerene readout exists.

**Orient.** Keep apart:
- population reconstruction;
- tomography;
- single-shot four-outcome discrimination;
- QND.

What limits each?

**Decide.** Model two-bit phase estimation with nuclear memories and a dark extraction; compute
the confusion matrix and the one-at-a-time sensitivities (C4a).

**Act.** `rtq_route_a.py`.

**Update.**
- **Assignment fidelity:** 0.52 with literature components (condition number 3.9); 0.90 with
  targets.
- **What limits it.** The largest single factor is NV preparation. Next come the nuclear write
  time and the nuclear readout fidelity.
- **Time and photon load.**
  - Readout takes about 0.12 s, about 700 x T1, so mid-circuit measurement is impossible.
  - The fullerene absorbs 1e5-1e6 photons per readout, so the measurement is destructive, not
    QND.
- **Status.**
  - Population reconstruction and tomography need repeated cycles; their photon budget is
    the X1 question.
  - K5r is supported only with target components; K5q and K7 are contradicted.

## Loop 5: two ququarts

**Observe.**
- N@C60 dimers have been synthesised and their coupling measured by cw-EPR, with no gate
  (Farrington 2012).
- A 14N/15N heteropair has been proposed (Plant 2013).

**Orient.** Is the Ising picture valid? Can the physical density matrix carry certified
four-dimensional entanglement at 295 K?

**Decide.** Free-evolution CZ_4 under the full dipolar Hamiltonian; an addressability window;
|Phi4> from the physical rho; the separable ball (C5a-C5d).

**Act.** `ququart_pair.py`, `rtq_pair.py`.

**Update.**
- **Alike pairs fail at every distance.** Same-manifold pairs have a CZ_4 error of about 0.5
  because their central lines are resonant.
- **Detuned pairs work only when far apart.**
  - m_I = +1 / -1 pairs: CZ_4 error 0.30 at 2 nm, 0.027 at 4 nm, 7.5e-3 at 5 nm, 6.6e-4 at 8 nm.
  - The 14N/15N heteropair at the same orientation has an accidental 1.4 MHz near-resonance.
- **The addressability window is closed for 14N at today's T2.** It opens for 15N with
  CPMG-protected gates (J = 0.13-0.15 MHz).
- **Thermal states can never be entangled.** At X band and 295 K, ||rho - I/16||_2 = 6e-4,
  against a separable radius of 0.0645 that no gate can change. K6 is contradicted.
- **Certified 4D entanglement** (F > 3/4) needs a 15N label, CPMG-protected gates and
  P0 >= 0.95. With today's 14N parameters F <= 0.47. K6p is supported only under targets.

## Loop 6: routes B and C, and benchmarks

**Observe.**
- Photoexcited quartets show room-temperature polarisation and ODMR (Gorgon 2023,
  Privitera 2025); a photoexcited triplet shows room-temperature ODMR Rabi (Mena 2024).
- An S = 3/2 crystal defect shows room-temperature qudit modes (SiC; Soltamov 2019).
- A paramagnetic partner suppresses the N@C60 signal (Liu 2012).
- An exohedral adduct lowers photostability (Liu 2011).
- An ambient-stable organic quartet ground state exists (triangulene, 2026).

**Orient.**
- Can a chromophore initialise the encapsulated spin without damage?
- Can an alternative quartet deliver what the fullerene cannot, without silently replacing the
  objective?

**Decide.** Route B: pumping against the triplet lifetime. Route C: the best |Phi4> fidelity
reachable from ISC-polarised states, and the computational window (C6a, C6b).

**Act.** `rtq_routes_compare.py`.

**Update.**
- **Route B.**
  - P0 = 0.94 needs a tau_T of about 1 us and 0.9 ancilla polarisation; 46 us triplets give at
    most 0.68.
  - A triplet shifts the lines by about 15 MHz x m_T, so excitation is compatible with
    initialisation only.
  - It shares route A's photostability dependency and adds chemistry.
- **Route C.**
  - Computational windows are 0.43-46 us.
  - ISC-polarised states give F_max = 0.09-0.16, below 1/4, so no fidelity-witness entanglement
    without purification.
  - Readout is ensemble ODMR only.
- KC is demonstrated elsewhere; neither route is a processor today.

## Loop 7: fair comparison

**Observe.** The loop 1-5 outputs.

**Orient.** Does a native ququart beat a qubit in the same molecule, or two molecules?

**Decide.** A matched-resource table (C7).

**Act.** `rtq_routes_compare.py`.

**Update.**
- **In-register operations are faster on the ququart.** An arbitrary operation in the 4-dim
  space takes 1.4 us, against 3.2 us for two molecules joined by a 5 nm CZ.
- **Everything else is worse.**
  - Readout assignment: 0.52 for the ququart, 0.77 for a one-bit qubit, 0.59 for two molecules
    (literature components).
  - Exposure to the 2.27 us triple-quantum coherence.
  - Initialisation is no cheaper.
- KA (an intrinsic computational advantage) is contradicted.

## Loop 8: synthesis

**Observe.** Route A's and route B's weakest essential dependency is optical compatibility
(F-bk, F-phd). It is untested for the derivative and negative for pristine N@C60.

**Orient.** No route can be recommended before that dependency has been measured. The
calculations fix what X1 must show:
- scrambling per absorbed photon below about 0.003-0.05, depending on the photons per reset;
- a per-cycle destruction probability far below 1e-4.

**Decide.**
- D1: no room-temperature processor claim; the justified demonstrator is an ensemble four-level
  testbed.
- D2: route A stays conditional on X1.
- D3: route C serves as a benchmark only.
- D4: request the 15N derivative and oriented samples.
- D5: stage order X1 -> X2 -> X3 -> X5.

All five are [Reversible].

**Act.** The staged plan with pass/fail criteria, the top three experiments, and the questions
for the authors (README sections 5-7).

**Update.**
- The subsystem classification is final (README section 9).
- The automatic second-opinion pass added U-eslac. The route-A resonance (50.3-52.1 mT) coincides
  with the NV excited-state anticrossing near 51 mT:
  - the NV nitrogen nucleus is optically polarised there, which helps by removing the NV
    hyperfine splitting;
  - the effect on the NV electron reset p0 is not quantified; the p0 scan covers it and X3
    measures it.
