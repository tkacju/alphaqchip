# Deliverable A: failure map

Date: 2026-10-12. Branch `architecture-breakthrough`. Every number is traceable to a file in
`docs/arch_program/data/` or to an evidence record in `configs/evidence/`.

## How to read this map

Every number carries a tag:

- **[M]** measured, with the reference;
- **[T]** declared transfer between isotopes or hosts;
- **[C]** computed here (script named);
- **[A]** assumption;
- **[H]** hypothesis: unmeasured, with the test that would decide it.

## Starting point (reproduced, Phase 1)

| quantity | value | tag |
|---|---|---|
| R4 strict Lambda bound | 1.43 | [C] `phase1_audit.json`, reproduces PR #10 |
| N@C60-C9H8O, 250 K, Hahn idle | 0.61 (Orbach law) / 0.66 (measured Raman law) | [C] |
| the same at 295 / 300 K | 0.40 / 0.39 | [C] |
| the same with CPMG idle coherence (38.2 us) | 1.32 | [C] what-if |
| Hahn T2 needed for Lambda = 1 | 15-20 us at 250 K, 25-30 us at 295 K | [C] |
| isotope 14N vs 15N | the bound is isotope-blind (same 0.61) | [C] |
| temperature law | Orbach (32 meV) is ~6 % conservative vs the measured Raman T^2.2 | [C] |
| derivative constants | D 17.17, E 0.39, A(14N) 15.86 MHz; T1 174-273 us; T2 Hahn 7.63, CPMG 38.2, DQ 3.68, TQ 2.27 us (295 K) | [M] Chen et al. 2026 (preprint) |

The audit found no undeclared transfer in the 0.61 result. It also settles where the commonly
quoted "15-20 us" target applies: only at R4's 250 K operating point, never at 295-300 K.

## Failure modes, ranked by how much they block

### F1. Readout time against electron T1: the room-temperature blocker

- **What fails.** Reading one molecular spin through an NV takes:
  - >= 1.1 ms for non-resonant optical readout, with an optimistic 0.3 photons per shot and
    0.5 % error;
  - 2.2 ms through a nitrogen QND chain;
  - 0.2-0.3 ms for resonant readout with a majority vote, which works only at <= 10 K.

  [C] `stage1.json` readout routes, `stage2.json` section 5.
- **Electron T1 by temperature:**
  - 174 us at 295 K [M];
  - 250 us at 250 K, 3.3 ms at 77 K and 56 ms at 20 K, from the measured laws (T^2.2 above
    20 K, T^1.3 below);
  - 0.34 s at 5 K [M].
- **Consequences:**
  - Direct readout needs T1 >= t_read / eps (about 0.22 s), so it works only at T <= ~7 K.
  - Storing the data in the molecule's own 14N during readout is bounded by the electron T1:
    one electron flip shifts the nitrogen by A = 15.86 MHz, so T2n <= T1e [C]. That needs
    T1e >> t_read, i.e. T <= ~10 K.
- **Size of the gap at 300 K.** Readout would have to be about 1000x faster (<= 1 us). No known
  single-spin readout of N@C60 comes close.
- **Affected:** every architecture at 20-300 K. Discovery engine: no feasible design at
  20, 77, 150, 250 or 300 K [C] `pareto.md`.

### F2. Photostability of N@C60 under NV readout light at 300 K (measured)

- **What fails.** A single N@C60 was detected through an NV at 4.7 K, and the signal was
  stable for weeks. At 300 K under the readout laser, all N@C60 features vanished, consistent
  with earlier room-temperature attempts. [M] Pinto et al., Nat. Commun. 11, 6405 (2020);
  records `nc60.single.nv_deer.4K` and `nc60.single.rt_laser_loss`.
- **Effect.** Every laser-based NV readout route is rejected at 295-300 K, independently of F1.
  At 77-250 K the effect is unmeasured [H] (test M4c).

### F3. Spectral crowding of dense 2D arrays

- **What fails.** A coupled pair can be gated only if the two spins differ in frequency, and
  every coupling above the per-round tolerance must sit between different classes.
- **Class counts** [C] `stage1.json` family A:
  - with the 5 K resonant readout round: 122-3998 classes (12-450 GHz of spectrum) at 30-3 nm
    pitch;
  - even with an ideal 1 us readout: 260-310 classes.
- **Natural class sources** of the N@C60 central transition [C] `stage2.md` section 1:
  - only the nitrogen manifolds shift it. Orientation does not, to first order, and g is
    isotropic;
  - 14N: the m_I = +-1 centrals sit 2.62 MHz from satellites of the other manifold, so
    m_I = 0 is the only clean class;
  - 15N [T]: two classes, 12.1 MHz gaps;
  - mixed 14N(m_I = 0) + 15N: three classes, 11.1 MHz gaps.
- **Affected:** family A (all 2,800 points rejected).

### F4. The S = 3/2 isotropic exchange survives global decoupling

- **What fails.** The like-spin coupling projected onto the central transition has an isotropic
  part, -(T/4) s.s. It commutes with every collective rotation, so WAHUHA and MREV leave a
  residual of ~0.5-0.6 [C] `decoupling.py`.
- **Spin-1/2 would decouple** (residual ~1e-3 at T Tc = 0.1) but at a cost [C]:
  - Rabi >= 33 J_nn (509 MHz at 1.5 nm, 64 MHz at 3 nm);
  - CZ 3x slower;
  - with a realistic 0.3 ms readout round, still 101 classes.
- **Affected:** family E.

### F5. Two-molecule gates: satellite leakage, flip-flops and the slow bath

Exact 16-level simulation [C] `stage2.md` section 2:

- **Noise-free CZ** (field normal to the plane, mixed-isotope classes): fails at 3 nm (1.2e-2,
  with 6e-3 leakage); 1.5e-3 at 4 nm; 4.6e-4 at 5 nm.
- **With the 5 K deuterated bath** (12.6 kHz rms, quasi-static): 2.3e-3 at 4 nm, 3.9e-3 at
  5 nm, 1.0e-2 at 6 nm.
- **With the measured 295 K bath** (124 kHz rms): 0.08-0.46, so free-evolution gates fail.
- **Echo variant:** echo pulses at the class-limited Rabi frequency give 9-20 % error.

Room-temperature gates therefore need both a quieter bath and faster selective control.
Affected: families B and C at all temperatures; fatal at 250-300 K with the measured coherence.

### F6. Readout back-action from shared NV hubs

- **What fails.** Under resonant readout the NV flips about every 8 us [M] (Robledo et al.,
  Nature 477, 574 (2011)). Every data spin coupled to it by more than ~20 kHz dephases [C].
- **What does not save it.** A magic-angle placement hides one NV-molecule pair, but not a 2D
  layout with several NVs. The search exploited exactly this until the rule used the
  worst-case angle (regression test).
- **What helps.** The data must sit in nuclear storage. The simulated nitrogen frequency shift
  from an NV flip is about 1e-3 rad per dwell [C].

### F7. No native modular link

- **What fails.** A dipolar CZ between islands 10-25 nm apart [C] `stage1.json`:
  - 0.9 % error at 10 nm even with the 5 K deuterated coherence;
  - 3-14 % or worse beyond 10 nm.
- **Consequence.** Scaling beyond one island needs another interconnect. Photonic NV links exist
  only at low temperature, with low rates (F = 0.73, about one event per 10 minutes) [M]
  (Bernien et al. 2013).

### F8. Crosstalk isolation of idle molecules in 2D (open)

- **What nuclear storage solves.** It removes the dephasing and the electron Z Z of parked
  molecules.
- **What it leaves open:**
  - class-selective microwave pulses still act on parked molecules of the same class;
  - shelving the parked electron in |+-3/2> opens a resonant flip-flop with an active
    neighbour's |+-1/2> component.
- **Status.** No scheme has been simulated yet. Stage 3 bounds the sensitivity [C]
  `stage3.md`: residual Z Z of 1e-4 per pair per round gives Lambda 2.4-2.7; 1e-3 gives 2.05.

### F9. NV as the QEC ancilla

- **What fails.** Resonant single-shot NV readout errs 6.8 % [M] (Robledo 2011). As the ancilla
  measurement, this gives a surface-code Lambda(5->7) of 1.2 [C] `stage3.md`.
- **Requirement.** The NV readout would have to reach >= 99.5 %. That is beyond the evidence
  database.
- **Affected:** family C (all 621 points rejected).

### F10. Room-temperature coherence even with an ideal readout

- **Measured species:** the bath of 84-124 kHz rms kills free-evolution gates (F5).
- **Deuterated + purified what-if** (2H bath only), with an idealised 1 us error-free readout
  [C, what-if] `stage3.md`:
  - surface-code Lambda(5->7) of 1.7 at 300 K and 2.3 at 250 K;
  - both readout assumptions are themselves blocked by F1 and F2.

### F11. A contradiction in the temperature dependence of T2

- **The tension.** The preprint states that above 20 K T2 follows T1. Read literally, Hahn T2
  at 77 K would be 146 us. Our CCE puts the proton-bath bound at 16.7 us (7.8-24.6 us across
  structures) [C].
- **What it means.** Either the model solid overstates the proton bath, or the statement holds
  only over a limited range.
- **Handling.** Kept as the "T1-tracking" upper bracket [H]. Decided by T2(T) data at
  20-150 K (M1).

### F12. Declared transfers that still need measurement

- **A(15N) = 22.25 MHz** of the derivative, from the nuclear-moment ratio [T]. The hyperfine
  anomaly is below 1e-3, but the value is unmeasured.
- **CCE coherence of a deuterated derivative.** The model solid is not a measured structure
  [A]. Its sensitivity is ±10 % in proton distances, which moves the Hahn T2 from 7.8 to
  24.6 us.

## Which assumptions to abandon, and which to keep

| abandon | why |
|---|---|
| room-temperature (and 250 K) QEC with N@C60 electron qubits | F1 (readout x T1) and F2 (measured photodegradation at 300 K) |
| laser-based NV readout of N@C60 at 300 K | F2, measured |
| "Hahn T2 of 15-20 us is the target" | it is R4-specific at 250 K, and other blockers dominate |
| uniform frequency-addressed S = 3/2 arrays | F3: 100-4000 classes |
| global decoupling of S = 3/2 qubits | F4: the isotropic exchange is invariant |
| echo-based CZ at the class-limited Rabi frequency | F5: 9-20 % |
| NV as the QEC ancilla at 93 % readout | F9 |
| dipolar inter-island links (>= 10 nm) | F7 |
| R4 as a device design | it fails the level-structure, crowding, frequency-plan and device-QEC screens (PRs #10-#12) |

| keep | why |
|---|---|
| S = 3/2 central-transition qubits at 4-5 nm | simulated CZ coherent error 4.6e-4 to 1.5e-3 |
| the molecule's own 14N as a memory during readout | turns Lambda 1.07 into 2.4-3.4 at 5 K [C] |
| mixed-isotope (14N m_I = 0 + 15N) or prepared-14N classes | 2-3 clean classes, 11-18 MHz gaps |
| resonant NV readout at <= 10 K with majority voting | 0.5 % in about 0.2-0.3 ms |
| free-evolution CZ with virtual Z, plus slow-bath frequency tracking | the bath correlation time is 10 ms or longer at 5 K |
| chemistry levers: deuteration, byproduct removal, orientation | each is a cheap experiment with a decisive prediction |
| GRAPE, but only for clusters whose classes are all distinct | the Lie dimension is full (63 of 63) and the CZ reaches 2e-4 |
