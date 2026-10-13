# Critical audit (Phase IV)

Date: 2026-10-13.

**Scope:**
- Task 1: the molecular leakage repair, its flag reset and its readout schedule;
- the Phase III results that Tasks 2, 3 and 5 overturned.

**Tags:**
- **[V]** verified measurement (cited);
- **[D]** derived;
- **[N]** numerical result of this phase (data file named);
- **[A]** assumption;
- **[—]** missing evidence.

**Data:**
- `docs/phase4/data/flag_channel.json`;
- `island_repair_G0-G7.json` (merged in `island_repair.json`);
- `nv_control*.json`;
- `independent_qec.json`;
- `e1.json`;
- `m4a.json`.

## 1. Summary of what changed

| Phase III statement | Phase IV finding | status |
|---|---|---|
| The repair induces <= 2e-4 leakage and <= 2e-4 infidelity | Both numbers assume a flag that starts perfectly reset. A residual flag inverts the operation. With the literature NV initialisation (0.3 % error) or the simulated molecular reset (0.17 %), the induced leakage is ~10x larger [N] | corrected |
| The qubit infidelity per repair is 3e-5 to 2e-4 | The random quasi-static phase was calibrated out separately for each noise realisation, which no experiment can do. Against the noise-free phase, the infidelity is 13.4 % without an echo [N] and 3e-4 with the echo this phase adds | corrected |
| The flag is reset in 5 us | No mechanism was specified for the molecular flag, and none is demonstrated [—]. An NV-mediated reset is physically specified and simulated here: 8.9 us, 2.8 % failure from flagged, 0.17 % from reference [N] | replaced |
| The island keeps Lambda ~ 1.9-2.0 (d = 5-9) with the repair | Under the complete channel: Lambda 1.3-1.7. eps_L(9) reaches 0.76-0.85 of the matched one-nitrogen memory only for the best protocol, model-internal [N] | weakened |
| Averaging the repair into every round is adequate | Confirmed within statistics for k = 1, 2. Slightly pessimistic at k = 4 [N] | confirmed |
| The CNOT_e->pair (CROT + RF UROT) costs >= 4.4 % at 300 K, dominated by T1 | The construction is coherently wrong for every symmetric pair: the members' DD axes differ by their hyperfine azimuth difference, and a common-axis RF pulse cannot match both. Process fidelity 0.28-0.88 with ideal pulses and no T1 [N] | corrected |
| [[5,1,3]] needs dA for Z_L | Not true. The azimuth difference breaks the exchange symmetry. Two DD-only CNOTs and two RF pi pulses give controlled-Z_L(4 dphi), as predicted [N] | corrected |
| 77 K: phase-flip code within 10 % of the best memory | With the corrected gates and the exact readout channel, Q/U = 12 (0.5 T) and 2.6 (1 T) even with no T1 [N] | refuted |
| E1 pair/single ratio 0.0079 | The protection is state-dependent. The two members' leakage amplitudes interfere, giving a dark ZQ phase (leakage ~1e-9 per block) and a bright one (2x the mean). Ratio 0.009-0.011 or 0.029-0.035 depending on the exposure protocol and phase [N] | refined |
| Lambda 3->5 ~ 5, "pre-asymptotic" | A decoder artefact. The correlated ZZ channel makes two parallel boundary edges with different observables at d = 3, and pymatching's merge kept the wrong one. Without ZZ, or with the independent simulator, Lambda 3->5 ~ 2.5-2.7 (base noise) [N]. The d = 3 points of this phase's own Stim-based island tables carry the same artefact; only Lambda 5->7 and 7->9 are used | artefact |
| M4a has the highest information per euro (~8) | That used P(stop) ~ 0.4 [A] and ignored a published measurement: 15N T2n = 135 +- 13 ms at 10 K in 15N@C60 (Brown 2011 [V]), already in the repository's evidence library. With a stated prior for the derivative, ~1.5 EUR per EUR (sensitivity 6e-5 to 23) [N] | corrected |

## 2. Task 1: the eight questions

### 2.1 What physical process resets the molecular flag?

**Phase III.** No process was specified for the island:
- `scripts/phase3_island_lru.py` charges `t_coherent + 5 us` per sub-layer to both flag types;
- the module docstring says the molecular flag gets "a measurement-based reset", which takes
  the 206 us readout;
- the 206 us flag readout is skipped in the island.

**Physical options** (all treated explicitly in this phase):

| option | mechanism | duration | error | evidence |
|---|---|---|---|---|
| NV flag, optical | resonant pumping into m_s = 0, then a pi pulse to -1 | ~2 us + pulse | 0.3 % initialisation error | [V] Robledo 2011 (8.6 K, post-selected on charge and resonance) |
| Molecular flag, NV-mediated (Protocol A) | NV initialised to 0; selective NV pi conditioned on the flag being flagged; selective flag pi conditioned on the NV in -1; NV optical repump | 8.9 us | flagged -> reference 0.972 (0.938-0.992 for NV noise 80-20 kHz); reference -> flagged 1.65e-3 (0.66-5.2e-3 for NV initialisation 0.1-1 %) | [N] exact few-body dynamics; [—] never demonstrated |
| Molecular flag, measurement-based (Protocol B) | the ancilla's NV reads the flag (majority readout), then a conditional pi | 206 us | 0.49 % per readout | [N] Phase II readout audit (a model) |
| Thermal relaxation | lattice | ~ T1e (s) | polarisation tanh(h nu / 2kT) ~ 5 % at X-band and 5 K | [D] not a reset |

### 2.2 Is a 5 us molecular reset experimentally supported?

**No [—].**
- No experiment has initialised, reset or coherently controlled a single N@C60 electron spin.
- Pinto et al. 2020 detected a single N@C60 with an NV (DEER, 4.7 K). That is sensing, not a
  gate.
- The NV-mediated reset of section 2.1 is physically specified. Its duration (8.9 us) is close
  to 5 us, but it depends on:
  - J ~ 0.8 MHz at 4 nm [A];
  - spectrally resolved NV lines [A];
  - NV noise <= 50 kHz [A].

### 2.3 Without a measurement, can the channel still reduce leakage deterministically?

**Yes, in principle [D, N].**
- The repair is coherently conditioned on the flag. The flag absorbs the which-branch
  information, and a dissipative flag reset makes the target channel CPTP and
  leakage-reducing, with no outcome used.
- The price: the repaired target returns in a random computational state at an unknown
  location (an unheralded error, not an erasure).
- Exact repeated cycles confirm a bounded stationary leaked fraction (section 2.7).

### 2.4 Where does the entropy leave?

**Protocol A:** through the NV's optical cycle (637 nm zero-phonon line plus phonon
sideband), a few photons per reset. The molecular flag's bit is first copied into the NV and
then pumped away.

**Protocol B:** into the classical record, then the NV repump.

**Energy:**
- The dissipated energy is negligible (eV-scale per reset) [D].
- The resonant light reaching the molecules is the risk. The C60 absorption onset lies near the
  NV's red excitation, so spectator back-action on molecules is a requirement to measure, not a
  number [—].

### 2.5 What is the residual flag state after each repair?

| flag and reset | residual in the flagged level | residual in other (inert) levels | source |
|---|---|---|---|
| NV, reference -1, optical | 2.5e-3 | 1.5e-3 (+1) | [V] 0.3 % initialisation, [D] pi pulse 1e-3 [A] |
| NV, reference 0, optical | 1.5e-3 | 1.5e-3 | same |
| Molecular, NV-mediated (from reference) | 1.65e-3 | — | [N] |
| Molecular, NV-mediated (from flagged) | 2.8e-2 | — | [N] |
| Molecular, measurement-based | 4.9e-3 | — | [N] |
| Molecular, single-shot NV readout | 6.8e-2 | — | [V] Robledo 2011 average fidelity 93.2 % |

### 2.6 Can the flag be reused safely?

**Only after a reset.**
- A flag left in its flagged level inverts the operation. It drives a non-leaked target into
  leakage with probability 0.995-0.998, and it blocks the repair of a leaked target (that
  target stays leaked with probability 0.976) [N, `flag_channel.json`].
- So the residual flag sets an induced-leakage floor about equal to the residual: 1.8e-3 to
  2.5e-3. Phase III used 1.8e-4 (NV) and 3e-5 (molecule).

### 2.7 What happens after hundreds of repairs?

**No accumulation.** A reset precedes each reuse, so the residual is independent from one
application to the next.

Exact repeated cycles (400, leak-in 5e-4 per cycle) [N]:

| case | stationary leaked fraction | with a perfect reset |
|---|---|---|
| NV flag, optical reset | 2.8e-3 | 2.2e-4 |
| Molecular flag, NV-mediated reset | 1.8e-3 | 2.2e-5 |

**Coherent residue.** A repeatedly repaired *unencoded* target accumulates the echo's residual
frozen phase coherently: ~0.016 rad per cycle at 1 sigma. Inside a code, stabiliser
measurements project this each round. Task 5 shows the per-round Pauli model is then valid.

### 2.8 Is the reported qubit infidelity valid when the flag is traced out and imperfectly reset?

**No.**
- **Flag traced out, honest phase reference:** process fidelity 0.866 without an echo, 0.99968
  (NV) and 0.99972 (molecule) with the echo [N].
- **Imperfect reset:** the leakage term dominates; see the residual floor above.
- **Data qubit kept in the electron during the 10.6 us window (design a):** add the dynamic
  dephasing t / (2 T2_dd) = 2.5e-3 (the island's own convention, [A] linear in time).
- **Phase III's figure:** 1.05e-4 for the "disturbance", understated by ~25x in design (a).

## 3. Does the island survive the complete channel? (`island_repair_G*.json`)

**Note:** the d = 3 points and Lambda 3->5 of the Stim pipeline carry the decoder artefact of `independent_qec_validation.md` §1.3; the verdict uses Lambda 5->7 and 7->9.

**Common model:** the Phase II island (H1-H9, leakage-aware Stim, pymatching). Repair applied
every k rounds, each molecule's flag drawn from its post-reset distribution, burn-in to the
stationary periodic state. **Distances:** d = 3, 5, 7, 9.

**Repair every 2 rounds:**

| configuration | round (us) | Lambda 5->7 | Lambda 7->9 | eps_L(9) | matched one-15N memory | eps_L(9) / matched |
|---|---|---|---|---|---|---|
| Phase III operating point, periodic (G0) | 468 | 2.12 [1.92, 2.33] | 1.71 [1.46, 2.00] | 1.0e-3 | 3.4e-3 | 0.30 |
| + literature residual flags only (G1) | 468 | 1.61 [1.51, 1.72] | 1.54 [1.40, 1.69] | 2.8e-3 | 3.4e-3 | 0.82 |
| Protocol A, data in the electron, design (a) (G2) | 624 | 1.54 [1.45, 1.62] | 1.23 [1.14, 1.33] | 4.5e-3 | 4.5e-3 | 1.00 |
| Protocol A, data in the nitrogen, design (b) (G3) | 660 | 1.61 [1.52, 1.71] | 1.35 [1.24, 1.47] | 3.6e-3 | 4.8e-3 | 0.76 |
| Protocol A', no dedicated pre-reset (G4) | 595 | 1.42 [1.35, 1.49] | 1.31 [1.22, 1.40] | 5.2e-3 | 4.3e-3 | 1.22 |

**Protocol B and the other repair periods:**
- **Protocol B, design (b) (G5):** eps_L(9) / matched memory, erasure decoding off / on:
  - every round: Lambda 1.25 / 1.25 and 1.30 / 1.24; 1.34 / 1.19;
  - every 2 rounds: 1.42 / 1.32 and 1.47 / 1.31; 1.14 / 1.03;
  - every 4 rounds: 1.37 / 1.34 and 1.38 / 1.39; 1.26 / 1.15.
  Protocol B never reaches break-even.
- **Every round and every 4 rounds:** in the JSON. The best is design (b) every 4 rounds:
  1.66 / 1.47, eps_L(9) 2.8e-3 against 3.5e-3.

**Requirement map** (Protocol A, design (b), every 2 rounds, Lambda 5->7, G6):

| residual flag \ molecular reset time | 5 us | 8.9 us | 50 us | 200 us |
|---|---|---|---|---|
| 0 | 1.85 | 1.91 | 1.61 | 1.08 |
| 1e-3 | 1.81 | 1.69 | 1.48 | 1.03 |
| 3e-3 | 1.40 | 1.31 | 1.33 | 1.03 |
| 1e-2 | 1.11 | 1.07 | 1.02 | 0.90 |
| 3e-2 | 0.84 | 0.83 | 0.81 | 0.84 |

**Verdict:** **CONDITIONAL, weakened.**
- With a genuinely physical, complete flag-reset channel, the island keeps logical-error
  suppression (Lambda 1.3-1.7 from d = 5 to 9, every configuration > 1).
- It loses the Phase III margin.
- It reaches model-internal break-even (eps_L(9) below one stored nitrogen) only for the best
  protocol, by 15-25 %.

**It fails if any of:**
- the flag residual exceeds ~3e-3;
- the molecular reset takes longer than ~50 us;
- the four CZ windows of a round add their quasi-static phases coherently. The G7 upper
  bound (per-round quasi-static error x4, Protocol A design (b), every 2 rounds) gives Lambda
  1.32 / 1.25 and eps_L(9) = 6.9e-3, i.e. 1.45x the matched memory;
- the single-molecule electron-nitrogen swap is anywhere near the only measured (ensemble)
  value, 0.88-0.94 two-way process fidelity (Brown 2011 [V]). The island assumes 1.2e-3 per
  swap [A].

## 4. Contradictions found in the existing record

1. **The 15N T2n was called unmeasured.**
   - The Phase II/III decision documents call it unmeasured (H2, M4a).
   - The repository's own evidence library (`configs/architecture/fullerene/n15_c60_literature.yaml`)
     holds Brown 2011's T2 = 135 ms at 10 K.
   - The VoI ranking and the M4a framing are therefore revised.
2. **The island's swap error is not the measured value.**
   - The island assumes 1.2e-3 per electron-nitrogen swap [A].
   - The only measurement is an ensemble two-way transfer at 0.88 process fidelity (0.94 with
     composite pulses) [V].
   - Unresolved: no single-molecule data exist.
3. **The Phase III gate errors omitted the axis mismatch,** which is larger than every term
   they kept.
4. **This phase's own first E1 run averaged the two readout-branch channels.** That destroys
   single-nucleus coherence (their deterministic phases differ by ~3 rad). Found and fixed:
   - the zero-quantum results are unaffected (branch-independent phase);
   - `readout_channel` now takes a branch argument.
