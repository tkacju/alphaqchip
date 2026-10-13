# Experiment budget and decision (Phase IV, Task 7)

Date: 2026-10-13.

**Sources:**
- `critical_audit.md`;
- `molecular_reset_physics.md`;
- `alternative_nv_control.md`;
- `independent_qec_validation.md`;
- `e1_lab_protocol.md`;
- `m4a_lab_protocol.md`.

**All costs are estimates. Partner quotes are required before any commitment.** Tags: [V]
measured, [D] derived, [N] numerical (this phase), [A] assumption, [—] missing.

## 1. The seven questions

### 1. Does the molecular island survive a genuinely physical, complete flag-reset channel?

**Partly, and only conditionally [N].**

**Inputs:**
- residual flags from the measured NV initialisation (0.3 %) and the simulated NV-mediated
  molecular reset (0.17 % / 2.8 %);
- the echo-corrected repair;
- the data-window dephasing;
- the real reset and readout times;
- periodic repair with per-molecule flag tracking.

**Results:**
- The island keeps Lambda > 1 at every distance (1.3-1.7 from d = 5 to 9).
- The Phase III margin (Lambda ~ 1.9-2.1) is gone.
- eps_L(9) falls below one stored nitrogen (model-internal) only for Protocol A with the data
  held in the nitrogen: 0.76-0.85 of the matched memory.

**It loses break-even or suppression if any of:**
- the CZ windows add their quasi-static phases coherently (upper bound G7: 1.45x the
  matched memory, Lambda 1.32 / 1.25);
- the flag residual is >= 1 % (Lambda 5->7 = 0.84-1.11);
- the molecular reset takes >= 200 us (Lambda 0.90-1.08).

**One measured number contradicts the island's assumptions.** The only electron-nitrogen
transfer ever measured (ensemble, Brown 2011) has 0.88-0.94 two-way process fidelity [V]. The
island assumes a 1.2e-3 swap error [A].

**Verdict: CONDITIONAL, weakened.** Not a robust positive.

### 2. Does the room-temperature NV control no-go survive an independent control-space audit?

**Yes, and it is stronger [D, N].**
- **Claim 1 (Phase III's gates): established.** Those gates were coherently wrong: the axis
  mismatch gives fidelity 0.28-0.88 with ideal pulses.
- **Claim 2 (any control that uses the hyperfine interaction, 300 K): established for all 257
  symmetric orbits.** It follows from a majorization lower bound on the entangling time and the
  measured T1(T).
- **Claim 3 (any architecture): not established, and not claimed.**

**What the audit also found:**
- Z_L is not forbidden: the azimuth difference gives it.
- The 77 K "conditional" path fails with correct gates: Q/U = 2.6-12 even without T1.

### 3. Which physical parameters remain unmeasured?

| platform | parameter | why it matters | cheapest measurement |
|---|---|---|---|
| NV (300 K) | NV0 hyperfine and flip rate for distant 13C | factor 0.4-1.7 on the protected-pair loss | E1 (T3) |
| NV | dark / bright ZQ leakage of a real pair | sets what "protected memory" means | E1 (T2) |
| NV | room-temperature DD gate fidelity on a symmetric pair (with the axis mismatch) | any ≤ 100 K register | E1 add-on: process tomography of the DD-only CNOT |
| NV | 13C-bath T2 of each pair member >= 1 s | P baseline | E1 add-on |
| molecule | T2n of the derivative's nitrogen at 5 K, storage manifold | island H2 | M4a |
| molecule | T1e of the derivative at 5-20 K | slow-jump floor | M4a step 2 |
| molecule | electron-nitrogen swap fidelity (single molecule) | island H3; ensemble 0.88-0.94 is far off | M4a gives the ensemble value with modern pulses; the single-molecule value is missing |
| molecule | single-molecule readout through an NV at 5 K | island readout | none cheap (M4b) |
| molecule | NV-molecule coupling at a controlled 4 nm, placement | island geometry | none cheap |
| molecule | NV charge stability without post-selection, flag residual, molecular reset time | island repair | single-NV experiments (M4b-class) |
| molecule | spectator back-action of resonant NV light on C60 / derivative | all island readouts | ensemble optical-exposure test (cheap add-on to M4a) |
| molecule | 2H bath of the deuterated derivative | island H1 | M1 |

### 4. Can E1 be performed on a screened register?

**Yes.**
- **Yield:** 9.9 % per NV in the E1 window (7.3-12.6 % under the model errors tested) and
  22 % in the broad window [N].
- **Screening:** 17-30 NVs for a 90 % chance (2-8 days at room temperature).
- **Experiment:** the phase-cycled ZQ measurement needs no post-selection; 2-3 days of
  averaging on a standard room-temperature setup at 0.5 T.
- **Three pre-registered thresholds:**
  - protection, ratio <= 0.1;
  - the interference signature, <ZZ> difference >= +0.08;
  - model validation.

### 5. Can M4a be performed with an available sample?

**For pristine 14N / 15N@C60: yes** (implantation and HPLC; commercial or academic). But its
key number is already measured: 15N T2n = 135 ms at 10 K, similar in all m_S [V].

**For the island's material:**
- the C9H8O derivative exists as a 14N powder in one laboratory (NUDT) [V];
- 15N-labelled and deuterated derivatives do not exist [—].

**So M4a as specified** (the derivative, with the m_S, CPMG and concentration discriminators
and the transfer fidelity) **requires that collaboration.**

### 6. What should TSGP fund first, at what quoted cost and with what stop criteria?

| priority | project | estimated cost (quote needed) | go | stop |
|---|---|---|---|---|
| 1 | **E1** (room-temperature diamond protected pair) | EUR 10-30k, 2-6 weeks of partner setup time | T1 passes (ratio <= 0.1) and T2 shows the interference signature | ratio > 0.1, or no interference: stop all protected-pair work and revise the readout model |
| 2 | **M4a on the derivative** (only if NUDT supplies the sample; pristine 15N@C60 as the control) | EUR 10-20k plus the sample collaboration | T2n >= 0.1 s in the storage manifold at 5 K, and ensemble transfer fidelity >= 0.99 per swap with modern pulses | T2n < 17 ms, or transfer fidelity per swap < 0.97: stop the island programme before any single-molecule spend |
| 3 | **PL6 comparator** (if a partner offers time on an existing register) | EUR 5-15k | — (a comparator) | — |
| — | **No fabrication, no M4b**, until 1 and 2 pass and single-molecule NV readout of a molecule is shown feasible by a partner | — | — | — |

**Why E1 comes first** despite closing no processor path:
- it is the cheapest experiment with a decisive, pre-registered outcome;
- it tests the readout model that every room-temperature conclusion rests on;
- its positive outcome (a protected memory with the predicted dark state) is publishable.

**M4a's value is prior-dependent** (1.5 EUR per EUR at an informed prior; 6e-5 to 23 across
the sensitivity grid). It is decisive only on the derivative.

### 7. Which results suit confidential partner communication, and which are mature enough for publication?

| result | classification |
|---|---|
| Interference (dark-state) leakage of symmetric 13C pairs, with the E1 design | **publication** after E1 data and external review (Brief 3) |
| The interaction-cost bound and the axis-mismatch analysis for DFS pairs | **publication** (theory) after external review (Brief 1) |
| The pymatching parallel-edge merge artefact with correlated channels | **public technical note** or an issue report, after reproducing on a minimal example |
| Coherent vs twirled repetition codes with frozen detuning | low novelty; supporting material only |
| Island architecture, dipolar-flag repair, NV-reference shielding, NV-mediated molecular reset | **confidential**; potential IP (flag before disclosure) |
| Azimuth-based Z_L / controlled-Z_L on symmetric pairs | **confidential** until an IP check (potentially patentable); then publication |
| All island Lambda and break-even figures | **internal only**: conditional on H1-H9 and on single-molecule capabilities that do not exist |
| Phase III numbers superseded here (pair CNOT errors, 77 K claim, E1 ratio 0.0079, Lambda 3->5) | withdrawn; replace in any partner material |

## 2. Project sheets

### E1: diamond protected pair (details in `e1_lab_protocol.md`)

| item | content |
|---|---|
| research question | Does a C3v 13C pair keep ZQ coherence through repeated room-temperature readout >= 10x better than a single 13C, with the predicted dark-state structure? |
| current evidence | [N] model validated on four NV measurements; [—] no pair measurement |
| minimum falsifying experiment | ZQ (phase-cycled) after 100 blocks and SQ after 5 blocks in one register, one exposure protocol: ~4.5 h of averaging |
| cost | EUR 10-30k [A], quotes needed |
| sample, field, equipment | natural-abundance electronic-grade CVD diamond; 0.5 T aligned <= 0.5 degree; 11.1 GHz MW (Rabi >= 20 MHz); 5.35 MHz RF; AWG <= 100 ps; solid immersion lens recommended |
| expected curves | `e1_lab_protocol.md` §4 |
| statistics | 79k shots per phase point (n0 = 0.03) for a 3 sigma separation at M = 100 |
| next engineering decision | if T1-T3 pass: decide whether a ≤ 100 K, 1 T NV-pair register is worth a design study (still failing U by 2.6x in simulation) or whether E1 stands as a memory result only |

### M4a: fullerene nitrogen memory (details in `m4a_lab_protocol.md`)

| item | content |
|---|---|
| research question | Is the derivative's nitrogen T2n at 5 K in the storage manifold >= 0.1 s? Is the electron-nitrogen transfer >= 0.99 with modern pulses? Which noise model limits T2n? |
| current evidence | [V] pristine 15N@C60: 135 ms at 10 K, similar in all manifolds, transfer 0.88-0.94; [—] the derivative at low temperature |
| molecule and isotope | the C9H8O derivative (14N, as it exists); pristine 15N@C60 and 14N@C60 controls |
| minimum falsifying experiment | T2n in m_S = +-3/2 and +-1/2 at 5 and 10 K, with and without nuclear CPMG, at two concentrations |
| decision thresholds | go >= 0.1 s; conditional 17-100 ms; stop < 17 ms or transfer < 0.97 |
| cost | EUR 10-20k [A] plus sample access, quotes needed |
| next engineering decision | M4b (single molecule) only after a go **and** a partner feasibility statement for single-molecule NV readout |

### SiC PL6: optional low-cost comparator

| item | content |
|---|---|
| research question | How much does one optical readout cycle of a PL6 divacancy disturb a stored nuclear register, measured directly, with no NV photophysics borrowed? |
| current evidence | [N] Phase III's PL6-only bracket: a strongly coupled Bell state keeps <= 0.3 coherence after one cycle; [—] no direct measurement; the Ren 2026 Supplemental Material is unavailable |
| minimum falsifying experiment | on an existing PL6 nuclear register (13C or 29Si), store a superposition (and, where available, a two-nucleus Bell state); apply k = 0, 1, 2, 5, 10 readout pulses identical to the group's own readout; measure the coherence vs k. Prediction: <= 0.3 after one pulse for the strongly coupled pair; refuted by > 0.5 |
| cost | EUR 5-15k [A] (days on existing apparatus) |
| next engineering decision | only if > 0.5 after one pulse: a protected-pair search on the PL6 survey |

## 3. Decision

| track | decision | label |
|---|---|---|
| room-temperature QEC with NV-13C pairs | **NO-GO** (any hyperfine-mediated control, all symmetric sites) | [Hard to Reverse] for this class at 300 K |
| room-temperature protected memory (E1) | **GO**, characterisation | [Reversible] |
| NV pair register at ≤ 100 K | **NO-GO as modelled** (Q/U = 2.6-12 with correct gates), unless readout leakage drops >= 3x and the gates shorten | [Reversible] |
| 5 K N@C60 island | **CONDITIONAL, weakened**; no spend beyond M4a until single-molecule readout and swap feasibility are shown by a partner | [Reversible] until M4b |
| [[5,1,3]] on protected pairs | **NO-GO** (the mechanism exists, but two CNOTs per CZ_L at >= 1.1 ms each) | [Reversible] |
| external review gate | **OPEN** | — |
