# Molecular flag reset and the complete repair channel (Phase IV, Task 1)

Date: 2026-10-13.

**Code:**
- `alphaqchip.phase4.flag_channel` (exact few-body channel, resets, repeated cycles);
- `alphaqchip.phase4.island_sampler` (island with periodic repair, flag tracking and
  erasure-aware decoding).

**Scripts:** `scripts/phase4_flag_channel.py`, `scripts/phase4_island_repair.py`.

**Data:** `docs/phase4/data/flag_channel.json`, `island_repair_G*.json`.

**Tags:** [V] measured, [D] derived, [N] numerical (this phase), [A] assumption,
[—] missing.

## 1. The operation (unchanged physics, completed channel)

**System:** target molecule T (S = 3/2 x 15N) x flag F (NV, or the neighbouring ancilla
molecule) x one same-class spectator S at 25 nm (parked in |+3/2> or active).
- **Hamiltonian:** secular dipolar couplings, Gaussian pulses time-stepped at >= 16 steps per
  drive period.
- **Noise:** quasi-static noise on F, T and S by Gauss-Hermite quadrature.
- **Pulses** (2/J each, J = 813 kHz at 4 nm):
  - two flag pulses (F flips only if T is in +-3/2);
  - two satellite repair pulses on T, conditioned on F being flipped.

**Added in this phase:**
1. **Every initial flag level is propagated:** reference, flagged, and the other levels
   (NV +1; molecule +-3/2).
2. **Honest phase reference:** the qubit process fidelity is computed against the noise-free
   unitary's deterministic phase, with flag, spectator and nitrogen traced out.
3. **An echo:** a pi pulse on T's central transition between the flag and repair pulses and
   another at the end (0.4 us each). With equal flag and repair durations, T's static
   detuning cancels and the net qubit operation is the identity.
4. **Explicit resets** (section 3).

**Reproduction check.** Without the echo and with Phase III's per-realisation phase
calibration, the new code reproduces the Phase III `characterise()` row exactly [N]:
- repair 0.974836;
- induced leakage 1.7056e-4;
- calibrated fidelity 0.999829.

## 2. Transfer tables

Parked same-class spectator at 25 nm, NV quasi-static noise 50 kHz, molecule noise 12.6 kHz
[N, `flag_channel.json`]:

| flag | echo | induced leakage (flag in reference) | repair of a leaked target | residual flag -> leakage | qubit process fidelity (honest phase) | coherent time |
|---|---|---|---|---|---|---|
| NV, reference -1 | no | 1.7e-4 | 0.973 | 0.995 | 0.8661 | 9.84 us |
| NV, reference -1 | yes | 2.2e-4 | 0.973 | 0.996 | 0.99968 | 10.64 us |
| NV, reference 0 | yes | 5.3e-3 (no shielding) | 0.975 | 0.998 | 0.9944 | 10.64 us |
| molecule | no | 7.8e-5 | 0.997 | 0.998 | 0.8662 | 9.84 us |
| molecule | yes | 1.6e-4 | 0.997 | 0.998 | 0.99972 | 10.64 us |

**Readings:**
- The **residual-flag row** is the new physics. A flag that starts flagged makes the repair
  pulses resonant with a healthy target's satellite transitions, and the target leaks with
  probability ~1. The induced-leakage floor is therefore the residual flag population.
- **Without an echo the operation dephases the data by 13 %**, set by the random quasi-static
  phase over 9.8 us. Phase III hid this by calibrating each realisation's phase.
- **The shielding rule (NV reference -1) survives the echo:** 2.2e-4 against 5.3e-3 for
  reference 0 next to a parked same-class neighbour.

## 3. Resets as explicit channels

### 3.1 NV flag: optical pumping [V + A]

**Measured input:** resonant pumping into m_s = 0 at 8.6 K, preparation error 0.3 +- 0.1 %
(Robledo 2011).

**Assumptions:**
- the error is split evenly into +-1 [A];
- for reference -1, a pi pulse with error 1e-3 [A];
- charge-state failure (NV0) is a separate unknown. Robledo post-selected on a
  charge-and-resonance check, which a deterministic island cannot do [—].

| reference | P(0) | P(-1) | P(+1) | residual flagged |
|---|---|---|---|---|
| -1 | 2.5e-3 | 0.9960 | 1.5e-3 | 2.5e-3 |
| 0 | 0.997 | 1.5e-3 | 1.5e-3 | 1.5e-3 |
| -1, 1 % initialisation error | 6.0e-3 | 0.9890 | 5.0e-3 | 6.0e-3 |
| -1, 0.1 % initialisation error | 1.5e-3 | 0.9980 | 5.0e-4 | 1.5e-3 |

### 3.2 Molecular flag: NV-mediated conditional reset (Protocol A) [N]

**Sequence**, F (S = 3/2) x its NV, J = 813 kHz at 4 nm:
1. NV initialised in 0, 2 us [A], with Robledo's 0.3 % error;
2. a selective NV pi (2/J) at the NV line for m_F = -1/2 (flagged);
3. a selective F pi (2/J) on F's central line for m_NV = -1;
4. NV optical repump, 2 us.

**Total:** 8.92 us. **Entropy:** leaves through the NV's optical cycle.

| variant | flagged -> reference | reference -> flagged |
|---|---|---|
| base (NV noise 50 kHz, 2/J pulses, NV initialisation 0.3 %) | 0.9719 | 1.65e-3 |
| NV noise 20 kHz | 0.9916 | 1.55e-3 |
| NV noise 80 kHz | 0.9380 | 2.04e-3 |
| 3/J pulses | 0.9427 | 1.52e-3 |
| NV initialisation 0.1 % | 0.9738 | 6.6e-4 |
| NV initialisation 1 % | 0.9651 | 5.15e-3 |

**Limits:**
- The reference -> flagged error is set by the NV preparation: an NV starting in -1 flips F.
- The flagged -> reference error is set by the Gaussian pulses' detuning sensitivity under NV
  noise. Composite or adiabatic pulses would help (not modelled).

### 3.3 Measurement-based reset (Protocol B) [N]

Read F through the ancilla's NV (majority readout, 206 us, 0.49 % assignment error each way),
then a conditional pi (error 1e-3 [A]):
- residual: 0.49 % from reference (a false "flagged" flips it), 0.59 % from flagged;
- with Robledo's single-shot NV readout (93.2 % average fidelity) the residual is 6.8 %.

## 4. The complete per-application channel used by the island

| molecule type | flag | starts flagged | starts inert | depolarisation per application | extra Z per application |
|---|---|---|---|---|---|
| data | molecule | 1.79e-3 (A: dedicated NV-mediated pre-reset) or 4.9e-3 (A' and B: the standard ancilla reset) | 3e-4 (flag leaked) [A] | 2.75e-4 (design a); 0 (b) | 2.5e-3 (a: 10.6 us at T2_dd); 7.8e-5 (b: 15.6 us at T2n) |
| ancilla | NV, reference -1 | 2.5e-3 | 1.5e-3 | 3.2e-4 | 0 (after measurement, before re-initialisation) |

**Further terms:**
- **Parked-neighbour disturbance:** 2.4e-4 (molecular flag) and 3.3e-5 (NV flag) per
  application, as in Phase III.
- **Transitions:** sampled jointly from the transfer tables for each molecule's
  (leaked, flag) state.

**Time added per repair round** (14.64 sub-layers, the 25 nm schedule):

| protocol and design | ancilla repair | data repair | total |
|---|---|---|---|
| A, design (a) | 14.64 x (10.6 + 2) us | 14.64 x (10.6 + 2 x 8.9) us | 602 us |
| A, design (b) | same | data in the nitrogen; the repair covers both m_I branches (+4.9 us) | 674 us |
| A' (post-reset only) | same | 14.64 x (t_win + 8.9) us | 543 us |
| B | same | data-repair windows, then one 206 us flag readout of all ancillas in parallel and a conditional pi | 619 us |

Phase III used 290 us.

## 5. Results

See `critical_audit.md` §3 for the full table.

**The key numbers (repair every 2 rounds, Lambda 5->7 / 7->9, eps_L(9) per round):**

| configuration | Lambda 5->7 / 7->9 | eps_L(9) | against the matched one-15N memory |
|---|---|---|---|
| Phase III (ideal flag) | 2.12 / 1.71 | 1.0e-3 | 0.30 |
| Protocol A, design (b) | 1.61 / 1.35 | 3.6e-3 | 0.76 |
| Protocol A, design (a) | 1.54 / 1.23 | 4.5e-3 | 1.00 |
| Protocol A' | 1.42 / 1.31 | 5.2e-3 | 1.22 |
| Protocol B (every 2 rounds, erasure decoding on / off) | 1.47 / 1.31 and 1.42 / 1.32 | 4.7e-3 and 5.2e-3 | 1.03 and 1.14 |

**Erasure-aware decoding** gives a ~10 % gain. Its value is limited because false heralds
(0.49 % assignment error) outnumber true repairs ~10:1: the posterior of a herald is ~0.5.

**Coherent-addition upper bound (G7).** If the four CZ windows of a round add their
quasi-static phases with one sign: Lambda 1.32 / 1.25, eps_L(9) 6.9e-3 (1.45x the matched
memory).

**Requirement for keeping Lambda 5->7 >= 1.5** (Protocol A, design (b)):
- flag residual <= ~1e-3;
- molecular reset <= ~50 us;
- with design (a), the data-window dephasing also has to fall below ~1e-3 per application.

## 6. Physical requirements that remain unmeasured

| requirement | value used | status |
|---|---|---|
| NV-molecule dipolar coupling at a controlled 4 nm | 813 kHz | [A] |
| NV spectral addressability of each flag (resonant optical) | assumed | [—] |
| NV charge-state stability without post-selection | not modelled (inert-flag fraction) | [—] |
| Single-molecule electron-nitrogen swap | 1.2e-3 (island H3) | [A]; the ensemble measurement is 0.88-0.94 two-way process fidelity [V] |
| Back-action of resonant NV light on neighbouring molecules | 0 | [—] |
| Molecular T2 under the 10.6 us window (design a) | linear T2_dd model | [A] |
