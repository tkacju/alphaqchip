# External review package (Phase IV, Task 6)

Date: 2026-10-13.

**Gate status: OPEN.** No external reviewer has commented. The second-opinion passes in
Phases II-IV were made by the same author (a language model reviewing its own output). They
are **not** peer review and are not counted toward this gate. The gate closes only when the
three briefs below have written comments from qualified people outside the project, attached
in `docs/phase4/reviews/`.

## How to reproduce everything

**Repository:** `tkacju/alphaqchip`, branch `phase4-validation` (stacked on PR #15).

**Environment:**
- Python 3.12; numpy 2.5, scipy 1.18, stim 1.16, pymatching 2.4, qutip 5.3;
- `make install-cpu`, then `make check`;
- the Phase IV unit tests are `tests/unit/test_phase4.py`.

| result | command (from the repository root, `PYTHONPATH=src`) | runtime | output |
|---|---|---|---|
| complete repair channel | `python scripts/phase4_flag_channel.py` | ~35 min | `docs/phase4/data/flag_channel.json` |
| island under the channel | `python scripts/phase4_island_repair.py G0 ... G7`, then `merge` | 10-30 min per group (parallel) | `island_repair*.json` |
| NV control audit | `python scripts/phase4_nv_control.py part1 ... part5` | 2 min (parts 1-4); ~1-2 h (part 5) | `nv_control*.json` |
| independent QEC | `python scripts/phase4_independent_qec.py` | ~20 min | `independent_qec.json` |
| E1 predictions | `python scripts/phase4_e1.py` | ~5 min | `e1.json` |
| M4a model and value of information | `python scripts/phase4_m4a.py` | seconds | `m4a.json` |

## Brief 1: quantum control

**Questions for the reviewer:**
1. Is the interaction-cost lower bound correct and tight enough?
   - Majorization: t >= 1 / (2 A_eff) (SQ) or 1 / (4 A_eff) (DQ) for any electron-controlled
     X_L or Z_L, with arbitrarily fast local control.
   - Does it hold when local control on the pair is limited to global RF? (It remains a valid
     lower bound.)
   - Is there a counter-example using the nuclear Zeeman or 14N terms?
2. The axis-mismatch finding.
   - Claim: C3v pair members rotate about axes rotated by their hyperfine azimuth difference,
     so a common-axis RF UROT cannot complete a pair CNOT (process fidelity 0.28-0.88, ideal
     pulses).
   - Please check against `pair_control.dd_unitary` and `scripts/phase4_nv_control.py`
     part 1.
3. Is the DD-only CNOT the right construction?
   - It is: a parked-electron block, a frame wait, the electron pi/2, then the block again.
   - Is there a faster construction within bounded MW (20 MHz) and RF (20 kHz)? GRAPE and
     CRAB did not beat 3x the bound.
4. The azimuth mechanism.
   - Claim: controlled-Z_L(4 dphi) from two DD-only CNOTs and two RF pi pulses.
   - Is it physical? Does it survive finite RF selectivity in m_s = -1?
5. The T1 event model.
   - Rates from the Cambria T1(T) fit, Omega = 1 / (3 T1), gamma = 2 Omega.
   - Is a single jump during an entangling gate always an error? Could jumps into +1 be
     heralded (erasure conversion)?

**Strongest negative result:** at 300 K no symmetric pair in the data window can run an
entangling gate within budget, for any control that uses the hyperfine interaction.

**Most optimistic assumptions:**
- ideal pulses in the DD-only CNOT;
- no spectator constraint in GRAPE / CRAB;
- the per-gate budget derived from U.

**Unresolved:** the true minimal gate time under realistic bounds lies between 40 us (bound)
and ~1.1 ms (DD-only, 0.9997).

## Brief 2: open quantum systems and QEC

**Questions for the reviewer:**
1. Is the leakage-repair channel complete? (`flag_channel.py`)
   - every initial flag level;
   - an echo;
   - the noise-free phase reference;
   - explicit resets: NV optical; NV-mediated molecular; measurement.
   Missing physics?
2. Markov assumptions in the island sampler:
   - the flag drawn independently per application;
   - Pauli twirl per CX window;
   - leaked partners acting as random Paulis;
   - a "random computational state" on return.
3. Coherent errors.
   - The exact repetition codes show that frozen detuning adds no large-d effect beyond the
     per-round coherent sum. But the sum within a round can be up to n_windows x the twirl
     (G7 bound).
   - Is the round's echo structure in the island model specified well enough to choose
     between 1x and 4x?
4. Decoder.
   - The d = 3 artefact: pymatching's parallel-edge merge kept the wrong logical label with a
     correlated ZZ channel. Is it fully characterised?
   - Erasure-aware decoding gave ~10 % (false heralds dominate). Is there a better use of the
     flags?
5. The independent simulator.
   - `frames.py`: own layout, schedule, frames and fault-enumeration graph.
   - It agrees with Stim at d = 5-9, with and without leakage. Is the agreement meaningful,
     given that the physical channel inputs are shared?
6. The NV register round.
   - Exact density matrix, corrected gates.
   - The dark/bright state-dependent leakage, and Q/U >= 2.6 at 77 K.

**Strongest negative results:**
- the island's Lambda falls from ~2 to 1.3-1.7 under the complete channel;
- it fails if the flag residual exceeds ~3e-3, the reset takes more than ~50 us, or the CZ
  windows add coherently;
- the NV phase-flip memory loses to the matched memory at every temperature.

**Most optimistic assumptions:**
- the island's swap error is 1.2e-3 [A], against ~3-6 % one-way from the ensemble
  measurement;
- T2n = 0.1 s in the derivative;
- spectator back-action of the NV light on molecules is zero.

**Unresolved contradiction:** the swap error. If single-molecule swaps resemble the ensemble
value, the island fails regardless of the repair.

## Brief 3: experimental materials physics

**Questions for the reviewer:**
1. NV pair availability.
   - 9.9 % in the E1 window (7.3-12.6 % under the model errors tested), 22 % broad.
   - Is the point-dipole site table plus symmetry-preserving perturbations an adequate yield
     model? Are DFT tensors (Nizovtsev 2018) needed before screening?
2. E1 feasibility.
   - Phase-cycled ZQ filtering without post-selection; the correlator mapping.
   - 2-8 days of screening plus 2-3 days of averaging on a room-temperature setup.
   - Is the "flip / no_flip" exposure protocol realistic?
   - Is the 0.5 T, <= 0.5 degree alignment achievable with permanent magnets?
3. Fullerene samples.
   - Pristine 14N / 15N@C60: implantation (~1e-4 fill), HPLC.
   - The C9H8O derivative exists in one laboratory; 15N or deuterated derivatives do not.
   - What does M4a on the derivative realistically need (amount, purity, dilution)?
   - Is the 135 ms pristine value transferable to any degree?
4. Device integration of the island:
   - NV-molecule placement at 4 nm;
   - resonant addressing of many NVs;
   - charge stability without post-selection;
   - C60 absorption near the NV's excitation wavelength (spectator back-action).
5. PL6 comparator. Is the single optical-disturbance measurement
   (`experiment_budget_and_decision.md`) feasible on existing PL6 register setups?

**Strongest negative results:**
- no room-temperature QEC path in this class;
- the island depends on single-molecule capabilities that do not exist.

**Most optimistic assumptions:**
- deterministic nm placement;
- J = 0.8 MHz;
- an NV per ancilla;
- the 2H bath of the deuterated derivative (CCE-modelled).

## Comment template (one per reviewer, `docs/phase4/reviews/<brief>-<name>.md`)

```
Reviewer: <name, affiliation>   Brief: <1/2/3>   Date:
Conflicts of interest:
1. Claims checked and agreed:
2. Claims disputed (with reason):
3. Missing physics or evidence:
4. Assumptions judged unrealistic:
5. Recommended experiments or analyses:
6. Overall: the conclusions follow / partly follow / do not follow from the evidence.
```
