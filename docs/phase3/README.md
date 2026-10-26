# Phase III: closed-loop control, protected nuclear qubits, physical leakage repair

Date: 2026-10-12. Branch `phase3-closed-loop`, stacked on `phase2-discovery` (PR #14). Nothing
is merged.

## Outcome

**Room temperature (track A, the priority):**
- A protected 13C pair is predicted to survive repeated NV optical readout 100-1000x better
  than a single 13C. The model is validated on four measurements and an independent method.
- The residual is A_perp leakage, which the code space cannot protect.
- The operations that use the pair cannot be done without destroying the gain at 300 K: the
  DFS-preserving CNOT costs ≥ 4.4 %, set by the electron T1 during gates. [[5,1,3]] is
  excluded by a lower bound.
- **Decision: room-temperature QEC NO-GO for this architecture class; room-temperature
  protected memory GO for E1.**

**5 K island (track B):**
- One physically specified leakage-repair operation was designed and simulated exactly. It
  repairs 97-99.7 % of leakage, inducing ≤ 2e-4 leakage and ≤ 2e-4 infidelity, once the flag is
  referenced to shield same-class spectators (a design improvement the simulation found).
- **The island with it keeps Lambda ≈ 1.9-2.0 from d = 5 to 9**, against 0.92 → 0.48
  without removal. This is conditional on the island's hypotheses and on single-molecule
  capabilities that are not yet demonstrated.

**The decision table** is `hardware_decision.md`.

## Documents

| document | content |
|---|---|
| [protected_pair_physics.md](protected_pair_physics.md) | A1 / A3 / A5: Hamiltonian, noise projection, the explicit optical model and its validation, lattice sites, memory under readout |
| [nv_encoded_control.md](nv_encoded_control.md) | A2: what the code space allows, executable sequences, gate costs, speed limits, tradeoffs |
| [complete_qec_results.md](complete_qec_results.md) | A4: U / P / Q at matched time, the temperature scan, the [[5,1,3]] bound, links. B3 summary |
| [nc60_leakage_repair.md](nc60_leakage_repair.md) | B1 reproduction and classification, B2 the operation, B3 the island |
| [experimental_protocols.md](experimental_protocols.md) | C: pre-registered E1 with three thresholds, PL6 back-action, information gain per euro |
| [hardware_decision.md](hardware_decision.md) | the eight answers, bill of requirements, sequence, uncertainty, go / no-go |
| [review.md](review.md) | second-opinion review |

## Code and data

| script | output (`docs/phase3/data/`) | runtime (`runtime_s`, laptop) |
|---|---|---|
| `scripts/phase3_optics_validation.py` | `optics_validation.json` | ~6 s |
| `scripts/phase3_pair_memory.py` | `pair_memory.json` (A0 + 257 orbits + 40 accidental pairs) | ~8 min |
| `scripts/phase3_pair_gates.py` | `pair_gates.json` | ~7 s |
| `scripts/phase3_pair_qec.py` | `pair_qec.json` (needs pair_memory, pair_gates) | ~35 s |
| `scripts/phase3_e1_protocol.py` | `e1_protocol.json` (needs pair_qec) | ~15 s |
| `scripts/phase3_nc60_lru.py` | `nc60_lru.json` | ~11 min |
| `scripts/phase3_island_lru.py` | `island_lru.json` (needs nc60_lru) | ~32 min |

**Run:** `PYTHONPATH="$PWD/src" python scripts/<script>.py` from the repository root.

**Modules:** `alphaqchip.phase3` (`nv_optics`, `lattice_pairs`, `pair_control`, `pair_qec`,
`nc60_lru`). One backward-compatible addition: `alphaqchip.phase2.leakage.LeakageParams.
p_leak_round` (default 0; the Phase II results are unchanged and their tests pass).

**Tests:** `tests/unit/test_phase3.py` (14). They cover:
- complete positivity of the channel;
- independent trajectories and the scalar Phase II limit;
- exact protection of an axial symmetric pair and the dark slow-jump limit;
- C3v orbit equality;
- gate unitarity, joint-CROT angles and RF selectivity;
- the noiseless QEC sampler;
- the LRU aliasing regression and the spectator shielding;
- the leakage-injection parameter.

They establish implementation consistency, not physical validity.

**Status labels:** documents use [V] verified measurement, [D] derived, [N] numerical
prediction, [C] calibration, [A] assumption, [W] labelled what-if, [—] missing evidence.
Decisions use PASS / FAIL / CONDITIONAL / INSUFFICIENT EVIDENCE.

## Provenance

| item | value |
|---|---|
| base | phase2-discovery (PR #14 head 1f00c1e) |
| Python / numpy / scipy / stim / pymatching / qutip | 3.12.4 / 2.5.3 / 1.18.1 / 1.16.0 / 2.4.0 / 5.3.1 |
| seeds | qec 20261016 (pair), 20261017 (island); Phase II refine 21 |
| tolerances | analytic limits ≤ 1e-3 relative; trajectories vs exact within statistics; CPTP to 1e-9 |
