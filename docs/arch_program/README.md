# Architecture-breakthrough program (2026-10-12)

**Goal (from the program brief).** Stop defending R4. Find the simplest experimentally achievable
architecture with progressively better logical-qubit performance and a credible path to fault
tolerance. Claim nothing beyond the evidence. Keep separate tracks for 300 K, 250 K and lower
temperatures.

## Result in three lines

1. **Nothing at 20-300 K.** No architecture built on N@C60-type electron qubits is feasible
   there with the measured physics. Readout time x electron T1 and the measured
   photodegradation at 300 K close every route in the evidence base. 300 K and 250 K QEC are
   NO-GO for this molecule class.
2. **One survivor at 5-10 K.** Nuclear-memory islands of a deuterated derivative, read through
   one shallow NV per ancilla, with the data parked in the molecule's own 14N during readout.
   - Projected Lambda: 2.4-2.7 (Stim baseline), about 3.0 (simplest front design) and up to
     3.7 (best found).
   - Conditional on nine unmeasured hypotheses and an open 2D crosstalk problem.
3. **Two cheap experiments decide it.** M1 (spin counting, HPLC purification, m_I-resolved
   T2) and M4a (ensemble ENDOR of the nitrogen at 5-20 K). About EUR 40-80k and 3 months.

## Deliverables

| | document |
|---|---|
| A | [failure map](A_failure_map.md): what fails, by how much, and which assumptions to abandon or keep |
| B | [five architectures](B_architectures.md), one per family A-E |
| C | [2D addressing, quantitatively](C_2d_addressing.md), with the open crosstalk problem |
| D | [Pareto ranking](D_pareto_ranking.md) from the discovery engine |
| E | [simulations, verification and reproduction](E_simulations.md) |
| F | [experiments M1-M5 and the 3/6/12/24-month roadmap](F_roadmap_experiments.md) |
| G | [decision](G_decision.md) |
| | [commercialisation and IP map](commercialisation_ip.md) |
| | [second opinion and adversarial review](review.md) |

## Data (`data/`)

| file | content |
|---|---|
| `phase1_audit.json` | reproduction and audit of R4 and the derivative |
| `coherence.json` | coherence-order analysis, OU fit, CCE of the model solid |
| `coherence_opportunity.*` | electron-bath consistency, mechanism table, clock transitions, levers, dense DD |
| `surface_code_calibration.json` | p_th = 1.1 %, A = 0.04 (Stim) |
| `stage1.*`, `stage1_rows.json.gz` | Stage-1 screen: 13,789 design points |
| `stage2.*` | Stage-2 simulations (gaps, CZ, swap, back-action, readout, controllability) |
| `stage3.*` | Stage-3 QEC memories with architecture channels |
| `pareto.*` | discovery engine: per-temperature best and the Pareto front |
| `adversarial.*` | stress tests of the surviving design |

## Evidence tags used in every document

| tag | meaning |
|---|---|
| [M] | measured; the reference is given and a record exists in `configs/evidence` |
| [T] | declared transfer (e.g. A(15N) from the nuclear-moment ratio) |
| [C] | computed here (the script is named) |
| [A] | assumption (stated) |
| [H] | hypothesis: unmeasured, with the test named |
