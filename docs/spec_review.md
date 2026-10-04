# Review of the initial specification

Problems found in the project specification and how the implementation
addresses them. Policy decisions taken by the team are marked **Decided** with
their date.

1. **A flat candidate record cannot represent hybrids.** One `T2`/`spin_S`
   per candidate fails for "fullerene nuclear memory + SiC interface".
   → Candidates are graphs (components, couplings, operations, quantum cell);
   see `candidate_schema.md`.

2. **"300 K" must apply per subsystem.** Photonic schemes often need SNSPDs at
   ~2–4 K; superconducting electronics are cryogenic. → Components may sit on
   their own `thermal_stage`; the constraint checks the coldest stage.
   **Decided 2026-10-04:** every stage ≥ 250 K (thermoelectric cooling allowed).

3. **The objective is under-specified.** "One fault-tolerant logical qubit"
   needs (a) a target logical error *per round or per time* (per round favours
   slow platforms; both are reported), (b) memory vs. universal operation
   (magic states, logical two-qubit gates are out of scope here), and (c) fixed
   vs. marginal cost (infrastructure dominates the first logical qubit; both
   are reported). **Decided 2026-10-04:** target 10⁻⁶ logical error per round.

4. **Ensemble vs. single-system data.** Most room-temperature spin data
   (especially endohedral fullerenes) are ensemble ESR; QEC needs single-shot,
   mid-circuit readout of single systems. → `measurement_basis` in
   provenance, `single_shot`/`qnd`/demonstration status on operations, hard
   single-shot constraint (consistent with the project learning of
   2026-09-13 on endofullerene evidence).

5. **Initialisation at 300 K.** Thermal electron polarisation at X-band is
   ~10⁻³, so thermal initialisation is useless; computed from Boltzmann
   statistics, never taken from an input "fidelity".

6. **T2 ambiguity and the 2π trap.** `Q = T2/t_2q` depends on which T2 (T2*,
   Hahn, DD) and on J in Hz vs rad/s. → declared `coherence_policy`; all
   frequencies in Hz (angular units rejected); T2 ≤ 2 T1 enforced.

7. **The fidelity ladder mixes method class with accuracy,** and its rungs
   compute different quantities. → fidelity per estimate; accuracy in the
   uncertainty; weakest-link propagation.

8. **Surface-code mapping is wrong for some families** (photonic fusion-based
   schemes, biased noise, leakage, no 2-D nearest-neighbour layout for
   molecules). → pluggable QEC layer; mismatches flagged.

9. **Deterministic Pareto fronts mislead** when inputs are uncertain by orders
   of magnitude. → Monte Carlo propagation and P(non-dominated).

10. **Logical error saturates above threshold**, giving constrained search no
    gradient. → `below_threshold` (p_eff/p_th, in decades) is a hard
    constraint and its violation guides the search.

11. **Cost numbers are assumptions.** → explicit toy cost config with wide
    lognormal spreads, flagged missing inputs, fixed/marginal split
    (consistent with the 2026-09-28 hardware-cost learning).

12. **Implantation MLIP scope.** N⁺ + C60 at tens–hundreds of eV reaches
    distances absent from training data, and an MLIP cannot represent charge
    transfer or electronic excitation. → ZBL blending module, explicit charge
    state in `CollisionCondition`, documented scope.

13. **Existing NequIP data are not fit for purpose** (C60 only, MACE labels,
    inconsistent validation frame, empty training file). → `audit-dataset`
    command; plan in `roadmap.md`.

14. **Hydra's `@hydra.main`** changes working directory and owns argv, which is
    awkward in SLURM arrays. → Hydra compose API inside an argparse CLI.

15. **Requirement exploration vs. properties.** Searching over target values
    (e.g. memory T2) answers "what would it take", but such values are not
    achieved properties. → `design_choice` provenance and an explicit report
    section listing their ranges on the feasible front.

16. **Median vs. robust feasibility.** Constraints default to the median of
    each output. In the toy room-temperature search, the feasible front meets
    the 10⁻⁶ target on medians while its p16–p84 band spans ~10⁻¹⁰–10⁻³.
    Setting `statistic: p84` on `logical_error_target` (one line in
    `configs/common/room_temperature_constraints.yaml`) makes feasibility
    robust. Every point on the current toy front has a p84 logical error of
    2×10⁻⁴–3×10⁻³, so all of them would become infeasible (checked on the run's
    `pareto.parquet`).
    **Decided 2026-10-04:** feasibility is a *joint chance constraint*,
    P(all hard constraints hold together) ≥ 0.84 over the joint Monte Carlo
    draws (`feasibility_probability` in
    `configs/common/room_temperature_constraints.yaml`). This is stricter than
    per-constraint p84 because it accounts for correlations between
    constraints, and its shortfall gives constrained search a gradient. With
    toy inputs the best 300 K designs reach P ≈ 0.58: the limit comes from the
    uncertainty of inputs the search cannot change, which is what measurements
    or higher-fidelity calculations must reduce.
