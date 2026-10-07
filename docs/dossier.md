# Dossier: every aspect of a design, end to end

`alphaqchip dossier architecture=<option> [physics=circuit]` evaluates one
design and reports every aspect an end-to-end evaluation has to cover, from
the material to the system, in chain order (`alphaqchip.dossier.REGISTRY`, 48
aspects in 11 layers). Each aspect resolves to the pipeline outputs or the
candidate inputs that represent it for this design (its data qubit, processor,
link, readout, initialisation), and gets a status from their provenance:

| status | meaning |
|---|---|
| sourced | measured, literature or tabulated, with a reference |
| computed | computed by the pipeline or a simulator from non-toy inputs |
| design | a design choice: a decision, not knowledge |
| heuristic | rests on a rule of thumb, an expert estimate or an assumption |
| toy | a TOY value or a TOY rule somewhere upstream |
| missing | not modelled (the note says whether leaving it out is optimistic) or no data |
| n/a | does not apply to this design |

**How a status is decided.**
- An output takes the weakest class of the inputs it was computed from.
  The trace follows the provenance graph (`derived_from`) back to candidate
  inputs.
- For a toy aspect, the dossier names the toy inputs or toy rules that cause
  it. That makes every critical gap a concrete next step, for example
  `operations[cz_ee].control_error`, or `TOY rule in toy.gates` for the
  hyperfine-selective pulse factor.

**End-to-end score.** The share of applicable *critical* aspects (those that
can change the logical error or feasibility) that are sourced, computed or a
design choice. A design is end-to-end only when no critical aspect is toy or
missing. Run records get `dossier.md` and `dossier.json`.

`python scripts/dossier_matrix.py [--circuit]` puts several designs side by
side. Cells: S sourced, C computed, D design, H heuristic, T toy, M missing,
- n/a; * marks critical aspects.

## Snapshot (2026-10-07, physics=circuit)

| aspect | full_15n_c60 | n15_c60_literature | nv_like | nv_literature | sic_vsi | generic_s_half | role_library |
|---|---|---|---|---|---|---|---|
| 1. host structure and density | M | M | S | S | C | M | C |
| 1. isotopic composition (nuclear-spin bath)* | D | D | S | S | S | S | S |
| 1. thermal / chemical stability* | T | S | T | T | T | T | T |
| 1. band gap, transparency window | M | M | M | M | M | M | M |
| 1. dielectric constant, refractive index | M | M | M | M | M | M | M |
| 1. phonon spectrum (spin-lattice relaxation)* | M | S | M | M | M | M | M |
| 1. paramagnetic impurities, surface spins* | M | M | M | M | M | M | M |
| 2. g-factor of the processor spin | T | S | T | S | T | T | T |
| 2. zero-field splitting | M | M | T | S | T | - | - |
| 2. hyperfine couplings* | T | S | T | S | T | - | T |
| 2. qubit frequency at the operating field | T | C | T | T | T | T | T |
| 2. charge-state stability* | M | M | M | M | M | M | M |
| 3. T1 of the processor spin* | T | C | T | C | T | T | T |
| 3. T2 of the processor spin* | T | C | T | C | T | T | T |
| 3. T1 of the data carrier* | T | H | - | - | - | - | T |
| 3. T2 of the data carrier* | T | H | - | - | - | - | T |
| 3. nuclear-spin-bath limit (CCE)* | T | C | T | C | T | M | M |
| 3. memory dephasing by electron flips* | T | C | - | - | - | - | T |
| 3. electron-spin bath, spectral diffusion* | M | M | M | M | M | M | M |
| 4. ZPL, Debye-Waller factor, lifetimes, ISC | M | M | M | M | M | M | M |
| 4. photon collection and detection | M | M | T | M | T | M | T |
| 4. photo-ionisation, laser heating* | M | M | M | M | M | M | M |
| 5. initialisation error* | T | T | T | T | T | T | T |
| 5. initialisation time | T | T | T | T | T | T | T |
| 6. single-qubit gate error* | T | T | T | C | T | T | T |
| 6. in-cell two-qubit gate (e.g. electron-nuclear)* | T | T | - | - | - | - | T |
| 6. inter-cell entangling gate* | T | T | T | T | T | T | T |
| 6. control errors (pulse imperfections)* | T | T | T | T | T | T | T |
| 6. leakage | T | T | T | T | T | T | T |
| 6. crosstalk* | T | T | T | T | T | T | T |
| 6. spectral addressing at scale* | T | T | T | T | T | T | T |
| 7. measurement error* | T | T | T | C | T | T | T |
| 7. measurement time* | T | T | T | C | T | T | T |
| 7. readout back-action on neighbours* | M | M | M | M | M | M | M |
| 8. inter-cell coupling strength* | T | C | T | C | T | T | T |
| 8. inter-cell distance / layout | T | C | T | S | T | T | T |
| 8. interface swap between platforms* | - | - | - | - | - | - | T |
| 9. cell sequence -> per-round error rates* | T | T | T | T | T | T | T |
| 9. circuit noise -> threshold* | T | T | T | T | T | T | T |
| 9. logical error per round* | T | T | T | T | T | T | T |
| 9. logical operations (lattice surgery, magic states) | M | M | M | M | M | M | M |
| 10. synthesis / creation yield | T | T | T | T | T | T | T |
| 10. placement yield and precision* | T | T | M | M | M | M | M |
| 11. wiring and I/O at scale* | T | T | T | T | T | T | T |
| 11. cooling and heat load | T | T | T | T | T | T | T |
| 11. cost per logical qubit | T | T | T | T | T | T | T |
| 11. credible path to scale* | T | T | T | T | T | T | T |
| **end-to-end score (critical S/C/D)** | 1/31 | 9/31 | 1/27 | 9/27 | 1/27 | 1/26 | 1/32 |
- **Gaps for every design (M in every column):** band gap, dielectric,
  paramagnetic impurities, charge-state stability, the electron-spin bath,
  emitter optics, photo-ionisation, readout back-action and logical
  operations. These are the models to add next.
- **Rows still toy everywhere:** initialisation, gates, control, crosstalk,
  composition and threshold. Their inputs or rules are toy in every seed.
  The cell-composition rule (sequential errors and durations) is a toy rule
  until syndrome circuits are compiled per architecture.
- **Literature seeds** (NV, 15N@C60) reach 9 of 27–31 critical aspects; the
  toy seeds reach 1.
