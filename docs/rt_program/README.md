# Room-temperature logical-qubit research program: reproducible package

Branch `rt-logical-qubit` (stacked on PR #11). The program's ten phases and their outputs. Run
everything from the repository root with `PYTHONPATH=src` and the project venv.

| # | deliverable | files | command |
|---|---|---|---|
| 1 | evidence database (64 records, full metadata and provenance) | `configs/evidence/*.yaml`, `docs/rt_program/evidence_table.md` | `python scripts/rt_evidence_table.py > docs/rt_program/evidence_table.md` |
| 2 | Hamiltonian and open-system modules | `spin/registers.py`, `spin/nv_dd_gates.py`, `spin/nv_photophysics.py`, `spin/nv_relaxation.py`, `qec/nv_rt_register.py`, `qec/statevector.py` | — |
| 3 | benchmarks against analytical, independent-solver and experimental results | `docs/rt_program/methods.md`, `results/rt_program/validation.json`, `tests/unit/test_rt_nv.py`, `tests/unit/test_registers.py` | `python scripts/rt_validation.py`; `pytest tests/unit/test_rt_nv.py tests/unit/test_registers.py` |
| 4 | machine-readable noise channels | `results/rt_program/noise_channels.json`, `results/rt_program/circuits/*.stim` | `python scripts/rt_noise_channels.py` |
| 5 | QEC circuits, decoders, statistics | `qec/nv_rt_register.py`; `results/rt_program/nv_slice.{json,md}`, `platform_slices.{json,md}` | `python scripts/rt_nv_slice.py` (~17 min); `python scripts/rt_platform_slices.py` |
| 6 | reproducible searches (seeds, versions, environment) | every result JSON records seed, shots, commit and package versions | — |
| 7 | Pareto frontier | `results/rt_program/pareto.{json,md}` | `python scripts/rt_pareto.py` |
| 8–9 | prototype specification and characterisation plan | `docs/rt_program/prototype_and_experiments.md`, `results/rt_program/predictions.json` | `python scripts/rt_predictions.py` |
| 10 | falsification report and the three reviews | `docs/rt_program/falsification_and_reviews.md`, `results/rt_program/reviews.json` | `python scripts/rt_reviews.py` |
| 11 | go/no-go | `docs/rt_program/go_no_go.md` | — |
| — | Phase 0 audit (R1–R5 reproduced, optimistic approximations quantified) | `results/baseline_2026-10-11/phase0_audit.json` | `python scripts/rt_phase0_audit.py` |
| — | Phase 3 ab initio (Fermi contact, basis convergence) | `results/rt_program/ab_initio.json`, `docs/rt_program/ab_initio.md` | `python scripts/rt_ab_initio.py` |
| — | architectures A/B/C | `docs/rt_program/architectures.md` | — |
| — | N@C₆₀–C₉H₈O full preprint (2026-10-12): evidence, spectra benchmark, orientation, screens, T2 requirement, qudit code | `docs/rt_program/c9h8o_update.md`, `results/rt_program/c9h8o_update.json` | `PYTHONPATH=src:scripts python scripts/rt_c9h8o_update.py` |
| — | plots | `results/rt_program/figures/*.png` | `python scripts/rt_figures.py` |

**Snapshot.** `docs/rt_program/data/` holds the exact JSON and Markdown outputs and Stim circuits the documents quote (the run directory `results/` is gitignored); `docs/rt_program/figures/` the plots.

**Gate.** `configs/verification/gate_v1.yaml` was committed (2969254) before any platform was
scored. Results name the gate version they used.

**Rules that hold throughout:**
- **No transfer between conditions.** No value is transferred between compounds, hosts or
  temperatures without a "transferred" label. Abstract-only records never become parameters.
- **Bound vs what-if.** The bound sets unknown error sources to zero. What-if values are
  labelled.
- **Pauli twirling is checked.** It is compared against coherent state-vector trajectories,
  never assumed.
- **Correlated errors are sampled per shot.** They are not converted into independent channels.
  The independent-marginal model is used only to build the matching decoder.
