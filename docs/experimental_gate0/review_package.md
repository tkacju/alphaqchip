# External review package (Gate 0, WS3 / WS6-D)

**Status: OPEN.**
- No external reviewer has been engaged and no external comment exists.
- `reviews/` is empty apart from its README.
- The internal second opinions in `docs/phase4/internal_second_opinion.md` and `decision.md`
  are self-reviews by the same author and do not count.

**What a review needs.** It examines the code, not only the documents. Every item below names
the file and function to read and the command that reproduces the number. A claim fails the
review if the reviewer can show:
- the code does not compute what the document says; or
- the stated limitation hides a larger effect; or
- the number does not reproduce.

**Setup** (any machine, ~10 min, Python 3.11+):

```
git clone <repository> && cd alphaqchip && git checkout experimental-gate0
python -m venv .venv && .venv/bin/pip install -e ".[dev,cpu]"
PYTHONPATH=src .venv/bin/python -m pytest -q          # 600+ tests, ~2 min
```

**The claim registry** (`configs/registry/claims.yaml`, rendered in `claim_registry.md`)
gives each claim's code, output, commit, limitations and status. Reviewers cite claim ids.

## Reviewer 1: quantum control and interaction bounds

**Profile:** optimal control, Lie-algebraic controllability, spin-qubit gate design.

| # | challenge | claims | read | reproduce | what would refute it |
|---|---|---|---|---|---|
| 1.1 | **The NV-pair no-go at 300 K.** Is t >= 1/(2 A_eff) a valid lower bound for every control within the stated control space? Is that space (arbitrarily fast local control of the electron and of the pair as a whole) larger than every realistic MW/RF/DD scheme, and smaller than any scheme that escapes the bound? | P4-INTERACTION-BOUND | `src/alphaqchip/phase4/nv_control.py` (`interaction_bound`, the majorization argument in `docs/phase4/alternative_nv_control.md` §4) | `PYTHONPATH=src python scripts/phase4_nv_control.py part2 part3 part4` | a control in the stated space that beats the bound; a flaw in the Schur-Horn step; a mediator that the space excludes but hardware allows |
| 1.2 | **Electron relaxation counted as gate failure.** Is every T1 jump during an entangling gate a failure of that gate? Some jumps (e.g. into +1, 50-67 %) could be heralded or corrected. | P4-INTERACTION-BOUND, RT-NOGO-300K | `nv_control.py` (T1 floor), `src/alphaqchip/qec/nv_rt_register.py` (`NoiseSampler.dark`) | as above | an error-detecting construction that converts most jumps into erasures and moves the 300 K floor below budget |
| 1.3 | **The axis-mismatch finding.** Is the 0.28-0.88 fidelity of Phase III's CNOT a property of the physics, or of the specific pulse ordering? | P4-CNOT-AXIS, P3-CNOT-COST | `nv_control.py` (DD unitaries, `pair_system`) | `scripts/phase4_nv_control.py part1` | a common-axis RF construction that reaches > 0.99 |
| 1.4 | **Controllability.** Commutant dimension 1 for real pairs. Is the test numerically robust, and does Z_L(2 dphi) follow? | P4-AZIMUTH-ZL | `nv_control.commutant_dimension` | `tests/unit/test_phase4.py::test_interaction_bound_and_controllability` | a conserved quantity the test misses |
| 1.5 | **E1 mapping feasibility.** Can the correlator mapping (electron pi/2, CROT, electron pi/2, phase steps) be calibrated on a real register to the assumed mapping contrast 0.9? | E1 design | `e1_partner_protocol.md` §4, `src/alphaqchip/phase4/e1_sequence.py` | — | a reason the mapping contrast is << 0.9, or a quadrature-selection error the phase cycle does not remove |

## Reviewer 2: open quantum systems and QEC

**Profile:** circuit-level QEC simulation, decoders, Lindblad and channel modelling.

| # | challenge | claims | read | reproduce | what would refute it |
|---|---|---|---|---|---|
| 2.1 | **The decoder artefact and its fix.** Is the maximum-likelihood merge correct? Are the corrected Lambda 3->5 values right, and is the census of affected builders complete? | G0-DECODER-FIX, G0-LAMBDA35-CORRECTED, G0-D5-UNAFFECTED | `src/alphaqchip/qec/dem_matching.py`, `qec/exact_ml.py`, `scripts/gate0_decoder_audit.py` | `PYTHONPATH=src python scripts/gate0_decoder_audit.py` (40 s); `pytest tests/unit/test_dem_matching.py` | a conflicting parallel edge at d >= 5 in any builder; an error in the dynamic program; an exact-decoder failure value that is not reproduced |
| 2.2 | **Reproducibility of PRs #12-#16.** | all | `scripts/gate0_reproduce.py`, `docs/experimental_gate0/data/reproduction.json` | `python scripts/gate0_reproduce.py --scratch /tmp/r` (~30 min) | a committed number that does not reproduce in legacy mode |
| 2.3 | **The island under the complete flag-reset channel.** Lambda 1.3-1.7. Are the residual-flag inversion, the echo and the periodic sampler right? | P4-FLAG-RESIDUAL, P4-ECHO-DEPHASING, P4-ISLAND-LAMBDA | `src/alphaqchip/phase4/flag_channel.py`, `phase4/island_sampler.py` | `tests/unit/test_phase4.py`; `scripts/phase4_island_repair.py G3` (~25 min) | a channel element (e.g. the flag-state draw) that is mis-modelled, so the island is better or worse |
| 2.4 | **The fullerene flag-reset assumptions.** Are the NV-mediated reset (8.9 us; 0.972 / 1.65e-3) and the measured NV initialisation (0.3 %, Robledo 2011) applied correctly? | P4-NV-MEDIATED-RESET, LIT-ROBLEDO2011-NV | `flag_channel.py` (`molecule_reset`, `nv_reset`) | `scripts/phase4_flag_channel.py` (~35 min) | a reset mechanism the model omits; a post-selection in Robledo 2011 that does not transfer |
| 2.5 | **Exposure-channel convergence** (new in Gate 0). Is one continuous block per exposure the right model? Composing 200-repetition blocks underestimated the flip SQ rate by 8.6 %. | G0-E1-BLOCK-CONVERGENCE | `scripts/gate0_e1_predictions.py` (`convergence`), `alphaqchip.phase4.nv_register.readout_channel` | `PYTHONPATH=src python scripts/gate0_e1_predictions.py` (3 s) | non-convergence at larger blocks; an electron state carried across shots that the model resets |
| 2.6 | **The E1 statistics.** Are the estimator, the delta-method and profile intervals, and the gates sound? Can a false protection signal pass? | G0-E1-DESIGN | `src/e1_analysis/` | `pytest tests/unit/test_e1_analysis.py`; `python -m e1_analysis simulate --scenario spurious` then `analyze` | a data-generating process with no protection that passes T1 |

## Reviewer 3: spin spectroscopy and materials (EPR/ENDOR, NV)

**Profile:** pulsed EPR/ENDOR of endohedral fullerenes; NV sample preparation and
characterisation.

| # | challenge | claims | read | reproduce | what would refute it |
|---|---|---|---|---|---|
| 3.1 | **Brown 2011, read correctly?** 0.88 is a two-way process fidelity against a Hahn reference; 0.937 is a BB1 +X state fidelity, not a process fidelity. | LIT-BROWN2011-TRANSFER, STRICT-TRANSFER-ERROR | `fullerene_gate.md` §1 | — | a misreading of the paper |
| 3.2 | **What ensemble transfer data say about a single-molecule swap.** The decomposition: an electron-decoherence floor of 1.6-3.0 % one-way, BB1 share 38 %, and scaling to the island. | G0-SWAP-CONSTRAINT | `scripts/gate0_fullerene_gate.py` parts A-B | `PYTHONPATH=src python scripts/gate0_fullerene_gate.py` | a dominant error mechanism the decomposition omits |
| 3.3 | **Specimens.** Can the 14N-C9H8O derivative be made deuterated and 15N-labelled? What would its T2e and T2n be at 5 K? Is the m_S = +-3/2 storage manifold accessible in a powder (orientation, D' = 17 MHz)? | P-14N-T2N-DERIVATIVE, P-DERIVATIVE-ELECTRON-T2 | `specimens.yaml`, `m4a_specification.md` | — | a chemical or spectroscopic reason the M4a protocol cannot work as written |
| 3.4 | **Preparing and reading a protected pair** in natural-abundance diamond at room temperature. Are the yield (9.9 %), the identification signatures and the pair polarisation (p_n ~ 0.8) realistic? | P4-E1-YIELD, G0-E1-DESIGN | `e1_partner_protocol.md` §2-6, `scripts/phase4_e1.py` (yield) | `scripts/phase4_e1.py` (~1 min) | experience showing pair identification or polarisation fails at room temperature |
| 3.5 | **Single-molecule NV readout of N@C60.** Is the gap between Pinto 2020 (averaged DEER at 4.7 K) and the island's single-shot readout correctly characterised? | P-SINGLE-MOLECULE-READOUT | `claim_registry.md` (parameter acknowledgements) | — | a published single-shot readout of an endohedral fullerene spin |

## How to submit

Copy `reviews/TEMPLATE.md` to `reviews/<reviewer-id>_<date>.md`, fill it in and send it back.

The registry links a claim to a review only through a file in `reviews/`
(`independent_check: external_review` requires one). A test enforces this, so no claim can
show an external review that does not exist.
