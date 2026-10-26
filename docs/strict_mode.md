# Strict evaluation: no placeholder value in any result

```python
from alphaqchip.strict.evaluate import StrictSettings, evaluate_strict, single_requirements

result = evaluate_strict(candidate)          # bound, requirement, data coverage, audit
print(result.verdict)
single_requirements(candidate)               # what each unknown alone must reach
```

**Why.** The shipped seeds and many sourced configs still contain TOY or heuristic values:
cost, readout of a molecule never read out, a control error nobody measured. The
ordinary pipeline evaluates them under the TOY banner. The strict evaluation
(`alphaqchip.strict`, 2026-10-09) never uses such a value. It reports two numbers that
need no guess, plus how much of the design rests on data.

## Status of every input

Each value in a design gets a status from its provenance (`strict.inputs.input_status`):

| status | provenance |
|---|---|
| measured | literature, experiment, physical constant |
| transferred | measured under other conditions; `conditions.transferred_from` names them (e.g. "CS₂ solution", "10 K, ensemble", "bulk diamond") |
| computed | simulation, or derived from other values |
| design | a design choice (geometry, field, temperature, the structure of the cell) |
| stand-in | a bound or requirement value put in by the strict evaluation (`SourceType.BOUND`, `SourceType.REQUIREMENT`) |
| unknown | toy, heuristic, expert estimate, surrogate |

## Unknowns become slots

`strict.inputs.prepare` lists every unknown the cell depends on as a *slot*:
- values with an unknown status;
- values the design leaves out although its cell needs them:
  - a gate with neither a measured error nor a measured control error;
  - a readout or initialisation with no measured error or duration;
  - a component without coherence data;
  - a coherence measured at another temperature with no measured temperature law;
  - crosstalk that has not been characterised;
  - a hyperfine-selective pulse whose duration is not given. The default factor is a
    TOY rule.

Fabrication, cost and scale-out inputs are outside the strict evaluation and are removed.
So are unknown values of operations or components the cell never uses.

Some unknowns cannot be bounded: spin parameters, couplings, geometry, operating
conditions, and the g factor an electron needs for a dipolar coupling. A design that
depends on such an unknown is **refused** with the reason.

## Two scenarios, one audit

`strict.inputs.substitute` fills every slot with an explicit stand-in:

| slot | bound | requirement |
|---|---|---|
| error (gate, control, readout, initialisation, crosstalk) | 0 | ε, common to all |
| duration | 0 | 0 |
| coherence | unlimited (10⁶ s; the T₁ limit and hyperfine dephasing from known data still apply) | unlimited |

`strict.evaluate.evaluate_strict` then runs the physics stages and the circuit-level surface
code (Stim + PyMatching). Every input sits at its stated value (`Pipeline.evaluate(...,
nominal=True)`), so there is no Monte Carlo noise. The evaluation reports:

1. **Bound**: the threshold scale with every unknown at its optimistic limit. Below 1, known
   data alone rule the design out.
2. **Requirement**: the common error ε of all unknown errors at which the threshold scale is 1
   (secant search on 1/scale, which is nearly linear in ε). `single_requirements` gives each
   unknown alone, with the others perfect. That is an upper limit per part.
3. **Data coverage**: the dossier's critical aspects that are sourced, computed or set by
   design (`docs/dossier.md`). Stand-ins count as missing.

**The audit.** The threshold scale must carry no toy taint, and every input it was computed
from must be measured, transferred, computed, design or a stand-in. Otherwise the result is
refused, with the inputs or the TOY rule named. `tests/unit/test_strict.py` checks this, and
checks that the audit catches a design evaluated without the strict preparation.

`StrictSettings(control="requirement")` also turns measured control errors into slots. That
asks what the physics allows if control could be improved. Measured total errors stay.

## Model assumptions (not values)

These hold for every design alike and are stated with every result
(`strict.evaluate.MODEL_ASSUMPTIONS`):

- **Errors along a cell sequence are independent.** p = 1 − Π(1 − pᵢ); durations add. The
  QEC round is reset + 2 × 1q + 4 × 2q + measurement. In strict mode this composition is a
  stated assumption, not a TOY rule (`ToyPhysicsSettings.strict`); every other TOY rule
  still taints.
- **Gate error** = control error composed with the coherence-limited error of every target
  during the gate. π-pulse and CZ (1/2J) durations come from drive and coupling strengths.
- **Idle error** per round comes from T₁ and T₂ (Pauli-twirled amplitude and phase damping).
- **Dephasing by flips of coupled spins** follows the telegraph model (flips at 1/(2T₁), each
  shifting the frequency by ±π × the coupling):
  - a nucleus by its hyperfine-coupled electron;
  - an electron by a partner spin coupled to it inside the cell
    (`ToyPhysicsSettings.electron_telegraph_dephasing`);
  - the data electron by the identical spins of the neighbouring cells, summed over a square
    lattice (`neighbour_flip_dephasing`);
  - the data electron by the partner spins of the neighbouring cells, through their cross
    couplings J_pe (r³/2)|1 − 3r²/d²|/d³ (same setting; added 2026-10-10).

  The flip terms are counted as independent per-qubit errors. One flip dephasing several
  neighbours at once is a correlated error, which the circuit model does not contain, so this
  treatment is optimistic.
- **Couplings are point dipoles.** A partner's every transition out of its qubit states (not
  only the qubit line) must be detuned from the molecule by the secular factor.
- **QEC model** (since 2026-10-10):
  - a rotated surface-code memory in **both the X and Z bases**; the lower threshold counts;
  - a Stim circuit with one depolarising channel per Clifford and flips at measurement and
    reset;
  - idle noise with its **Pauli split** (twirled T₁/T₂ damping; spin flips are Z errors);
  - MWPM decoding.

  Dephasing-dominated idling limits the X-basis memory. Leakage counts as depolarising noise.

## What it does not do

- **A bound is not a prediction.** It says what the known data allow. A design with many
  unknowns can have a high bound and little evidence; read it together with the coverage.
- **A requirement is a target for an experiment, not a finding.**
- **Transferred values are used as data.** Each is listed, because a value measured in
  another host, at another temperature or on an ensemble can differ for a single device.
