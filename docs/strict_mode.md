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

  The flip terms are counted as independent per-qubit errors, with spin-½ statistics. Both are
  optimistic. The device screens recompute them with each spin's own statistics, and can
  sample the correlated flips exactly (section "Device-level screens").
- **Couplings are point dipoles.** A partner's every transition out of its qubit states (not
  only the qubit line) must be detuned from the molecule by the secular factor.
- **QEC model** (since 2026-10-10):
  - a rotated surface-code memory in **both the X and Z bases**; the lower threshold counts;
  - a Stim circuit with one depolarising channel per Clifford and flips at measurement and
    reset;
  - idle noise with its **Pauli split** (twirled T₁/T₂ damping; spin flips are Z errors);
  - MWPM decoding.

  Dephasing-dominated idling limits the X-basis memory. Leakage counts as depolarising noise.

## Device-level screens (added 2026-10-11)

**Why.** The bound treats every spin as a two-level qubit whose gates fail only by
decoherence, and counts every spin flip as a spin-½ flip. A deep simulation of the best strict
candidate showed what this abstraction misses (`outputs/2026-10-11_deep-simulation-R4.md` in
the project folder). `alphaqchip.strict.device_screens` checks it for every N@C₆₀ design, from
the design's data and its bound evaluation.

**The four screens:**

| screen | what is simulated | fails when |
|---|---|---|
| **level structure** | the pipeline's own pulse on every level of an S > ½ spin (`spin.device_sim`), from the measured static splitting (N@C₆₀: degenerate lines, Morton 2006 / Tóth 2008) | the gate-set error (X and X/2, best pulse family and encoding) exceeds the budget; requirements: the splitting needed, a polarised ¹⁵N, the partner drive |
| **spectral crowding** | the same pulses averaged over the line spread from always-on couplings to spins in random states (the lattice; the partner's state during swaps), with the best echo timing | the error exceeds the budget; requirement: the Rabi frequency needed and the splitting it then takes |
| **frequency plan** | every pair within six shells under the design's frequency pattern (hyperfine pair on a checkerboard, or a linear gradient in its best direction) | unrefocusable ZZ (pairs a selective echo cannot separate) plus flip-flop exchange exceed the budget per molecule per round, or a gradient's field range exceeds the operating field |
| **device QEC** | the idle error recomputed with each spin's own flip statistics (`spin.flip_statistics`: jumps by \|Δm\|, leakage removed by an ideal reduction step), then the same calibration as the bound; optionally Λ with correlated flips (`qec.correlated`) | the threshold scale drops below 1 (or Λ ≤ 1) |

**Statuses.** Each screen reports **pass**, **fail** (on measured data) or **requirement**
(passes only if an unmeasured quantity reaches a stated value).

**Budget.** The design's requirement when its bound reaches threshold: every unknown error
must reach it, so every device error must too. Otherwise 1×10⁻³.

**Choices within the data.** Within the data's allowed ranges (the S = 3/2 relaxation bracket,
the encoding), the screens take the most favourable choice, as the bound does.

**How results change.**
- `StrictResult.device` holds the report.
- `StrictResult.candidate_status` is one of: `candidate` (bound ≥ 1 and every screen passes),
  `conditional` (passes only through requirements), `fails device screens`,
  `below threshold`, `not screened`.
- The strict search (`SearchSettings.device_screens`) runs the fast screens on every design.
  In `enforce` mode (the default) a design that reaches threshold in the bound but fails them
  becomes a constraint violation, graded by how far it misses.

The bound itself is unchanged and stays the two-level result.

**Cost.** Fast screens add about 1 s to a design's strict evaluation (about 20 s). Full
screens, with the requirement scans, add about 25 s. The device QEC adds a calibration (about
30–60 s); by default it runs only for designs whose bound reaches threshold.

## What it does not do

- **A bound is not a prediction.** It says what the known data allow. A design with many
  unknowns can have a high bound and little evidence; read it together with the coverage.
- **A requirement is a target for an experiment, not a finding.**
- **Transferred values are used as data.** Each is listed, because a value measured in
  another host, at another temperature or on an ensemble can differ for a single device.
