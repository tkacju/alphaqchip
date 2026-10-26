# Second opinion and adversarial review

Date: 2026-10-12. This follows the project rule: every significant output gets a second-opinion
pass scored on technical rigour, business viability and risk/blind spots. Any Low score is
revised, up to three rounds.

## Adversarial stress tests (computed)

Source: `data/adversarial.md`, `scripts/arch_adversarial.py`. Surface code, Lambda from
d = 5 to 7:

| attack | Lambda | reading |
|---|---|---|
| none (baseline) | 2.73 | |
| deuteron bath 3x worse than CCE (T2_dd / 3, quasi-static rms x3) | **1.28** | the margin rests on the CCE 2H prediction |
| the same with 3x frequency tracking | 2.21 | tracking recovers most of it |
| correlated readout failures (2 % floor) | 2.05 | NV charge-state checks are needed |
| unmodelled S = 3/2 leakage (+5e-4 per CZ) | 2.28 | leakage reduction is worth designing |
| decoder model mis-scaled 0.5x / 2x | 2.58 / 2.61 | robust to decoder calibration |

## Round 1 scores

| dimension | score | why |
|---|---|---|
| technical rigour | **Medium-High** | see below |
| business viability | **Low** | see below |
| risk / blind spots | **Medium** | see below |

**Technical rigour, strengths:**
- every result is reproducible from committed code (seeded, hash-independent);
- cross-checks: OU time-domain vs spectral to 1e-5; Stim calibration reproduced; exact gate
  simulations with an ideal-limit check of 1.3e-5; the CCE reruns are identical;
- 24 regression tests, one per bug found;
- measured, computed and assumed values are tagged throughout.

**Technical rigour, limits:**
- leakage is not tracked in Stim; it was stress-tested instead;
- readout shots are assumed independent;
- the model solid is not a measured structure (a factor of 3 in proton T2);
- 2D crosstalk isolation is open.

**Business viability.** The only feasible logical-qubit route:
- needs 5-10 K;
- competes with NV-13C registers, which have already run a fault-tolerant protocol (Abobeih
  et al. 2022);
- has an 18-24-month critical path through single-molecule readout (EUR 0.25-0.5M) before any
  differentiator is shown.

**Risk / blind spots:**
- the deuteron-bath dependence (Lambda 1.28 at 3x worse);
- 2D crosstalk;
- the T2(T) contradiction (F11);
- the photostability evidence is one measured observation at 300 K (Pinto 2020).

### The three most important challenges

1. **Is the surviving architecture real, or an artefact of optimistic unmeasured inputs?**
   - It needs nine hypotheses.
   - Its margin collapses to 1.28 if the deuteron bath is 3x worse than the CCE predicts.
   - Answer: present every Lambda as conditional, and make the two cheapest decisive
     experiments (M1, M4a: EUR 40-80k, 3 months) the immediate plan. Do not commit fabrication
     money before the evidence list in G is met.
2. **Why molecules at 5 K, when NV-13C already works at 4 K?**
   - The case must rest on chemistry-defined registers, MHz electron gates and qubit density
     per NV. None is demonstrated.
   - Answer: M5 is the test of the differentiator; claim nothing to investors before it.
3. **Is the room-temperature closure too strong?** It rests on two independent pieces of
   evidence:
   - a computed bound: readout x T1, where T1 = 174 us is measured and the readout time comes
     from measured NV statistics;
   - a measured loss of the single-molecule signal at 300 K.

   Either would suffice. The closure is scoped to N@C60-type electron qubits and to the readout
   routes in the evidence base. A new readout physics, or a molecule with T1 >= 100 ms at
   300 K, would reopen it (G, "what would change this decision").

## Revision (round 2): business viability

The Low score came from tying all value to the cryogenic logical-qubit route. The revised plan
(`commercialisation_ip.md`, `G_decision.md`) separates three value streams:
1. **Now:** paid coherence diagnostics and evidence audits for molecular-spin and materials
   labs and hardware developers. These are the modules already built; M1-M3 are example
   deliverables.
2. **Near term:** room-temperature sensing with purified or deuterated endofullerene material,
   the derivative's demonstrated use, with M1 as the lever. This is not our IP; partnering
   only.
3. **Gated research:** the 5-10 K nuclear-memory island. Go/no-go is decided at month 3
   (M4a + M1) and again at month 12 (M4b).

## Round 2 scores

| dimension | score | change |
|---|---|---|
| technical rigour | Medium-High | unchanged; limits listed above |
| business viability | **Medium** | revenue no longer depends on the cryogenic route; the logical-qubit path is staged with cheap early exits |
| risk / blind spots | Medium | unchanged; each risk now has a named test (M1, M3, M4a, the crosstalk simulation) |

No Low scores remain, so no third round.

## Process checks against the program's rules

| rule | status |
|---|---|
| preserve validated results; never overwrite historical measurements | 7 evidence records added, none edited; earlier data untouched (the RT program's files are not regenerated) |
| separate measured, calculated, assumed and hypothetical | tags in every deliverable; evidence records carry provenance and verified_from |
| cross-check calculations; test convergence | the cross-checks listed above; CCE convergence in E |
| a regression test for every bug | 24 tests in `tests/unit/test_arch.py` |
| commit results reproducibly | all data under `docs/arch_program/data`, with the large table gzip-compressed |
| dedicated branch; merge nothing without approval | `architecture-breakthrough`, stacked on PR #12; nothing merged |
| no undeclared isotope or host transfers | A(15N) is declared [T]; the CCE solid is labelled a model [A] |
| do not assume optimal control can fix an uncontrollable system | the Lie dimension is checked first; the symmetric cluster is shown uncontrollable |
| no hybrid interface called validated | NV readout of the derivative is a hypothesis (M4b) |
| distinguish projection from achievement | every Lambda is a conditional projection |
