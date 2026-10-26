# Second-opinion review of Phase II

Date: 2026-10-12. This is the automatic second-opinion pass (project rule). It is an
adversarial reading of the six Phase II documents and their data, by the same author. An
independent reviewer remains preferable before any external use.

## Scores

| dimension | confidence | why |
|---|---|---|
| mathematical and technical rigour | **Medium** | see below |
| business viability | **Medium** | the next step is cheap and decisive, but no room-temperature QEC product path exists without four unmeasured capabilities, and the island needs an invention (an LRU) |
| risk and blind spots | **Medium** | the main shared-model risks are named, and each has an experiment |

No dimension is Low, so no further revision round is required. The challenges below were
addressed in the documents during this pass.

**Rigour: strengths.**
- Exact analytical limits are reproduced: slow jumps, motional narrowing, S = 3/2 exit times,
  driven shift.
- PR #12 and #13 were reproduced with zero deviation.
- Every Phase II number is regenerated exactly by committed scripts.
- Lambda is always a ratio with intervals, and it is checked:
  - out of sample (d = 9);
  - boundary-free (rounds slope);
  - against full-manifold trajectories.

**Rigour: weaknesses.**
- The NV CROTs are ideal-selectivity bounds.
- The back-action model is calibrated only to within 2x.
- The twirl correction is a scalar taken from 5-molecule, 3-round trajectories.
- The PL6 benchmark misses the electron-involving coherences.

## The three most important challenges

### 1. The room-temperature "break-even" rows could be read as a positive result

The back-action scan shows margins of 2.35 (phase-flip) and 2.03 ([[5,1,3]]). Both need
back-action reduced 10-100x, with an unmodelled decode overhead, plus three other
undemonstrated capabilities. A reader skimming the decision table could take them as "room
temperature works".

**Response.** Every such row is tagged [W] and called a what-if that "locates the binding
term", not a design (`architecture_comparison.md` §2, `qec_validation.md` §4,
`prototype_specifications.md` P-B). The decision table states "in the model, four capabilities,
none demonstrated at 300 K". The decisive experiment (E1) is framed to refute the route
cheaply.

**Remaining risk.** The pair-decoding overhead could erase the gain. At 300 K the 0 <-> -1 jump
rate is about 6 % per millisecond of extra dark time. That overhead must be modelled before
any design claim. **Action:** listed as the first modelling task after E1.

### 2. The island's Lambda rests on a twirled model with a scalar correction

The trajectory cross-check covers 5 molecules and 3 rounds. The island runs d = 5-9 (49-161
molecules) over 5-9 rounds. Coherent accumulation could grow with rounds: the 3.5 nm
coherent-only ratio rises from 0.27 at 1 round to 1.56 at 3 rounds.

**Response:**
- The corrected value (1.73) is reported next to every headline.
- The model-internal break-even at d = 7 is not significant once corrected.
- The decision does not depend on Lambda > 2: the stop rules are set by H1, H2 and H10.

**Remaining risk.** A Lambda roll-off at larger d from coherent accumulation is not excluded.
**Action:** a longer trajectory run (5 molecules, 5-9 rounds) is the next simulation if the
island passes G2.

### 3. One optical-cycle model sets both room-temperature verdicts

The NV rate model sets candidate B's back-action, and as a labelled proxy it sets candidate
A's scrambling (filter F1). Its rate model reproduces at most half of Unden 2016's measured
decoherence. An error in it moves both room-temperature verdicts together.

**Response:** E1 is specified to measure exactly this quantity on both platforms: NV BX1 and
PL6 S2. The documents name the shared dependency (`experimental_decision.md`, risks).

## Smaller items checked

| item | finding | status |
|---|---|---|
| boundary bias of per-round errors from R = d memories | slope estimates agree (Lambda 2.16 / 2.04 vs 2.08 / 2.14) | resolved (`rounds_slope.json`) |
| statistical spread between two independent Lambda(5→7) runs (2.19 vs 1.97, about 1.5 sigma) | pooled: 2.08 [1.95, 2.22] | resolved |
| computed NV initialisation (p+1 = 0.16) may be pessimistic against measured room-temperature polarisation | B's break-even needs the improved-initialisation what-if (1e-3) either way, so the verdict does not depend on it | noted |
| matched physical memory for the island uses the unmeasured T2n (H2) | labelled model-internal; genuine break-even "not defined" | resolved |
| phase-flip-3 is not a logical qubit | stated wherever it appears; [[5,1,3]] reported alongside | resolved |
| leakage simulator option `reset_clears` was dead code | fixed, with a regression test; no run used it | resolved |
| three results first produced by scratch or inline code | moved into committed scripts, reruns exact | resolved |
| the Reiserer 2016 citation (new) | verified (PRX 6, 021040; arXiv:1603.01602); recorded as abstract-level evidence, not a parameter | resolved |
| cryogenic comparators (NV-13C and SiC divacancy registers at 4 K) not simulated | stated in the 5-10 K row of the decision table | open (out of scope) |
| PL6 electron-involving coherence mismatch (1.6-2.3x) | recorded as a test fixture | open (needs the PRL Supplemental Material) |

## Verdict

The Phase II conclusions follow from the stated models and evidence, and the documents
label their conditionality consistently. The program meets the directive's success
criterion: a rigorously identified decisive experiment (E1; H10 plus M4a), with no
manufactured Lambda.

The highest-value open modelling task is the pair-decoding overhead at 300 K. It decides
whether E1's best outcome actually opens a design.
