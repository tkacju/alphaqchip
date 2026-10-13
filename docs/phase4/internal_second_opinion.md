# Internal second-opinion pass (Phase IV), not peer review

Date: 2026-10-13. This is the project's automatic second-opinion pass, by the same author.
**It does not count toward the external review gate** (`external_review_package.md`), which
stays OPEN.

## Scores

| dimension | confidence | why |
|---|---|---|
| mathematical and technical rigour | **Medium-High** | below |
| business viability | **Low** | no room-temperature path; the island depends on single-molecule capabilities that do not exist |
| risk and blind spots | **Medium** | below |

**Rigour, strengths:**
- every new channel reproduces Phase III where it should, before changing anything;
- the two QEC implementations agree under common assumptions;
- the negative NV result rests on a lower bound plus measured T1, not on a gate design.

**Rigour, weaknesses:**
- the island still inherits H1-H9;
- the T1-jump channel inside NV gates is a floor, not a trajectory simulation;
- the yield model's contact terms are parametric.

**Business viability is Low.** No revision can raise it: it reflects the physics outcome.
Revising the documents would not change it.

## The three most important challenges

1. **Is the island verdict ("conditional, weakened") too generous?**
   - It survives only in the best protocol, by 15-25 % on a model-internal comparison.
   - It fails under the coherent-addition bound.
   - The swap error, the one parameter with a measurement anywhere near it, is off by
     ~30-50x in the island's favour.
   - A sceptical reader could call it NO-GO now.
   - The documents state it as CONDITIONAL, with M4a and single-molecule feasibility as stop
     gates and no spend beyond them. That is the defensible minimum.
2. **Does E1 matter if it cannot reopen QEC?**
   - It validates the readout model behind every room-temperature number.
   - It tests the newly found dark-state structure.
   - Its outcome is publishable.
   - It does not move the processor roadmap. The decision document says so explicitly.
3. **Are the solver results informative?**
   - GRAPE and CRAB did not find a high-fidelity syndrome map at 2-6x the bound (best 0.69).
     That does not prove none exists.
   - The 300 K conclusion rests on the bound, not on the solvers.
   - The documents present the solvers as an upper bracket only.

## Smaller items

| item | status |
|---|---|
| my own channel-averaging bug in the first E1 run | found and fixed; zero-quantum results unaffected; documented |
| the island's "random computational state" on return (X and Z each 1/2) | conservative; unchanged from Phase III |
| erasure-aware decoding | implemented; small gain, because false heralds dominate |
| composite or adiabatic pulses for the flag and the NV-mediated reset | not modelled (an upside) |
| DFT hyperfine tensors | not used; the yield is robust to symmetric model errors of 15-30 % |
