# AlphaQChip: verification capabilities (public summary)

October 2026.

**Public-safe.** It contains no protocol parameters, no unpublished predictions and no
partner information.

## What AlphaQChip is

A research framework that tests proposed spin-qubit architectures against published
measurements before anyone builds hardware. It does not claim working hardware. It has run
no experiment of its own, and its physics conclusions are model predictions until a laboratory
measures them.

## What it can verify today

| capability | what it does | how it is checked |
|---|---|---|
| reproducible results | every committed number can be regenerated from the code at its commit | an automated harness reran 20 analyses of five development stages and compared ~16,700 numbers to the stored values (tolerance 1e-9) |
| a claim registry | every physical claim carries its source paper, specimen, temperature, code, output, commit, limitations and current validity; replaced claims stay visible with their successor | schema and link validation in continuous integration |
| an evidence-coverage check | flags when a quantity is treated as unknown although a measurement of it is already in the project's literature library | it caught the kind of omission that affected an earlier stage (a published nuclear-coherence measurement had been overlooked) |
| decoder cross-checks | compares a standard matching decoder with an exact maximum-likelihood decoder and an independent simulator | found and fixed a merge artefact in a widely used decoding library's model construction that inflated small-code error rates under correlated noise |
| pre-registered experiment analysis | pass/fail criteria are frozen and hashed before data exist; the analysis package is standalone and open to the partner laboratory | synthetic datasets, including deliberately misleading artefacts, test that false positives cannot pass |

## How we work with laboratories

- **Pre-registration.** Criteria are frozen before any data, and payment never depends on the
  outcome.
- **The partner runs the analysis.** It receives the analysis software and reruns it on its
  own data.
- **Agreements first.** Confidentiality, intellectual-property and export-control steps
  precede any technical exchange.

## Status

- **No experiment has been run and no laboratory partnership exists.**
- **External review of the code and physics is open, and no reviews have been received.**
