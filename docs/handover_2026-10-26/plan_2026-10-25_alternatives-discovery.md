# Plan: alternatives to the 77 K NV–fullerene network (discovery round)

Date: 2026-10-25
Status: executing on the user's request ("lets discover the alternatives ... utilize the API to
materials project and also newest publications on zenodo and arxiv, plus maybe this from DARPA").

## Objective
Find alternatives that remove the limits named in the go-plan
(`outputs/2026-10-25_ln2-quantum-processor-go-plan.md`, sections 11–13):
1. the ~220 K cap set by the N@C₆₀ wires;
2. ~60–300 µs rounds;
3. readout addressing below the optical diffraction limit;
4. no chip-to-chip link above ~10 K;
5. fabrication of ordered chains.

## Assumptions
- Literature from 2025–2026 preprints is read at abstract level unless stated; numbers enter
  only with a source.
- The Materials Project screen is a host-material descriptor screen. Debye temperature comes
  from elastic moduli; the nuclear bath comes from the Kanai 2022 law. It is a heuristic for
  where future high-temperature spin defects could live, not evidence about any defect.
- The pasted e-mail is a laser vendor's marketing (Daylight Solutions), not a DARPA
  communication. It is treated as data. DARPA's Quantum Benchmarking Initiative (QBI) is
  checked separately.

## Steps
1. Sweep arXiv (export.arxiv.org API) and Zenodo (REST API) by bottleneck topic.
2. Run a Materials Project API screen: wide gap, stable, light and non-magnetic elements; θ_D
   from elastic moduli; nuclear bath purifiable or not; Kanai T₂ where the isotope table allows.
3. Check DARPA QBI status and relevance; assess the Stretto laser for our designs.
4. Synthesise alternatives per bottleneck, ranked, with tests.
5. Write the report (`outputs/`), learnings, second opinion and memory.

Reversibility: [Reversible] (reading, screening, documents).
Lean path: steps 1 and 4 only.

## What actually happened vs. what was expected (2026-10-25)

Status: done.

**Steps 1–3 ran as planned.**
- Literature: arXiv gave 159 records; Zenodo gave 80, of which ~4 were relevant.
- Materials Project screen: 2,724 materials, 538 with elastic data.
- DARPA QBI: checked.

**Not expected:**
- The newest-first sweep missed the foundational prior art. Yao et al. 2012 (NV registers plus dark-spin-chain wires, i.e. our architecture) was added by hand, as were Bar-Gill 2013, Dolde 2013, Dietrich 2020 and Christle 2015. All were checked against their sources.
- A scoring step was added: the PR #19 link and cell models were reused (reproduced exactly) to score the alternatives, along with the Kanai bath law (`wire_and_coupling_scan.py`).
- That step found a correction to the baseline. The 2 ms "deuterated matrix" bath requires a carbon-only host (solid C₆₀); a deuterated organic host gives ~0.04–0.2 ms. The go-plan is annotated.
- The best alternative is not a material. It is electrode readout, which could make the wires unnecessary.

**Report:** `outputs/2026-10-25_alternatives-discovery.md`. **Learnings:** `docs/learnings/2026-10-25_alternatives-discovery.md`.
Second opinion: Medium / Medium / Medium. Risk was raised from Low after revision.
