# Experimental Gate 0: decision and answers

Date: 2026-10-13. Branch `experimental-gate0`, stacked on `phase4-validation` (PR #16).
Nothing is merged.

## Three-line summary

1. **The repository is corrected and auditable.**
   - **The d = 3 decoder artefact is fixed** (a reproducible legacy mode is kept), and PRs
     #12-#16 reproduce.
   - **Every headline claim is in a registry** with its source, code, commit, validity and
     successor.
   - **An evidence-coverage check** now catches overlooked literature.
2. **E1 is ready to send to a laboratory** once NDA, IP and export screening are done:
   - a redesigned protocol;
   - frozen pre-registered criteria (SHA-256 `b19474b1...`);
   - a standalone analysis package, shown to run alone;
   - a draft RFQ.
3. **The 5 K island is gated closed until real material and partners exist.** The ensemble
   transfer data (Brown 2011, now read correctly) put the island's swap in the region where
   Lambda < 1.3. M4a can decide, but the derivative's source is not established and needs
   restricted-party screening.

## The seven questions

### 1. What is ready to send to an external laboratory?

| package | ready? | blocked by |
|---|---|---|
| **E1**: `e1_partner_protocol.md`, the tarball from `scripts/gate0_export_e1_package.py` (analysis package, frozen criteria, synthetic example data) and `e1_rfq.md` | **yes, content-complete** | NDA, IP review and export screening (`collaboration_gating.md` §1); then a candidate laboratory |
| **External review**: `review_package.md`, three code-level checklists | **yes** | NDA; reviewer identification |
| **M4a**: `m4a_specification.md` | the specification and the control part (reproducing Brown 2011 on pristine 15N@C60) can be quoted | the derivative: no cleared source (restricted-party question or EU synthesis) |
| single-molecule work (M4b) | no | M4a, and stop rule 5 |

### 2. Which claims are independently verified?

**No project claim is independently verified:**
- no laboratory has measured anything for this project;
- no external reviewer has examined it (the gate is OPEN; `reviews/` is empty).

**What is verified independently of the project** are the five published measurements it
relies on (registry program `literature`):
- Brown 2011 (read in full: T2n 135 ms at 10 K; the transfer definitions);
- Robledo 2011;
- Jarmola 2012 and Cambria 2023;
- Maurer 2012.

**What is internally cross-checked** (a second implementation by the same author; 5 claims):
- the decoder fix: exact ML, corrected matching and the frame simulator;
- the island and NV simulators against Stim;
- the optical model against four published measurements;
- the reproduction of 16,719 committed numbers.

### 3. What remains only numerically predicted?

Every other physics statement: 44 of the 45 project claims are simulations, derivations or
decisions, and one is a superseded assumption. The ones that matter:
- **The protected-pair memory** (E1): R = 0.0093 (flip); dark-state dZZ = +0.16; register
  yield 9.9 %.
- **The room-temperature no-go for NV-13C pairs**: an analytic bound combined with measured
  T1(T). It is solid for its stated class, and it is not universal.
- **The 5 K island:**
  - Lambda 1.3-1.7 under the complete channel;
  - model-internal break-even only at d >= 9, with a 1.2e-3 swap;
  - Lambda > 1.3 needs a swap <= ~4e-3, against the ensemble measurement's ~3e-2 and a
    1.6-3 % floor from T2e alone.
- **The corrected Lambda 3->5** (2.0-3.5) and everything at d >= 5 (unchanged).

The registry lists 22 valid, 6 conditional, 5 refined, 2 open, 11 superseded, 1 refuted and
3 artefact claims.

### 4. Which experiment is feasible with existing equipment?

**E1, and only E1, needs no new material or hardware:**
- a standard room-temperature confocal NV microscope with dynamical-decoupling 13C control,
  a ~0.5 T magnet, MW and RF;
- natural-abundance electronic-grade diamond.

A solid immersion lens or single-shot nuclear readout shortens it from ~12 days to ~3.6 days or
hours of averaging.

**The M4a control** (pristine 15N@C60) runs on a standard pulsed X-band ENDOR spectrometer,
but needs purchased or donated material.

**M4a proper** needs the derivative.

### 5. What real-world information must a partner supply?

| partner | information |
|---|---|
| E1 laboratory | photon count n0 and optical contrast; MW and RF Rabi frequencies; field alignment and stability; laser-blanking, RF-off and receiver-phase capability; the found register's A_zz, A_perp and dphi; the pilot SQ rate (sets the frozen grids); available hours; a priced quotation; data and publication terms |
| ENDOR laboratory (M4a) | the shortest rf pi (B1); T2e and T1e at 5 K; ability to reproduce Brown 2011 on the control; a quotation |
| specimen source | existence, amount and purity of the derivative; the institution's identity (for screening); the export classification of the material |
| reviewers | their verdicts on the items in `review_package.md` |

### 6. What minimum measured result justifies the next investment?

**E1, T1 PASS:** R + 3 sigma <= 0.1, with all validity gates passed.
- **It justifies:** completing T2 and T3, and a publication.
- **It does not justify:** any room-temperature processor investment, because the bound-based
  no-go is untouched by E1.
- **A T3 FAIL** means the room-temperature readout model behind Phases II-IV is wrong. Those
  conclusions must then be re-examined before any further room-temperature work.

**M4a, on the derivative at 5 K:** T2n(14N, m_S = +-3/2) >= 0.1 s **and** T2e >= 2.5 ms
(a swap floor <= 1e-3 for a 5 us swap).
- **It justifies:** synthesising the deuterated derivative and repeating M4a.
- **Single-molecule spend (M4b)** additionally needs a laboratory able to attempt
  single-molecule NV readout of an endohedral fullerene.
- **Stop the island** if T2n < 17 ms or T2e < 0.63 ms.

### 7. Which parts of AlphaQChip are reusable, independently benchmarked commercial software?

**None is independently benchmarked.** No third party has tested any component. Reusable
components with internal benchmarks (`software_validation_dossier.md` §5):
- `qec.dem_matching` + `qec.exact_ml`;
- `e1_analysis`;
- the claim registry and coverage check;
- the reproduction harness.

**Commercial readiness:** none of them is a product. The cheapest external benchmark is the
E1 package used on a partner's real data, plus an upstream review of the decoder merge rule.
Both are outward actions that need approval.

## Decisions

| decision | label |
|---|---|
| E1 first; send it only after the gating steps | [Reversible] |
| external review in parallel (three briefs) | [Reversible] |
| the island stays closed until a cleared derivative source and a quoted ENDOR partner exist; then M4a with the corrected thresholds | [Reversible] |
| no M4b or other single-molecule spend | [Hard to Reverse] if started |
| no Phase V architecture search; a quarterly room-temperature watch on mechanism triggers only | [Reversible] |
| the decoder default changes to the ML merge; legacy is kept for reproduction | [Reversible] |

## Second opinion (automatic; a self-review by the same author, not peer review)

| dimension | confidence | why |
|---|---|---|
| technical rigour | **Medium-High** | three independent decoder implementations; every committed number reproduces; Brown 2011 read in full; the E1 analysis tested against adversarial scenarios. Weakness: every check is internal, and the island and E1 models share Phase III's optics |
| business viability | **Low** (unchanged) | E1 cannot open a processor path; the island now looks weaker (swap requirement vs ensemble data); the reusable software is small |
| risks and blind spots | **Medium** | see below |

**The three most important challenges:**

1. **Is "closed, gated" too generous for the island?**
   - The swap must improve about 10x over the only measurement, and the T2e floor alone is
     1.6-3 % for Brown-like coherence.
   - A sceptic would stop now. The gate keeps the island only because the derivative's 5 K
     coherence is unmeasured: M4a is the cheapest decisive test.
   - If no cleared source exists in 3 months, stop rule 1 ends it.
2. **The block-convergence finding** suggests other results built from 200-repetition
   readout channels carry ~3-9 % errors (Phase III pair memory, E1 Phase IV).
   - The verdicts have wide margins and do not change.
   - The exact size per result was not recomputed. It is listed for reviewer 2 (item 2.5).
3. **E1's dependence on the partner's mapping fidelity.**
   - The correlator mapping is site-specific and has not been demonstrated on a symmetric
     pair at room temperature.
   - The analysis protects against false positives. A low mapping contrast would make the
     result INCONCLUSIVE rather than wrong. That costs money, not credibility.

No dimension is Low on rigour, so no revision round is triggered. Business viability is Low
for physical reasons that no revision can change.

## Actual vs planned

| planned | done |
|---|---|
| decoder fix with reproduction and regression tests | done, plus an exact ML decoder, a census of every builder and a rerun of 25 historical points |
| reproduction harness | done: 20 scripts, both decoder modes, automatic classification |
| claim registry, coverage check, superseded notes | done: 50 claims, 12 parameters, 271 evidence records indexed, 7 status notes |
| E1 package | done, and extended: the saturation analysis showed the per-block criterion was ambiguous; receiver alternation, the RF-off and laser-off controls and the profile bound were added after synthetic adversarial tests exposed gaps; block-convergence was found while computing the predictions |
| review checklists | done (OPEN) |
| fullerene gate | done, with a correction found: the BB1 94 % is a state fidelity; the requirement scan was added |
| discovery watch, WS6 A-F | done |
| not planned | the derivative's institution could not be re-verified (ChemRxiv refused automated access); the Entity-List flag is stated conditionally |
