# Decision matrix (WS6-F)

Date: 2026-10-13.

**How to read the numbers:**
- **Costs** are planning estimates, not quotes.
- **Probabilities** are subjective [A]: P(the action resolves its question | it is executed).
  They exclude the probability that a partner agrees at all, which is unknown.

**Nothing below is scheduled or contracted.**

| option | cost (EUR, time) | resolves | P(resolves) [A] | commercial relevance | roadmap implication | prerequisites | label |
|---|---|---|---|---|---|---|---|
| **E1**: protected 13C pair under room-temperature readout | 10-30k; 2-8 days screening plus 1-9 days averaging (readout dependent) within ~1-2 months of a signed partner | does the protection exist (T1), the dark-state interference (T2), and is the room-temperature readout model right (T3)? | T1 ~0.8 (fails mainly if no pair is found in ~30 NVs, or the set-up lacks the control fidelity); T3 ~0.7; T2 ~0.6 with averaged readout | low-moderate: a publishable quantum-memory result; validates the model behind every room-temperature number; **no processor path** (the no-go stands for this class) | PASS: trust in the room-temperature model; a memory or sensing angle. FAIL on T3: room-temperature conclusions need re-examination in both directions | NDA, IP and export screening; a partner quote | [Reversible] |
| **External review** (three reviewers, code-level) | 0-6k honoraria [A]; 4-8 weeks | are the no-go, the decoder fix, the island channel and the E1 statistics right? | ~0.7 that each brief gets a substantive review | high for credibility with investors and partners | it may refute or confirm specific claims (registry ids) | NDA; reviewer identification | [Reversible] |
| **M4a control only**: reproduce Brown 2011 on pristine 15N@C60 | 5-10k; ~1 week of spectrometer time, plus material | the partner set-up and the transfer error budget (decomposition) | ~0.8 if material is obtained | low on its own | calibrates M4a; the swap-floor method on a known sample | an ENDOR partner; pristine material | [Reversible] |
| **M4a**: the derivative, 14N, storage manifold, 5 K | 10-20k plus the derivative supply | T2n(+-3/2, 5 K) and T2e, hence the island's swap floor | ~0.7 if the derivative is available; **availability not established** | moderate: the island is the only feasible architecture family, but it is weak (Lambda 1.3-1.7 model-internal) | stop the island (T2n < 17 ms or T2e < 0.63 ms), or keep it conditional and go to deuterated synthesis | a cleared derivative source (restricted-party screening; or EU synthesis); a quote | [Reversible] |
| **M4b**: single-molecule readout and swap | >= 150-500k [A], > 1 year | single-molecule readout and swap error (H3, H4) | unknown | high if positive, but far from a product | the decisive island test | M4a pass, a single-molecule partner, stop rule 5 | [Hard to Reverse] |
| **Room-temperature watch** | ~1 person-day per quarter | whether a trigger measurement appears | — | option value | a scoped re-evaluation of one family | none | [Reversible] |
| **Upstream the decoder note** (a pymatching issue or PR) | ~1-2 days | whether the maintainers accept an ML-merge option | ~0.5 | low; goodwill and credibility | none | your approval (an outward, public action) | [Hard to Reverse] once public |
| **Stop the island now** | 0 | — | — | loses the only feasible architecture family | the 5 K programme ends until new evidence | — | [Reversible] |

## Recommended order (lean path)

1. **Now, in parallel, at no or low cost:**
   - restricted-party and export screening;
   - an NDA template;
   - identify 3-5 candidate room-temperature NV groups and 2-3 ENDOR groups, by public
     publication record only;
   - identify reviewers.
2. **E1** first. It is the only experiment that is feasible with standard equipment and has
   no specimen dependency.
3. **External review** in parallel with E1.
4. **M4a** only once a cleared derivative source exists. Run the M4a control first if an
   ENDOR partner is ready before the derivative.
5. **No M4b spend** before M4a and stop rule 5.

**Ideal path.** Run E1 and the M4a control in the same quarter, and M4a on the derivative as
soon as supply is cleared.

**What, if wrong, invalidates this order:**
- if E1's partner set-up cannot polarise and map a 13C pair at room temperature, E1 drops in
  value and M4a becomes first;
- if the derivative cannot be cleared by either route, the island closes under stop rule 1.
