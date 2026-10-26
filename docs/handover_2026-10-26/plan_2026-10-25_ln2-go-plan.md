# Plan: the liquid-nitrogen quantum processor (NV cells + N@C₆₀ wires), gated go

Date: 2026-10-25
Status: proposed to the user. Nothing has been executed; no lab contacted, no quotes.
Full analysis: `outputs/2026-10-25_ln2-quantum-processor-go-plan.md`.

## Objective
Decide, for under €60k, whether the 77 K NV–fullerene network (PR #19) can be built. If it can,
reach a two-node 77 K demonstration and then a network-code logical memory.

## Assumptions
- The PR #19 design point holds: 77 K, 1 T permanent magnet, cells 1.1e-3, links 1.3–2.6 %.
  These are model numbers.
- Network threshold 0.82 % (cells) and ~10 % (links), quoted from Nickerson 2013.
- Unknowns:
  - B1: NV ¹⁵N readout ≥ 99.2 % at 77 K;
  - B2: N@C₆₀ T₂e at the T₁ limit in a proton-free matrix, and photostability;
  - B3: ordered chains.

## Steps (gates)
1. **G0:** provisional patent; export-control screen; agreements.
2. **G1:** EPR week. N@C₆₀ T₁e/T₂e at 77–200 K, with and without 532 nm light (€10–20k).
3. **G2:** NV ¹⁵N repetitive readout at 77 K, 1 T, solid immersion lens, at a partner lab
   (€20–40k).
4. **G3:** two NV cells linked through a molecule at 77 K (€0.5–1.5M).
5. **G4:** network-code memory at 77–120 K (€5–15M).

## Success criteria
- **G1:** link model ≤ 10 % at 77 K, and no photodestruction.
- **G2:** ≥ 99.2 % readout in ≤ 2 ms (≥ 98 % keeps a reduced-margin path).
- **G3:** link fidelity ≥ 90 %.
- **G4:** logical error falls with code size.

## Risks
- B1 failure → pivot to 4–10 K or sensing.
- B3 failure → single-molecule or dimer couplers.
- Ms-slow rounds.
- NV incumbents.
- Prior art: Yao 2012, Nickerson 2013, Benjamin–Lloyd.
- Export control (NUDT-linked derivative).

Reversibility:
- Steps 1–3: [Reversible].
- Fabrication: [Hard to Reverse].
- Public disclosure before filing: [Hard to Reverse].

Lean path: step 2 only.

## Actual vs planned
(to fill in after execution)
