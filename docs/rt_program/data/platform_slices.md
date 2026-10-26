# SiC PL6 and N@C60 slices at room temperature

## pl6
- **C1: insufficient_evidence** — encoding operations without provenance
- **C2: insufficient_evidence** — no demonstrated single-shot syndrome readout at the operating temperature
- **C3: pass** — lookup/matching latency 1e-05 s < round 0.0072 s; corrections are Pauli-frame updates
- **C4: conditional** — only the bound set beats (the weakest version of) the best physical memory
- **C5: fail** — logical error does not fall from d = 3 to d = 5 even in the bound set
- note: C4 compares with the PL6 electron's own Hahn memory (23.2 us), the only room-temperature PL6 memory in the evidence; beating it says little about a nuclear-memory baseline that has not been measured.

## nc60
- **C1: insufficient_evidence** — encoding operations without provenance
- **C2: insufficient_evidence** — no demonstrated single-shot syndrome readout at the operating temperature
- **C3: fail** — decoder slower than a round
- **C4: fail** — the bound set does not beat even the weakest version of the best demonstrated physical memory over the same time
- **C5: conditional** — only the bound set scales down with distance
- note: N@C60 rows are the strict pipeline's room-temperature designs (300 K library). Device-level p_round comes from the 2026-10-11 deep simulation with zero-duration readout and partner operations (Phase 0 audit), i.e. a bound.
