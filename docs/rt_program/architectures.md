# Architectures A, B and C at room temperature (Phase 5)

Every architecture is judged on measured or computed evidence. An architecture whose
indispensable interaction or measurement is unspecified is rejected, not assumed.

**Status codes:**
- **M:** measured, used as is (full-text verified, `configs/evidence/`);
- **C:** computed in this program;
- **W:** what-if or design value;
- **U:** unknown, no source.

## A. Central electron processor with local nuclear memories

| platform | register | entangling gate | syndrome readout at 300 K | init | verdict |
|---|---|---|---|---|---|
| NV⁻ (diamond) | ¹³C data, ¹⁴N or ¹³C readout nucleus (M: Waldherr 2014, Maurer 2012, Dréau 2013) | DD conditional rotation (C: `nv_dd_gates`, QuTiP-validated) | repetitive QND nuclear readout: 96 % in 120 ms (M: Dréau 2013); 95.8 % / 99.6 % at 0.62 T, duration not stated (M: Waldherr 2014) | electron optical pumping: p(+1) = 0.16 (C: rate model) | **evaluated end to end; fails C4 and C5** |
| PL6 (4H-SiC) | no room-temperature nuclear register (U) | U | no room-temperature single-shot readout (U) | U | **insufficient evidence** (C1, C2) |
| N@C₆₀ | one ¹⁴N/¹⁵N per molecule: no code fits in one molecule | — | single-molecule readout at 300 K: none (U) | U | **not applicable** without extra nuclear spins |

**NV numbers** (`results/rt_program/nv_slice.json`):
- **Geometry.** One NV at B = 0.62 T along its axis. Five data ¹³C: computed lattice register
  (seed 3, natural abundance, r = 1.0–1.5 nm, |A_par| 7–31 kHz), or an ideal register at A =
  2–50 kHz (bound).
- **Connectivity.** A star through the electron.
- **Frequency plan.** Each CROT is a DD resonance τ_k = (2k−1)/(2(f₀+f₁)). With 0.1 ns AWG
  timing, the computed register needs orders k = 5–9: 111–1245 µs per gate, crosstalk ≤ 1 %
  (`results/rt_program/figures/crowding.png`). Order 1 gates (T·A⊥ ≈ π/4) exist only with
  ~10 ps timing or at lower field.
- **Schedule (one stabilizer):** optical reset, electron X/2, w CROTs, X/2, echoed mapping onto
  the readout nucleus (2 × 50 µs RF π, M: Rong 2015), symmetrised repetitive readout. The four
  stabilizers run sequentially, since there is one ancilla. One round takes 486 ms realistic
  (Dréau readout) or 8 ms bound.
- **Classical feedback.** None needed for memory; the decoder (lookup over records) runs in µs,
  against rounds of ms.
- **Packaging.** A solid-immersion lens or photonic structure for readout, a 0.62 T aligned
  field, MW to ~14.5 GHz with ≥ 25 MHz Rabi (DD), RF for ¹⁴N/¹³C, and a green laser. All of
  this is standard single-NV hardware.

## B. Spatially coupled defects or molecules

| platform | coupling | evidence at room temperature | verdict |
|---|---|---|---|
| NV–NV (dipolar) | J = 52 MHz nm³ / r³ (≈ 3.3 kHz at 25 nm) | entanglement 0.67 ± 0.04 at 25 ± 2 nm; pair yield 2 %; nuclear storage ~1 ms (M: Dolde 2013) | **fail.** Each NV still needs a nuclear-assisted readout (≥ 20–120 ms) and has the same T1 = 6 ms. A d = 3 surface code needs 17 NVs at ≤ 25 nm. With a 2 % pair yield and no deterministic nm placement, the yield is ~0.02¹⁶. |
| N@C₆₀ arrays (with partner spins) | dipolar (molecule–molecule, molecule–partner) | strict pipeline R1–R4: all fail level structure, crowding and frequency plan (C: device screens) | **fail.** A linear gradient leaves 0.014–16 errors per molecule per round (frequency-plan screen). The degenerate S = 3/2 lines need D' ≥ 10.8–12.4 MHz (level structure). There is no single-molecule readout at 300 K. |
| SiC divacancy pairs | dipolar | ensemble Bell 0.88 ± 0.07 (abstract only, Klimov 2015) | **insufficient evidence** |

Do not assume a linear gradient addresses a dense 2D molecular array. The frequency-plan screen
computes this directly: equal-frequency pairs remain within the coupling range for every
gradient direction tested (`results/device_screens/tables.md`).

## C. Modular registers with photonic links

| platform | link | evidence | verdict |
|---|---|---|---|
| NV⁻ | two-photon (Barrett–Kok) heralding on spin-selective ZPL transitions | F = 0.73 ± 0.04, one event per 10 min, ~3 % of emission in the ZPL, "low-temperature" setups only (M: Bernien 2013) | **fail at 300 K.** No room-temperature spin–photon or spin–spin photonic link exists (U: `nv.remote_entanglement.rt`). The protocol needs resolved spin-selective optical transitions, demonstrated only at cryogenic temperature. |
| PL6, N@C₆₀ | — | no room-temperature photonic interface (U) | **insufficient evidence** |

C is the only route to distance scaling for single-NV registers (criterion 5). At 300 K its
indispensable interaction is unspecified, so it is rejected for the room-temperature target and
kept as a labelled cryogenic fallback.

## Hybrid combinations

None is credible at 300 K. The earlier strict search showed that N@C₆₀ + partner hybrids need an
N@C₆₀ readout, sub-µs partner initialisation and ~6 mT/nm gradients, none of them demonstrated.
Each hybrid inherits the failing screens of its weakest member.
