# Sourced platform data

The shipped seeds are TOY. Replacing toy values with measured ones is the
largest lever on the credibility of every comparison. This page records the
values that have been sourced so far and the rules for adding more.

## Rules

- **Read it in the source.** A value is entered only after reading it in the
  paper itself (abstract or full text), not from a summary or memory.
- **Record provenance.** Every sourced value has `source: experiment` (or
  `literature`), a `reference` (citation plus DOI or arXiv id), the
  measurement `basis` (`single_system` or `ensemble`) and the conditions in
  `notes`: temperature, field, isotopic composition, sample.
  `tests/unit/test_literature_seeds.py` requires a reference for every sourced
  value in every config.
- **Justify the uncertainty.** Use the reported error or spread. A heuristic
  uncertainty says so in `uncertainty_source`.
- **Mark derived values.** Values computed from sourced ones use
  `source: derived` and state the derivation.
- **Keep unsourced values toy.** Anything not verified stays `source: toy` and
  is listed in the seed's header. A seed with any toy input is reported under
  the TOY banner.
- **Keep sourced seeds separate.** They are new files
  (`<platform>/<name>_literature.yaml`) that inherit the toy seed through Hydra
  defaults; the toy seeds stay unchanged.
- **Say when values are assembled.** If values come from different samples or
  groups, the header says so.

## NV- in diamond at room temperature (`diamond/nv_literature`)

Values verified 2026-10-06. This is an assembled platform: the values come
from different samples, so no single device has been shown with all of them.

| parameter | value | conditions | source |
|---|---|---|---|
| electron T1 | 6.0 ms (5.5-6.0 ms at [NV] ≤ 0.3 ppm) | 300 K, ~25 G, ensemble | Jarmola et al., PRL 108, 197601 (2012) |
| electron T2 (Hahn) | 0.65 ms, best value at natural 13C | 1.1 % 13C, ~20 °C, single NV | Mizuochi et al., PRB 80, 041201(R) (2009) |
| electron T2 (Hahn), 12C-enriched | 1.8 ms | 0.35 % (0.3 %) 13C | Mizuochi 2009; Balasubramanian et al., Nat. Mater. 8, 383 (2009) |
| electron T2* | 1.68(3) µs | natural 13C, 513 G, single NV | Rong et al., Nat. Commun. 6, 8748 (2015) |
| 13C bath fraction f | 0.94 (derived) | fit to the two Mizuochi T2 values, T2 ~ 1/n | derived |
| zero-field splitting D | 2.872(2) GHz | EPR | Felton et al., PRB 79, 075203 (2009) |
| g (isotropic) | 2.0030(2) | trace of g∥ = 2.0029(2), g⊥ = 2.0031(2) | Felton 2009 |
| 14N hyperfine A∥ | −2.14(7) MHz (A⊥ −2.70(7) MHz) | room temperature | Felton 2009, Table II |
| single-qubit gate error | 4.8e-5 (fidelity 0.999952) | Rabi 10 MHz, composite pulses | Rong 2015 |
| electron-14N CNOT error | 0.008 (fidelity 0.992, 696 ns) | room temperature | Rong 2015 |
| NV-NV coupling | 4.93(5) kHz at 25(2) nm (19.72 kHz double quantum) | implanted pair; entangled-state fidelity 0.67(4) | Dolde et al., Nat. Phys. 9, 139 (2013) |
| single-shot readout | error 0.04(1.2), 120 ms | 13C nuclear spin, 1610 G, ambient | Dréau et al., PRL 110, 060502 (2013) |
| charge state | ~70 % NV- under illumination | single NVs | Waldherr et al., PRL 106, 157601 (2011) |

**Still toy in this seed:**
- the spin-polarisation part of the initialisation error (charge state alone
  gives ≥ 0.30) and the optical-pumping duration;
- the NV-NV gate control error;
- the nuclear-spin coherence and RF drive;
- the maximum operating temperature;
- manufacturing, cost and scale-out.

**What the sourced values imply (toy QEC model).** With demonstrated values,
the NV cell is p_eff ≈ 0.22, about 22× the toy threshold, against 13.8× for the
toy seed. Three demonstrated limits dominate:
- Single-shot readout at room temperature takes ~120 ms, so the data electron
  (T2 = 0.65 ms) dephases completely in every round.
- Charge-state initialisation fails at least 30 % of the time.
- The resolvable 25 nm spacing gives a 4.93 kHz coupling, a 2-qubit error of
  about 0.12.

These are the targets a room-temperature NV architecture has to beat:
- a fast single-shot readout;
- deterministic charge-state preparation;
- a coupler stronger than direct dipolar coupling at resolvable distances.

## Next platforms

- SiC V_Si.
- Molecular spins.
- Endohedral fullerenes (15N@C60 coherence and the readout question).

Each new platform follows the rules above. Where a capability has never been
demonstrated, for example single-molecule spin readout at 300 K, that is
recorded as such, not filled in.
