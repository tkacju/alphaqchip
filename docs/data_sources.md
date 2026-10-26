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
| 13C bath fraction f | 0.79 (derived), exponent 1.23 | f = 0.65 ms / 0.82 ms, against the CCE bath limit (see below) | computed (CCE) |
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

## 15N@C60 in crystalline C60 at room temperature (`fullerene/n15_c60_literature`)

Values verified 2026-10-06 from the full texts. This is an assembled platform:
the values come from different samples, solvents and temperatures.

| parameter | value | conditions | source |
|---|---|---|---|
| electron spin | S = 3/2 | 15N@C60 | Brown et al., PRL 106, 110504 (2011) |
| g (isotropic) | 2.002 099 09(3) | toluene-d8, 300 K, 396 GHz / 14 T | Stephen et al., arXiv:2601.14321, Table 1 |
| g, solid state | 2.002 04(4) | rotating molecules, ambient, 5 T | Wittmann et al., J. Magn. Reson. 290, 12 (2018), as cited by Stephen et al. |
| 15N hyperfine | 22 MHz, isotropic | | Brown 2011 |
| 14N hyperfine | 15.8 MHz (0.565 mT), isotropic | | Zhang et al., Chem. Phys. Lett. (2006), arXiv:physics/0609090; Tóth et al., PRB 77, 214409 (2008) |
| electron T1 | 120 µs | crystalline N@C60, 300 K (13 µs in nanotubes) | Tóth 2008, Table 1 |
| electron T2 (Hahn) | 80 µs | pristine N@C60 in CS2, room temperature | Zhang 2006 |
| T1 mechanism | Orbach, Δ = 32(1) meV; T2 ≈ (2/3) T1 | CS2, 160–300 K; Δ matches the C60 Hg(1) mode (34 meV) | Morton et al., J. Chem. Phys. 124, 014508 (2006) |
| Orbach gap in toluene | 60(2) meV | toluene | Morton et al., PRB 76, 085418 (2007) |
| electron T2 at 10 K | 160 µs; T1 several s | dilute 15N@C60 in C60, 2.5e15 cm⁻³ | Brown 2011 |
| 15N nuclear T2 | 135 ± 13 ms | 10 K | Brown 2011 |
| 14N nuclear T1 | 50 ms (electron T1 0.32 ms) | CS2, 190 K | Tyryshkin et al., J. Chem. Phys. (2006), doi:10.1063/1.2204915 |
| electron→nucleus transfer | 88 % two-way process fidelity (94 % with BB1) | 10 K, process tomography | Brown 2011 |
| pulses | microwave π 80 ns; rf π 10 µs | X-band | Brown 2011 |
| thermal stability | nitrogen escapes above ~550 K | crystalline N@C60 | Tóth 2008 |
| nearest C60–C60 distance | 1.008 nm (measured fcc: 1.00 nm) | | Materials Project mp-667273 |

**Derived.** These values are computed from the sourced ones:
- Rabi frequencies (6.25 MHz, 50 kHz) from the pulse lengths.
- The electron–nuclear gate error 1 − √0.94 ≈ 0.03 from the BB1 transfer
  fidelity.

**Heuristic.** The 15N nuclear T1 at 300 K is 156 × 120 µs ≈ 19 ms (x/3). It
assumes T1n ∝ T1e, as measured for 14N at 190 K; 15N differs in moment and
hyperfine.

**Assumptions** (stated in the seed):
- The CS2 Orbach gap and the T2/T1 ratio hold in solid C60.
- The intrinsic 15N T2 measured at 10 K is temperature-independent. The
  electron-flip dephasing at 300 K is computed separately (telegraph model).

**Computed from the database structure.** 13C-bath limit by CCE (see below):
- Natural 13C: T2 = 1.72 ms (1.52 ms with larger cut-offs).
- 0.5 % 13C: 4.7 ms; 0.1 %: ~37 ms. Scaling T2 ∝ c^−1.29.
- The bath therefore causes only f = 80 µs / 1.72 ms ≈ 5 % of the decoherence
  at 300 K.

**Still toy in this seed:**
- the readout: single-molecule spin readout of N@C60 has never been
  demonstrated;
- the control errors of the single-qubit drives and of the molecule–molecule
  gate;
- manufacturing: deterministic placement of single molecules is
  hypothetical;
- cost and scale-out.

**What the real data imply (toy QEC model and circuit level).**
- **Electron T1 limits the cell.** At 300 K the electron T1 (120 µs) limits
  everything. It is set by an Orbach process through a C60 cage vibration.
  The electron T2 is 80 µs, and electron flips cap the 15N memory at
  2 T1 ≈ 240 µs. The toy seed assumed ~1 ms, and the intrinsic value at
  10 K is 135 ms.
- **12C enrichment does not help at 300 K.** The 13C bath causes only ~5 % of
  the decoherence.
- **At 10 K, something other than 13C limits T2.** The measured electron T2
  (160 µs) is 10× below the computed 13C limit (1.7 ms), so another
  mechanism dominates. Instantaneous diffusion or paramagnetic impurities
  are candidates; this is not resolved.
- **Thermal initialisation fails at 300 K.** The polarisation is ~0.1 %, so
  the reset error saturates at ~0.5. Initialisation must come from another
  platform (heterogeneous designs) or a polarisation-transfer scheme.
- **Cooling helps little.** Going to 250 K raises T1 by only 1.4× (Orbach
  law).
- **Further from threshold than the toy seed.** Circuit level gives a
  threshold scale of 0.071 (every error must shrink ~14×), against 0.105 for
  the toy seed.
- **The levers for endohedral fullerenes at room temperature**, in order:
  1. a longer electron T1, i.e. a higher Orbach gap or a weaker coupling to
     the 34 meV cage mode. The 60 meV gap measured in toluene shows that the
     environment matters;
  2. a non-thermal initialisation;
  3. any single-molecule spin readout.

## 15N@C60 with an NV partner for reset (`fullerene/n15_c60_nv_reset`)

This config tests the non-thermal initialisation lever. It is the literature platform on a
diamond substrate, with its electron reset by spin transfer from a shallow NV centre. Study
and results: `docs/nc60_environment.md`.

| input | value | status |
|---|---|---|
| NV optical spin polarisation at 300 K | ~80 %, µs time scale | sourced: Healey et al., arXiv:2101.12325 (2021) |
| NV–N@C60 geometry | NV 3–8 nm deep, N@C60 ~5.6 nm away, coupling ~0.29 MHz | sourced at 4.7 K: Pinto et al., Nat. Commun. 11, 6405 (2020). Their 300 K measurement resolved no N@C60 signal |
| shallow-NV coherence | T2 < 10 µs (Hahn, few nm); T2 = 190(10) µs under CPMG-16 at 9 nm; surface-noise correlation 5(3) µs | sourced: Myers et al., PRL 113, 027602 (2014) |
| reset error | 0.12 (bounds 0.05–0.24): (1 − P_NV)/2 = 0.10 plus ~2 % transfer loss | HEURISTIC, derived; the transfer is not demonstrated at room temperature |
| reset duration | 3 µs: NV repolarisation plus a 1.7 µs flip-flop at 0.29 MHz | HEURISTIC, derived |

Measured environment values gathered for the same study, not yet in any config:
- toluene host: Orbach gap 60(2) meV, T1 ≈ 70–80 µs near 300 K (Morton et al., PRB 76,
  085418 (2007));
- solid N@C60:C60: T2 is concentration-limited, 20 µs at 100 ppm (Toth et al. 2008);
- the CS2 Orbach prefactor A = 51.5 µs (Morton et al. 2006).

## Strict N@C60 combination search (`configs/strict/nc60_library.yaml`)

Values verified 2026-10-09 for the placeholder-free search (`docs/nc60_combinations.md`,
`docs/strict_mode.md`). Values measured under other conditions than they are used in carry
`conditions.transferred_from`; the strict evaluation lists them. What has not been measured is
**absent** from the library and becomes a bound or a requirement.

| quantity | value | conditions | source |
|---|---|---|---|
| N@C60 electron single-qubit rotation error | ≤ 7×10⁻⁴ (BB1, fidelity > 0.9993, spectrometer-limited) | 14N@C60 in CS₂, 190 K, ensemble, X band | Morton et al., PRL 95, 200501 (2005), full text |
| N@C60 cage radius | 0.3529 nm | centre-carbon distance in mp-667273 (measured C60: 0.355 nm) | Materials Project mp-667273 (computed here) |
| N@C60 detuning of neighbours with opposite ¹⁵N states | 22 MHz | ¹⁵N hyperfine | Brown et al., PRL 106, 110504 (2011) |
| NV⁻ charge state, steady state (532 nm) | P(NV⁻) = 0.753(4) | single NV, bulk diamond, 11.5 mT, room temperature | Hopper et al., PR Applied 13, 024016 (2020), full text |
| NV⁻ charge state, real-time initialisation | 0.986(2) (one-photon threshold), 0.994(1) (two-photon, τ_I = 7 ms) | same | Hopper 2020 |
| NV⁻ spin purity after optical pumping | 0.91 (steady state), 0.94 (real-time) | same | Hopper 2020 |
| NV initialisation error, derived | 0.191 (2 µs), 0.063 (7 ms) | error = (1 − P_NV⁻)/2 + P_NV⁻ (1 − P_spin): NV⁰ leaves the target unpolarised | derived from Hopper 2020 |
| NV single-NV Hahn T₂ (this sample) | 800 µs | bulk, room temperature | Hopper 2020 |
| NV spin-to-charge readout noise | σ_R = 2.76(9) × the spin-projection limit; conventional readout 10.6 (nanobeam), ~20 (bulk) | single NV in a nanobeam, room temperature; charge readout 500 µs; spin polarisation 92(1) % | Shields et al., PRL 114, 136402 (2015), full text |
| NV single-shot error from σ_R, derived | 0.319 | error = (1 − 1/σ_R)/2 for a binary readout | derived from Shields 2015 |
| NV ¹⁴N hyperfine (neighbour detuning) | A∥ = −2.14(7) MHz; neighbours in mI = ±1: 4.28 MHz | | Felton et al., PRB 79, 075203 (2009) |
| V_Si⁻ (V2, 4H-SiC): spin, g, D | S = 3/2, g = 2.0028, D = 35 MHz | single defects, room temperature | Widmann et al., Nat. Mater. 14, 164 (2015), full text |
| V_Si⁻ T₁, T₂ | T₁ = 500 µs; T₂ ≥ 160 µs (echo revival, lower bound) | single defect, 270 G, high-purity SiC, natural isotopes, room temperature | Widmann 2015 |
| V_B⁻ (hBN): spin, g, D, E | S = 1, g = 2.000, \|D\|/h = 3.48 GHz (300 K; 3.6 GHz at 5 K), E/h = 50 MHz, D < 0 | ensemble, single crystal | Gottscholl et al., Nat. Mater. 19, 540 (2020), full text |
| V_B⁻ T₁, T₂ | 18 µs, 2 µs | ensemble, room temperature | Gottscholl et al., Sci. Adv. 7, eabf3630 (2021), abstract |
| V_B⁻ T₂, other room-temperature ensembles (sensitivity only) | 46(3) ns (h¹¹BN), 62(3) ns (h¹⁰BN); T₁ ~16 µs | ambient, 15 mT along c; the authors note the weak echo contrast of the µs values | Haykal et al., Nat. Commun. 13, 4347 (2022), full text |
| V_B⁻ T₂ at low temperature (context) | 15.1 µs (stretched exponent n = 1.4) | electron-irradiated hBN, W band (≈ 3.2 T), 50 K | Murzakhanov et al., Nano Lett. 22, 2718 (2022), full text |
| hBN carbon-related S = 1 defect (`c_hbn`) | g = g_e (fit to 100 mT); D/h = 1.971(25) GHz, E/h = 62(10) MHz (> 25 defects); axis in the layer plane | single defects, MOVPE hBN, ≤ 15 nm from a surface, room temperature | Stern et al., Nat. Mater. 23, 1379 (2024), arXiv:2306.13025, full text |
| `c_hbn` T₁, coherence | T₁ = 35–200 µs across defects (zero field); T₂* = 106(12) ns, T_SE = 228(11) ns, T_DD = 1.08(4) µs (10 pulses), all at zero field (clock transition) | single defects, room temperature | Stern 2024, Figs. 1f, 2, 3 |
| `c_hbn` control, initialisation, readout | Rabi 12 MHz, π-pulse fidelity 0.96(2); full initialisation 30–100 µs at 100 µW, 532 nm; optimal readout window 20–40 µs; ODMR contrast up to ~30 % | single defects, room temperature | Stern 2024, Fig. 2, Supplementary 3.1 |
| hBN carbon-related S = 1/2 defect with ¹³C (`c_hbn_13c`) | g = 2; ¹³C splitting 130 MHz (group II), 300 MHz (group III); electron T₁ = 144 µs; electron π fidelity 96.2 %; readout efficiency η = 1/σ_R = 0.12 per 5 µs pulse; re-initialisation 10 µs; ODMR contrast up to 200 % | ¹³C-implanted hBN, single defects, room temperature | Gao et al., Nature 643, 943 (2025), arXiv:2409.01601v2, full text |
| `c_hbn_13c` coherence | Hahn echo 148(8) ns; CPMG-1024 38(10) µs; ¹³C splitting ≈ 290 MHz | single defect, 73.5 mT, room temperature | Gao et al., arXiv:2509.23170 (2025, preprint), full text |
| other room-temperature single spins in hBN (context) | S = 1/2 (model), g = 2.011(12), T₁ = 16.17(1.55) µs, T₂ (Hahn) = 2.45(41) µs, T₂* ≈ 140 ns, contrast 0.8–2 % | single defect, 35.8 mT, room temperature | Guo et al., Nat. Commun. 14, 2893 (2023), full text |
| GeS₂ spin defects (context) | effective S = 1/2; T₁ ≈ 14.5 µs, T₂ (DD) ≈ 1.3 µs at room temperature; tens of µs at 5 K | ensemble | Vaidya et al., Nano Lett. 25, 14356 (2025), arXiv:2507.05133, search summary |
| nanoscale field gradients (context for the "gradient" option) | up to 28 MT/m (28 mT/nm) within 5 nm of a disk-drive write pole; ~6 MT/m (6 mT/nm) at dysprosium MRFM tips | single magnetic tips or poles, not on-chip arrays | Tao et al., Nat. Commun. 7, 12714 (2016), abstract; Mamin et al. (2012), IBM abstract (venue to confirm) |
| hBN interlayer spacing | 0.3383 nm | r²SCAN (measured 0.333 nm) | Materials Project mp-604884 |
| pentacene triplet (p-terphenyl), room temperature | D = 1392 MHz, E = −53 MHz; T₁ = 22.9(4) µs; T₂ = 2.7(1) µs (Hahn), 18.4(5) µs (CPMG); Rabi 12.9 MHz; N_x ≈ 0.76 (simulated) | ensemble, ~0.1 % doping | Singh et al., Phys. Rev. Research 7, 013192 (2025), arXiv:2402.13898, full text |
| nuclear isotopes B, F, S, Cl, Br, I, Fe, Co, Ni, Cu, Zn | spin, γ, abundance | | Harris et al., Pure Appl. Chem. 73, 1795 (2001), Tables 1–2 (in `alphaqchip.materials.isotopes`) |

Not available in the cited sources, so absent from the library:
- single-molecule readout of N@C₆₀ (never demonstrated);
- rf control error and room-temperature nuclear T₁ and T₂ of ¹⁵N@C₆₀;
- initialisation and single-shot readout of a single V_Si⁻ or V_B⁻ at room temperature
  (V_B⁻: optical pumping fills mS = ±1, Gottscholl 2020);
- the spin polarisation of a single carbon-related hBN defect after optical pumping, and
  its single-shot readout error (`c_hbn`); the Rabi frequency of `c_hbn_13c`;
- the coherence of the carbon-related defects in a field (measured at zero field or 73.5 mT);
- the pentacene triplet's g factor (designs with pentacene are reported as a data gap);
- any field gradient that would detune neighbouring identical spins (magnitudes near
  6 mT/nm exist only at single MRFM tips and write poles).

**Near-surface divacancy (`vv_sic_alkene`)**, from Li et al., Nat. Mater. 24, 1913 (2025)
(full text):
- single PL6 centres ~2 nm below an alkene-terminated 4H-SiC surface: implanted at 1 keV,
  central depth 2 nm;
- T₁ ≈ 85 µs (one centre 86.05 µs; 3.91 µs under an oxide surface), room temperature, 180 G;
- T₂* ≈ 1 µs (0.84 µs with C₇F₁₆); no echo T₂ reported;
- D = 1,336 MHz; ODMR contrast ~0.1 (0.21 deep);
- the C₁₂ alkene chain is ~10 Å long, so the molecule sits on top of it.

## Partner candidates (`configs/strict/partner_candidates.yaml`)

The screen database (`scripts/partner_screen.py`) holds 20 room-temperature spin systems.
`evidence` records how each was read:
- **full text:** NV, V_Si, PL6 (deep and near-surface), V_B⁻ (Haykal T₂), the hBN carbon
  defects, Guo 2023, pentacene, the vanadyl–porphyrin dimer (J. Am. Chem. Soc. 147, 331
  (2025): g = (1.985, 1.985, 1.964), A(⁵¹V) = (162, 162, 475) MHz, triplet lifetime 46.3 µs);
- **abstract:** GaN single spins (Luo 2024: contrast ≤ 30 %); MOF azaacene radicals (Orihashi
  et al., J. Am. Chem. Soc. 145, 27650 (2023): T₁ up to 214 µs, T₂ up to 0.98 µs at room
  temperature, spin-polarised by a triplet);
- **review or search summary** (lowest confidence): GeS₂ (Vaidya 2025), the meta-quinodimethane
  diradicaloid (Lombardi et al., Chem 7, 1363 (2021): Tm 12 µs at room temperature in
  deuterated o-terphenyl), PDI–TEMPO quartets (0.7 µs), singlet-fission quintets (648 ns),
  radical pairs (~0.3 µs), trityl (T₁ 10–20 µs in solution), Cu(MesN₆) (T₁ 462 ns), VOPc in
  TiOPc (Tm ~1 µs).
- Deep PL6 (Li et al., Natl. Sci. Rev. 9, nwab122 (2022), full text): T₁ = 149.1(12.4) µs
  (220 G); Hahn T₂ = 23.2(2.5) µs (330 G); T₂* = 463 ns; zero-field line 1.3514 GHz; Zeeman
  slope 2.80 MHz/G; ~150 kcps.

**Nuclear-bath scaling law** (`alphaqchip.spin.bath_scaling`): Kanai et al., PNAS 119,
e2121808119 (2022), Eqs. 1–2 (full text: PMC9169712).
- T₂,i = 1.5×10¹⁸ |g_i|^−1.6 I_i^−1.1 n_i^−1 s, combined in quadrature; ~20 % of CCE; valid
  for n_i < 10²² cm⁻³.
- Reproduces the paper's Table 1 for diamond (0.99 vs 0.89 ms), 4H-SiC (1.14 vs 1.1 ms) and
  ZnO (1.7 vs 1.9 ms).

## Computed from database structures: bath-limited T2 (CCE)

`scripts/cce_t2.py` computes the Hahn-echo T2 that the nuclear-spin bath alone
allows. The bath comes from a database crystal structure and the isotope
table (natural abundance or a design fraction), using cluster-correlation
expansion. PyCCE (Onizhuk & Galli, arXiv:2107.05843) runs in a pinned
environment (`make install-cce`), at order 2 with point-dipole couplings,
averaged over bath configurations, and sampled at echo revivals so that
nuclear modulation does not alias into the decay. The same method gave T2 for
over 12,000 hosts (Kanai et al., PNAS 119, e2121808119 (2022)). Structures
with record-level provenance are in `data/examples/structures/`.

| system | 13C | computed T2 (bath limit) | measured T2 |
|---|---|---|---|
| NV- in diamond (COD 9008564), 500 G | 1.07 % | 0.82 ms (0.80 ± 0.14 ms per configuration) | 0.65 ms (Mizuochi 2009) |
| NV- in diamond | 0.35 % | 3.2 ms | 1.8 ms (Mizuochi 2009; Balasubramanian 2009) |
| N@C60 in C60 (mp-667273), 0.35 T | 1.07 % | 1.72 ms | 0.16 ms at 10 K; 0.08 ms at 300 K (T1-limited) |
| N@C60 in C60 | 0.5 % / 0.1 % | 4.7 ms / ~37 ms | |

- **Validation passes.** Measured values sit below the computed bath limit,
  as they must, within 20 % for NV at natural abundance.
- **Fitted exponents** (T2 ∝ c^−1.23 for NV, c^−1.29 for N@C60) and the
  ratio f = T2(measured)/T2(bath) replace the TOY parameters of the
  spin-bath scaling in both literature seeds.

## Next platforms

- SiC V_Si.
- Molecular spins.
- Other endohedral fullerenes (P@C60, N@C70) and matrices that change the
  Orbach gap.

Each new platform follows the rules above. Where a capability has never been
demonstrated, for example single-molecule spin readout at 300 K, that is
recorded as such, not filled in.
