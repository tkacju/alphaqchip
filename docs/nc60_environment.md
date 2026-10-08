# ¹⁵N@C₆₀ at room temperature: what closes the gap to the error-correction threshold

```bash
python scripts/nc60_environment_study.py            # ~5 min on a laptop; results/nc60_environment/
python scripts/nc60_environment_study.py --quick    # one seed, 200 target errors
```

**Question** (2026-10-08): the real-data platform `fullerene/n15_c60_literature` sits about 13×
from the error-correction threshold. Which changes to its environment, materials or control
close that gap at ≥ 250 K (the project's room-temperature rule)?

**Method.** Each point is a circuit-level surface-code evaluation (`physics=circuit`,
Stim + PyMatching):
- 1000 target logical errors per fit point and three circuit seeds;
- the range across seeds is shown in brackets.

The *threshold scale* is the factor by which every error rate of the design's own noise mix
must shrink to reach threshold: ≥ 1 means at or below threshold. Levers enter in one of two
ways:
- through new configs with provenance (`fullerene/n15_c60_nv_reset`);
- through overrides of the literature config, used for requirement points.

## Result

| point (real-data ¹⁵N@C₆₀) | threshold scale | gap |
|---|---|---|
| literature platform, 300 K | 0.072 (0.07–0.07) | 13.9× (reset saturated: the true gap is larger) |
| thermoelectric cooling to 250 K | 0.076 (0.07–0.08) | 13.1× |
| NV-partner reset, 300 K | 0.139 (0.13–0.14) | 7.2× |
| NV-partner reset, 250 K | 0.137 (0.13–0.14) | 7.3× |
| + e-n gate 0.1 %, readout 1 %, nuclear drive 500 kHz, 250 K | 0.680 (0.58–0.74) | 1.5× |
| same, 300 K | 0.560 (0.54–0.59) | 1.8× |
| every requirement incl. reset 1 %, 250 K | 0.814 (0.79–0.85) | 1.2× |
| every requirement incl. reset 1 %, 200 K (below the ≥ 250 K rule) | 0.996 (0.96–1.02) | 1.0× |

Requirement sweeps at 250 K, with the other requirements met:

| lever | values → threshold scale | requirement |
|---|---|---|
| electron-nuclear gate error | 3 % → 0.14 · 1 % → 0.33 · 0.3 % → 0.62 · 0.1 % → 0.81 | ≤ 0.1 % (30× below the only measurement) |
| reset error | 24 % → 0.49 · 12 % → 0.68 · 5 % → 0.81 · 2 % → 0.81 | ≤ 5 % |
| nuclear drive (Rabi) | 50 kHz → 0.64 · 150 kHz → 0.80 · 500 kHz → 0.81 | ≥ 150 kHz |
| temperature | 300 K → 0.75 · 250 K → 0.81 · 200 K → 1.00 | as cold as the rules allow |
| readout error | 5 % ≈ 1 % ≈ 0.3 % at the gate requirement | ≤ 5 % is enough |

## What it means

1. **Cooling alone does almost nothing at first:** 13.9× → 13.1×.
   - The relaxation is Orbach with a 32 meV gap, comparable to kT: 300 → 250 K lengthens T₁
     only 1.40× (Morton 2006, fitted law).
   - Thermal initialisation stays a coin flip at any temperature a thermoelectric reaches.
   - Cooling matters once gates are good: 300 → 250 K then gains 1.1–1.2×.
2. **The reset mechanism is the first lever.**
   - Thermal reset waits 500 µs and still leaves a ~50 % error.
   - A spin-transfer reset from a shallow NV centre in a diamond substrate cuts the round from
     ~570 µs to ~35 µs and halves the gap (~7×).
   - Its inputs are sourced; the transfer itself is not demonstrated at room temperature.
   - The NV's ~80 % optical polarisation, not its depth, sets the error floor (~10 %).
3. **What remains is control, not environment.**
   - The electron-nuclear gate must reach ~0.1 %. Today: 3 %, an ensemble value at 10 K
     (Brown et al. 2011). It enters four times per round.
   - The nuclear drive must reach ≥ 150 kHz (resonators). Today: 50 kHz.
   - Readout matters less: ≤ 5 % suffices. But single-molecule readout of N@C₆₀ at room
     temperature has never been shown.
4. **The floor is the electron T₁ at room temperature.**
   - With every requirement met, idle error (the ¹⁵N memory dephased by electron flips) limits
     the scale to ~0.8 at 250 K.
   - Below threshold by a useful margin needs either a longer electron T₁ at ≥ 250 K or faster
     rounds.
   - A longer T₁ means suppressing the Hg(1) cage-mode Orbach pathway. In toluene the gap is
     60 meV, but its prefactor is worse.
   - Reaching threshold is not enough for a useful logical qubit, which needs ≥ 3–10× margin.

## Sources (values used, full text checked)

| value | source |
|---|---|
| Orbach law in CS₂: Δ = 32(1) meV, T₁ = A(e^{Δ/kT} − 1) with A = 51.5 µs; T₂ ≈ (2/3)T₁, 160–300 K; X-band | Morton et al., J. Chem. Phys. 124, 014508 (2006), arXiv:cond-mat/0510610, Fig. 4 |
| toluene: Δ = 60(2) meV; T₁ ≈ 70–80 µs and T₂ ≈ 42 µs (h-toluene), ~50 µs (d-toluene) near 300 K | Morton et al., Phys. Rev. B 76, 085418 (2007), arXiv:quant-ph/0611108, Figs. 1–2 (read from figures) |
| crystalline N@C₆₀: T₁ = 120 µs at 300 K; T₂ concentration-limited, 20 µs at 100 ppm, 5 µs at 400 ppm | Toth et al., Phys. Rev. B 77, 214409 (2008), arXiv:0801.4783, Table 1 and text |
| electron-mediated nuclear phase gate ~100 ns (N@C₆₀ in CS₂, 190 K) | Morton et al., Nature Physics 2, 40 (2006), arXiv:quant-ph/0601008 |
| single N@C₆₀ read and controlled by a shallow NV: NV 3–8 nm deep, ~5.6 nm away, 0.29 MHz coupling, 4.7 K; no resolved signal at 300 K | Pinto et al., Nat. Commun. 11, 6405 (2020) |
| NV electron spin polarises optically to ~80 % in ~µs at room temperature | Healey et al., arXiv:2101.12325 (2021), introduction |
| few-nm NV: T₂ < 10 µs (Hahn); 9 nm NV under CPMG-16: T₂ = 190(10) µs, T₁ = 300 µs; surface noise correlation 5(3) µs | Myers et al., Phys. Rev. Lett. 113, 027602 (2014), arXiv:1402.5392 |
| photo-excited fullerene triplet polarises a radical at room temperature, up to 20× thermal (~3 % at X-band) | J. Phys. Chem. B (2022), doi:10.1021/acs.jpcb.2c07096 (abstract) |
| thermoelectric (Bi₂Te₃) single stage ΔT_max ≈ 65 K; multistage 90–100 K | commercial and literature values (web search summary; heuristic) |

## Limits of this study
- **The assembled platform is not one device.** Values come from ensembles, different
  samples and different hosts. The solid C₆₀ Orbach gap is assumed equal to the CS₂ value.
- **Solid C₆₀ orders orientationally near 260 K.** What that does to N@C₆₀ relaxation is not
  known; a 240–280 K ESR measurement would settle it.
- **The NV-partner reset is HYPOTHETICAL**, labelled heuristic in the dossier. Every
  requirement point is a target, not a finding.
- **The cell keeps the existing spin-site sequence:** data in the ¹⁵N nucleus, reset by swap.
  A cell that avoids the three-gate swap would change the requirements.
- **Crosstalk between molecules 1 nm apart (51 MHz) stays at its TOY value** here. The layout
  study (`docs/layout_agent.md`) shows that it matters.
