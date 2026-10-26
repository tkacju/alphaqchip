# Deliverable D: Pareto ranking (discovery engine)

Source: `alphaqchip.arch.search`, run by `scripts/arch_search.py` (seeded and bit-reproducible;
the outputs under two hash seeds are identical). Data: `data/pareto.json` and
`data/pareto.md` (all 92 front designs).

## The engine

**Stages:**
1. **Coarse.** 3,000 random designs over:
   - family (A / B / C), temperature (5-300 K) and species (six variants);
   - spacing (3.5-8 nm) and class source;
   - readout route and shallow-NV T2;
   - nitrogen storage (B0, B1) and frequency tracking.

   The Stage-1 hard rules reject at once; 398 designs pass.
2. **Refine.** NSGA-II-style evolution, with population 120 over 30 generations and 3,979
   designs evaluated. A median Lambda >= 1 is a constraint (constrained domination). The
   objectives are:
   - maximise the median and 10th-percentile Lambda, and the temperature;
   - minimise the number of unmeasured hypotheses, the complexity, the months and the cost.
3. **Robustness.** Each front design gets 400 Monte Carlo draws over:
   - bath scale (lognormal sigma 0.35 for modelled coherence, 0.10 for measured);
   - nitrogen T2, log-uniform over 10 ms-1 s and capped at T1e;
   - NV shot-error spread (+-1 %);
   - positional disorder of 0.25 nm, repeated at 0.5 nm.

The gate errors come from the Stage-2 simulations:
- the CZ coherent-error table over spacing and class offset;
- the quasi-static law 0.40 (2 pi sigma t)^2.

Complexity, months and cost come from an explicit table of planning estimates in `search.py`,
not measurements.

## Result 1: a feasible region only at 5-10 K

| T (K) | per-temperature search: median Lambda (P10) | best on the front: median (P10) | what blocks it otherwise |
|---|---|---|---|
| 5 | 3.40 (2.22) | **3.68 (1.89)** | readout-limited |
| 10 | 3.26 (2.18) | **3.70 (1.90)** | readout-limited |
| 20 | 0 | none feasible | molecule T1 of 56 ms < readout / 0.5 %; storage bounded by T1e |
| 77 | 0 | none feasible | T1 3.3 ms against a 1.1 ms readout; storage bounded |
| 150 | 0 | none feasible | T1 0.77 ms |
| 250 | 0 | none feasible | T1 0.25 ms |
| 300 | 0 | none feasible | T1 0.17 ms; N@C60 signal loss under the laser [M] |

The front holds 2,700 feasible designs; 92 are non-dominated, 46 at 5 K and 46 at 10 K. All are
nuclear-memory islands (architecture B2 in `B_architectures.md`) with resonant NV readout and
nitrogen storage. 5 K and 10 K are equivalent within the Monte Carlo error (about 3 % on the
median).

## Result 2: representative front designs

All conditional on their listed hypotheses.

| pick | T | species, classes | r (nm) | storage | tracking | median Lambda (P10) | P(Lambda > 2) | 0.5 nm disorder: median | complexity | months | kEUR | hypotheses |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| highest Lambda | 10 K | deuterated, gradient | 4.54 | 17 mT @ 0.06 T | 5x | 3.70 (1.90) | 0.90 | 3.60 | 14.0 | 31 | 1085 | 9 |
| simplest and cheapest | 5 K | deuterated, 14N m_I 0/+1 | 4.32 | 5.9 mT @ 0.08 T | none | 2.99 (1.97) | 0.89 | 2.76 | 11.5 | 23 | 890 | 8 |
| fastest | 5 K | deuterated, 15N | 4.04 | 5.9 mT @ 0.06 T | none | 2.97 (2.04) | 0.93 | 2.67 | 12.0 | 22 | 940 | 8 |
| fewest hypotheses | 5 K | deuterated, gradient, non-resonant NV readout | 3.86 | 2.2 mT @ 0.07 T | none | 2.20 (0.53) | 0.56 | 2.20 | 12.5 | 27 | 1030 | 7 |

**Reading:**
- **The recommended baseline** is the simplest and cheapest design. It needs no gradient
  magnets and no strong RF; it is a deuterated derivative with prepared 14N m_I classes at
  about 4.3 nm. Its median Lambda is 3.0, P10 2.0, and it degrades gracefully with disorder.
- **The highest-Lambda design** buys only about 0.7 in Lambda with a gradient, 17 mT RF at
  cryogenic temperature and 5x tracking. That is not worth the complexity at this stage.
- **The fewest-hypotheses design is not robust** (P10 0.53). The cheapest evidence path is not
  the strongest architecture.

## Result 3: what the front is most sensitive to

**From the Stage-3 Stim stress cases** (Lambda from 5 to 7):

| change | Lambda |
|---|---|
| baseline | 2.4-2.7 |
| nitrogen T2 lowered to 17 ms | 1.9 |
| crosstalk 1e-3 | 2.05 |
| single-shot instead of majority readout | 1.2 |
| no storage | 1.07 |

**From the robustness Monte Carlo:**
- 0.5 nm positional disorder costs 3-10 % of the median Lambda.
- The bath-scale uncertainty dominates the P10.

## Caveats

- **The 2D crosstalk-isolation problem (F8)** is outside the engine. Every front design carries
  it as a hypothesis, and the S1 estimate in `C_2d_addressing.md` shows it can consume most of
  the margin.
- **The planning numbers** (months, cost) are order-of-magnitude estimates for a small team with
  partner labs, not quotes.
- **The two searches** (per-temperature GA and multi-objective front) disagree by about 0.3 in
  Lambda at 5 K. Neither is a proven optimum; the front values are the best found.
