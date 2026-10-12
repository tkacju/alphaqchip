# Pareto front: NV architecture A (five-qubit code)

Hard constraints: round time < 1 s, memory not saturated. Objectives (all minimised): eps_round (95 % upper), eps_round / B2 (weakest), round time, undemonstrated assumptions, |T - 300 K|.

| A (kHz) | readout | init | T (K) | eps_round (upper) | eps/B2 | t_round (ms) | assumptions |
|---|---|---|---|---|---|---|---|
| 20 | bound_300 | perfect | 250 | 0.0323 | 10.15 | 8.2 | 4 |
| 30 | bound_300 | perfect | 250 | 0.0374 | 12.06 | 8.0 | 4 |
| 20 | bound_300 | perfect | 295 | 0.0547 | 17.17 | 8.2 | 4 |
| 30 | bound_300 | perfect | 295 | 0.0559 | 18.01 | 8.0 | 4 |
| 10 | waldherr13C_3000_whatif | perfect | 250 | 0.0666 | 2.39 | 73.7 | 3 |
| 10 | waldherr13C_3000_whatif | perfect | 295 | 0.1014 | 3.65 | 73.7 | 3 |
| 5 | dreau_measured | perfect | 250 | 0.1524 | 0.97 | 482.9 | 2 |
| 20 | waldherr14N_3000_whatif | perfect | 295 | 0.2097 | 7.61 | 73.0 | 3 |
| 5 | dreau_measured | perfect | 295 | 0.2243 | 1.43 | 482.9 | 2 |
| 10 | bound_300 | computed | 250 | 0.3106 | 90.65 | 8.9 | 3 |
| 10 | bound_300 | computed | 295 | 0.3216 | 93.84 | 8.9 | 3 |
| 20 | bound_300 | computed | 250 | 0.3430 | 107.69 | 8.2 | 3 |

Grid points: 96; saturated (infeasible): 59.
P(pass C2) of the best bound design (A = 20 kHz, 295 K) under resampled T1 and gamma/Omega: 0.21 (24 samples).
Designs with eps_round (upper) below the weakest B2 (F = 0.82): 1 of 96; below the central B2 (F = 0.87): 0.
