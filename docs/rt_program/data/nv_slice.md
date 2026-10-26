# NV architecture A at room temperature: QEC slice

Gate version 1; seed 20261011; commit 2969254cf636449e76bf44519d7fd77aa7f34841; runtime 17.9 min.

| run | t_round (ms) | eps_prep | eps_round (95% upper) | data error/round | B1 dark | B2 best (weakest) |
|---|---|---|---|---|---|---|
| phase_flip_3/realistic | 241.66 | 0.423 | 0.5000 (0.5000) sat | 0.474 | 0.500 | 0.0856 |
| phase_flip_3/realistic_init10 | 241.66 | 0.397 | 0.5000 (0.5000) sat | 0.468 | 0.500 | 0.0856 |
| phase_flip_3/bound_2kHz | 5.37 | 0.000 | 0.0737 (0.0743) | 0.072 | 0.240 | 0.0021 |
| phase_flip_3/bound_3kHz | 4.85 | 0.000 | 0.0523 (0.0528) | 0.051 | 0.223 | 0.0019 |
| phase_flip_3/bound_5kHz | 4.43 | 0.001 | 0.0328 (0.0332) | 0.033 | 0.209 | 0.0017 |
| phase_flip_3/bound_7kHz | 4.25 | 0.002 | 0.0260 (0.0263) | 0.027 | 0.202 | 0.0016 |
| phase_flip_3/bound_10kHz | 4.11 | 0.004 | 0.0218 (0.0221) | 0.025 | 0.197 | 0.0016 |
| phase_flip_3/bound_15kHz | 4.01 | 0.007 | 0.0185 (0.0187) | 0.025 | 0.193 | 0.0016 |
| phase_flip_3/bound_20kHz | 3.96 | 0.012 | 0.0168 (0.0170) | 0.029 | 0.191 | 0.0015 |
| phase_flip_3/bound_30kHz | 3.90 | 0.021 | 0.0200 (0.0202) | 0.045 | 0.189 | 0.0015 |
| phase_flip_3/bound_50kHz | 3.86 | 0.027 | 0.0502 (0.0507) | 0.095 | 0.188 | 0.0015 |
| five_qubit/realistic | 486.21 | 0.500 | 0.5000 (0.5000) sat | 0.491 | 0.500 | 0.1572 |
| five_qubit/realistic_init10 | 486.21 | 0.498 | 0.5000 (0.5000) sat | 0.489 | 0.500 | 0.1572 |
| five_qubit/bound_2kHz | 13.88 | 0.000 | 0.2190 (0.2215) | 0.215 | 0.408 | 0.0054 |
| five_qubit/bound_3kHz | 11.79 | 0.000 | 0.1619 (0.1634) | 0.158 | 0.381 | 0.0046 |
| five_qubit/bound_5kHz | 10.11 | 0.003 | 0.1121 (0.1131) | 0.108 | 0.354 | 0.0039 |
| five_qubit/bound_7kHz | 9.40 | 0.013 | 0.0894 (0.0901) | 0.088 | 0.341 | 0.0036 |
| five_qubit/bound_10kHz | 8.86 | 0.027 | 0.0679 (0.0684) | 0.069 | 0.330 | 0.0034 |
| five_qubit/bound_15kHz | 8.44 | 0.058 | 0.0546 (0.0551) | 0.064 | 0.321 | 0.0033 |
| five_qubit/bound_20kHz | 8.23 | 0.066 | 0.0472 (0.0476) | 0.069 | 0.317 | 0.0032 |
| five_qubit/bound_30kHz | 8.02 | 0.085 | 0.0469 (0.0473) | 0.091 | 0.312 | 0.0031 |
| five_qubit/bound_50kHz | 7.85 | 0.126 | 0.1048 (0.1058) | 0.174 | 0.308 | 0.0030 |
| five_qubit/ladder/realistic | 486.21 | 0.500 | 0.5000 (0.5000) sat | 0.491 | 0.500 | 0.1572 |
| five_qubit/ladder/+ perfect init | 486.21 | 0.493 | 0.5000 (0.5000) sat | 0.480 | 0.500 | 0.1572 |
| five_qubit/ladder/+ perfect init + bound readout | 13.41 | 0.036 | 0.2530 (0.2569) | 0.221 | 0.403 | 0.0052 |
| five_qubit/ladder/+ ... + ideal gates (bound) | 8.02 | 0.085 | 0.0469 (0.0473) | 0.091 | 0.312 | 0.0031 |
| five_qubit/ladder/bound x T1 10 | 8.02 | 0.060 | 0.0147 (0.0148) | 0.066 | 0.312 | 0.0031 |

## Surface codes on the star register

| set / d | t_round (ms) | eps_round |
|---|---|---|
| bound/d3 | 15.8 | 0.2440 |
| bound/d5 | 47.7 | 0.5000 |
| realistic_noise_ideal_gates/d3 | 961.4 | 0.5000 |
| realistic_noise_ideal_gates/d5 | 2884.5 | 0.5000 |

## Verdict (five-qubit code)

- **C1: conditional** — only the bound set reaches eps_prep 0.0848 < 0.1
- **C2: conditional** — only the bound set: eps_round 0.0469 < 0.05
- **C3: pass** — lookup/matching latency 1e-05 s < round 0.486 s; corrections are Pauli-frame updates
- **C4: fail** — the bound set does not beat even the weakest version of the best demonstrated physical memory over the same time
- **C5: fail** — logical error does not fall from d = 3 to d = 5 even in the bound set
- build candidate: False
