# Room-temperature discovery watch (Gate 0, WS5)

Date: 2026-10-13.

**Generated table:** `rt_watch_table.md`, from `scripts/gate0_rt_watch.py`.

**Data:** `docs/experimental_gate0/data/rt_watch.json`.

## Scope

**The NV-pair no-go is not universal.** It covers one class: hyperfine-mediated control of
NV-13C registers at 300 K (P4-INTERACTION-BOUND). Claim 3 of Phase IV, "any architecture",
was never established. The other families below are watched, not excluded.

**SiC PL6 is its own family.** It is kept separate from the other 4H-SiC divacancies (PL1-PL5,
PL7). Their spectra, coherence and evidence levels differ, and the library holds full texts
for PL6 only.

**No optimisation without a mechanism.** No material search or parameter optimisation is run
unless a measured or clearly hypothesised mechanism exists for the specific operation that
blocks QEC. The watch lists **trigger measurements**: if one is published, the family is
re-evaluated.

## Families and triggers

| family | what blocks room-temperature QEC today | trigger measurement that would reopen it |
|---|---|---|
| NV- in diamond (13C registers) | hyperfine-mediated gates cannot beat electron T1 at 300 K (interaction bound); readout back-action on stored nuclei | a nuclear-nuclear gate not mediated by the electron; a gate that heralds electron T1 jumps as erasures; a 300 K electron T1 >= 30 ms (no known mechanism) |
| SiC PL6 divacancy | no room-temperature single-shot readout (`sic.single_shot_readout.rt` records its absence); registers read with averaged readout | single-shot readout of PL6 or its nuclear register at 300 K, >= 90 % in <= 1 ms; a measured room-temperature entangling-gate fidelity |
| other 4H-SiC divacancies (PL1-PL5, PL7) | room-temperature contrast, T1 and T2 largely unreported in the library | a full-text report of 300 K ODMR contrast, T1 and T2 for a named divacancy |
| V_Si in 4H-SiC | T1 500 us, T2 160 us at 300 K; no register QEC primitive | 300 K single-shot readout, or a 300 K nuclear register with entangling gates |
| hBN defects (V_B-, carbon) | 300 K Hahn T2 62 ns to 2.45 us; averaged readout | a 300 K single-defect T2 >= 100 us together with a nuclear register |
| molecular spins (radicals, triplets, metal complexes) | ensemble coherence only; no single-molecule readout at 300 K | room-temperature single-molecule spin readout by any method |
| N@C60 and derivatives | the 300 K signal is lost under the NV laser (Pinto 2020); no single-molecule readout | a photostable host keeping an N@C60 signal under 300 K NV readout |

## Cadence and cost

- **Cadence.** A literature check every quarter, and on any trigger publication that a team
  member notices.
- **Cost.** About one person-day per quarter.
- **What a check produces.** Each check updates the evidence library (`configs/evidence/`,
  `configs/strict/partner_candidates.yaml`), reruns `scripts/gate0_rt_watch.py`, and adds a
  dated line here. A trigger hit opens a scoped re-evaluation of that family. It does not
  open a broad search.

| date | change |
|---|---|
| 2026-10-13 | watch established from 20 systems in the library; no trigger hits |
