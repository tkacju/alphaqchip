# Request for quotation (draft): room-temperature NV experiment E1

**Draft, not sent.** No laboratory has been contacted, and no quotation, schedule or agreement
exists. Before sending:
- complete the screening and agreements in `collaboration_gating.md`;
- attach the confidential protocol (`e1_partner_protocol.md`) only under NDA.

## 1. What we ask you to quote

A measurement campaign on one room-temperature NV centre that hosts a symmetric pair of 13C
nuclei. The campaign compares how fast a two-nucleus zero-quantum coherence and a
single-nucleus coherence decay under repeated optical readout of the NV. The design, the
pre-registered pass/fail criteria and the analysis software are supplied by us.

**Work packages:**

| WP | content | deliverable |
|---|---|---|
| 1 | screen NVs in natural-abundance diamond for a symmetric 13C pair (expected 17-30 NVs) | identification spectra; the measured A_zz and A_perp (and dphi where possible) |
| 2 | calibrate: references, nuclear polarisation, mapping contrast, field alignment; pilot SQ decay | calibration report; the pilot SQ rate, which sets the frozen measurement grids |
| 3 | main run under protocol v1: interleaved, phase-cycled, receiver-alternated, laser-on and laser-off, RF-off control; at least 20 runs | raw data in schema `e1-raw-1` plus archived raw photon records |
| 4 | run the supplied analysis (`python -m e1_analysis analyze`) and return its report unedited | analysis report (JSON and markdown) |
| optional | a second register (single nucleus or asymmetric pair) as a control | same as WP 3 |

## 2. Capabilities we need to see

- A room-temperature confocal NV set-up with photon counting. A solid immersion lens or
  equivalent collection is strongly preferred: it cuts averaging time about 3x.
- Demonstrated dynamical-decoupling spectroscopy and polarisation of weakly coupled 13C
  nuclei.
- A field of ~0.5 T along the NV axis, aligned to <= 0.5 degree and stable to ~1e-5 per hour.
- MW at ~11.1 GHz with >= 20 MHz Rabi, and RF at ~5.35 MHz with ~10 kHz 13C Rabi.
- An AWG with a timing grid of <= 100 ps.
- Optional: repetitive single-shot nuclear readout at room temperature. It reduces the
  averaging time from days to hours.

## 3. What the quotation should itemise

- Set-up time (days, and the day rate), screening and the main run, separately.
- Diamond sample: supplied by you, or bought (natural-abundance electronic-grade CVD).
- Consumables and any hardware additions (e.g. a solid immersion lens).
- Personnel.
- The earliest start and the expected calendar duration.
- Assumptions that would change the price (e.g. failure to find a pair in 30 NVs).

Our planning estimate is EUR 10-30k in total. It is not a budget commitment and not a quote.

## 4. Terms we propose (to be negotiated)

- **Payment does not depend on the scientific outcome.** Acceptance is complete data that
  pass the schema validation and the documented calibrations, whatever T1-T3 show.
- **Criteria are frozen.** The pass/fail criteria are frozen before data (SHA-256 recorded in
  the protocol) and cannot be changed after the main run starts.
- **Data and publication.** Raw data are shared with both parties. Publication rights and
  authorship are agreed before the main run.
- **Agreements first.** An NDA and an IP agreement precede any confidential exchange.
  Export-control screening is completed by both sides first.

## 5. Contact

[to be completed by the project lead; no contact has been made]
