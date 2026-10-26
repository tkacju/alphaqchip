# Experimental Gate 0: independent validation and the first laboratory contract

Date: 2026-10-13. Branch `experimental-gate0`, stacked on `phase4-validation` (PR #16).
Nothing is merged.

**Status:**
- no laboratory has been contacted;
- no quotation, specimen access, data or external review exists;
- cost figures are planning estimates.

**Start here:** `decision.md` (the seven answers, the decisions and a self-review).

## Documents

| workstream | document | content |
|---|---|---|
| WS1 | [pr_audit.md](pr_audit.md) | PRs #12-#16: CI, reproduction, superseded results |
| WS1 | [decoder_correction.md](decoder_correction.md) | the d = 3 artefact: mechanism, fix, exact three-decoder comparison, census, corrected Lambda 3->5 |
| WS1 | [claim_registry.md](claim_registry.md) | generated from `configs/registry/claims.yaml`: 50 claims, 12 parameters, evidence coverage |
| WS2, WS6-B | [e1_partner_protocol.md](e1_partner_protocol.md) | **confidential** E1 protocol: hypotheses, competing explanations, sequences, grids, controls, gates, tests, power, data |
| WS2 | [e1_rfq.md](e1_rfq.md) | draft request for quotation (not sent) |
| WS3, WS6-D | [review_package.md](review_package.md), [reviews/](reviews/) | three code-level reviewer checklists; status OPEN |
| WS4 | [fullerene_gate.md](fullerene_gate.md) | Brown 2011 verified; specimens; ensemble-to-single-molecule swap constraint; the island's requirements |
| WS4, WS6-C | [m4a_specification.md](m4a_specification.md) | **confidential** M4a specimens, spectroscopy and laboratory requirements; thresholds |
| WS4 | [collaboration_gating.md](collaboration_gating.md) | NDA, IP and export-control steps; the derivative's restricted-party flag; stop rules |
| WS5 | [rt_discovery_watch.md](rt_discovery_watch.md), [rt_watch_table.md](rt_watch_table.md) | the room-temperature watch: families and trigger measurements |
| WS6-A | [one_pager_public.md](one_pager_public.md) | public-safe summary of verification capabilities |
| WS6-E | [software_validation_dossier.md](software_validation_dossier.md) | due-diligence view of the software |
| WS6-F | [decision_matrix.md](decision_matrix.md) | options by cost, probability of resolving, commercial relevance, roadmap |

## Code and data

| code | output (`data/`) | runtime |
|---|---|---|
| `src/alphaqchip/qec/dem_matching.py`, `qec/exact_ml.py` | — | — |
| `scripts/gate0_decoder_audit.py` | `decoder_correction.json` | 40 s |
| `scripts/gate0_reproduce.py --scratch DIR` | `reproduction.json` | ~30 min (7 workers) |
| `src/alphaqchip/registry.py`, `scripts/gate0_claim_registry.py [--fill-commits]` | `claim_registry_checks.json`, `../claim_registry.md` | seconds |
| `src/e1_analysis/` (standalone; `python -m e1_analysis`) | — | seconds |
| `scripts/gate0_e1_predictions.py` | `e1_predictions.json` (the frozen predictions) | 3 s |
| `scripts/gate0_export_e1_package.py` | `dist/e1_partner_package.tar.gz` (not committed) | seconds |
| `scripts/gate0_fullerene_gate.py` | `fullerene_gate.json` | ~3 min |
| `scripts/gate0_rt_watch.py` | `rt_watch.json`, `../rt_watch_table.md` | seconds |

**Run:** `PYTHONPATH=src python <script>` from the repository root.

**Decoder:** the default is the maximum-likelihood merge. `ALPHAQCHIP_DECODER=legacy`
reproduces the historical outputs.

**Tests (new):**
- `tests/unit/test_dem_matching.py` (9);
- `test_e1_analysis.py` (17);
- `test_registry.py` (10).
