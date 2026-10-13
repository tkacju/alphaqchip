# Collaboration gating: confidentiality, IP, export control and stop rules

Date: 2026-10-13. This is a checklist, not legal advice. Counsel must review each step.
**No partner has been contacted, no agreement exists, and no patentability assessment has
been made.**

## 1. Gate before any technical exchange

Every item below is required before confidential documents (`e1_partner_protocol.md`,
`m4a_specification.md`, the architecture documents) or restricted materials leave the
project.

| # | item | evidence to file | owner |
|---|---|---|---|
| 1 | Restricted-party screening of the partner institution and the named people (EU, UN and US lists, e.g. the US Consolidated Screening List) | dated screening printout | project lead |
| 2 | Export-control classification of what would be sent: technical data (control sequences, analysis code), samples (endohedral fullerenes, diamond), equipment. EU Dual-Use Regulation (EU) 2021/821 and national rules; US EAR if US-origin items or US persons are involved | written classification by counsel | counsel |
| 3 | NDA signed, covering the confidential documents listed above | signed copy | project lead |
| 4 | IP review: an invention disclosure for what the project treats as proprietary, before disclosure to the partner. Candidates for review: E1's dark-state interference prediction and the receiver-alternated E1 design; the island architecture; the decoder fix (likely not patentable as prior art and common practice: flag only) | disclosure memo; counsel's view | counsel |
| 5 | Data and publication agreement: ownership of raw data, authorship, publication timing, pre-registration (the frozen criteria hash) | signed agreement | both parties |
| 6 | For samples: material-transfer agreement, shipping classification, hazardous-goods check | MTA | both parties |

## 2. Specific flag: the C9H8O derivative

- The only known source of 14N@C60-C9H8O is the laboratory of Chen et al. (ChemRxiv 2026).
- Phase IV recorded that laboratory as NUDT. **The affiliation was not re-verified** (ChemRxiv
  refused automated access on 2026-10-13). Confirm it from the paper before any contact.
- **If the laboratory is at the National University of Defense Technology:**
  - NUDT has been on the US Entity List since 18 February 2015 (80 FR 8527), and its entry
    was revised on 24 June 2019 (Federal Register 2019-13245). Its current status and license
    policy must be checked on the live list.
  - Any exchange then needs counsel's advice first, under EU, Czech and US rules as
    applicable.
  - **The clean alternative** is to have the derivative synthesised by an EU laboratory from
    implanted N@C60 (the C9H8O addition chemistry is published). This adds cost and time but
    avoids the restricted-party question.
- The derivative is a hard dependency of M4a. If neither route is cleared, M4a cannot run on
  the island's material, and the island gate stays closed (§4).

## 3. Public versus confidential

| document | class |
|---|---|
| `one_pager_public.md` | public-safe: capabilities and method, no protocol parameters, no unpublished predictions |
| `e1_partner_protocol.md`, `e1_rfq.md` (with the protocol attached) | confidential |
| `m4a_specification.md` | confidential |
| `review_package.md` and the repository | confidential; shared with reviewers under NDA |
| `src/e1_analysis` | shareable with the E1 partner under the E1 NDA (no architecture code) |

## 4. Stop rules for the 5 K island

Stop the island track, with no further spend, if any of these holds:

| # | condition | review date |
|---|---|---|
| 1 | no cleared source of the C9H8O derivative (either route in §2) | 3 months after the decision to pursue M4a |
| 2 | no EPR/ENDOR laboratory with the M4a capability list returns a quotation | 3 months |
| 3 | M4a: T2n < 17 ms in the storage manifold at 5 K | at M4a's result |
| 4 | M4a: the intrinsic transfer floor t_swap / (2 T2e) of the derivative at 5 K exceeds the island's requirement (`fullerene_gate.md` §4) | at M4a's result |
| 5 | no laboratory able to attempt single-molecule NV readout of an endohedral fullerene (the Pinto 2020 class of set-up) can be identified | before any M4b spend |

**Reversibility.**
- Stopping is [Reversible]: a later measurement can reopen the track.
- Starting single-molecule work is [Hard to Reverse] in cost and time.
