# Commercialisation and IP map (architecture program)

**Policy (from the program brief).**
- No broad commercial interface is built before the physics is validated.
- Czech defence-related materials or sensing work happens only where it is properly authorised.
- Customer deliverables are kept separate from proprietary engines.

**Status of this document.** It is not legal advice. Every IP item needs a professional
prior-art search before anyone treats it as protectable.

## Reusable modules and what a paying partner would get

| module | code | what it does | partner fit | customer deliverable | stays proprietary |
|---|---|---|---|---|---|
| evidence database and pre-registered gate | `alphaqchip.evidence`, `configs/evidence`, `verification` | provenance-checked parameters; measured / transferred / computed / assumed; go/no-go criteria fixed before results | hardware developers, investors doing technical due diligence | an evidence audit of a qubit claim: which numbers are measured, which are model, what blocks the claim | the gate rules, scoring, curation tooling |
| coherence-mechanism diagnostics | `arch.noise`, `arch.adduct` + `spin.cce`, `scripts/arch_coherence*` | coherence-order analysis; OU/filter-function fits; CCE of model solids; the electron-bath consistency test | molecular-spin and materials labs, including Israeli partners and semiconductor/materials groups | "what limits your T2, and which single experiment decides it", with numerical predictions | the fitting pipeline, model-solid builders, CCE workflows |
| spin-array addressing toolkit | `arch.dipolar`, `arch.addressing`, `arch.decoupling`, `arch.grape`, `arch.highfid` | class colouring; S > 1/2 spectral crowding; exact few-spin gates; controllability; decoupling residuals | spin-qubit hardware developers (molecular, donor, defect arrays) | a requirement sheet: spacing, classes, Rabi, gate errors for their species | the simulators and optimisers |
| QEC co-design | `arch.qec_sim`, `qec.*` | Stim memories with the architecture's own channels (bias, storage, readout, correlated Z Z) | hardware developers choosing readout and memory specifications | logical-error projections with stress cases, and the specification each component must meet | channel-extraction code, calibration data |
| discovery engine | `arch.search`, `arch.designs` | staged multi-objective search with uncertainty and robustness | none directly | design points and Pareto reports only | the engine, search spaces, priors and planning tables |

## Partner segments (in order of readiness)

1. **Molecular-spin and materials labs** (academic or industrial). The coherence diagnostics and
   experiment designs are ready now. M1-M3 are examples of the deliverable. This is the lowest
   risk and fastest to revenue.
2. **Hardware developers** (NV/SiC, molecular, donors). Evidence audits plus addressing and QEC
   requirement sheets.
3. **Israeli partners and semiconductor/materials labs.** Joint research on the hybrid
   NV-molecule interface (M4), where their fabrication meets our design and simulation.
4. **Czech defence-related materials and sensing, only where authorised.**
   - Room-temperature quantum sensing with endofullerene qudits is the derivative's
     demonstrated use (Chen et al. 2026). It is potentially dual-use.
   - Any engagement needs authorisation and an export-control review first (EU dual-use rules
     cover some quantum items).
   - Nothing in this program has been shared with such parties.

## IP flags (each needs a prior-art search)

| # | concept | where | strength |
|---|---|---|---|
| 1 | store-and-activate crosstalk isolation in molecular spin arrays: park data in the molecule's own nucleus, shelve the electron, activate selectively | `C_2d_addressing.md` section 4 | concept only; the scheme is still open (F8); weak until simulated |
| 2 | mixed-isotope endohedral spectral classes (14N m_I = 0 + 15N) for addressing S = 3/2 central transitions | `stage2.md` | moderate as a design rule; likely obvious to experts |
| 3 | an operating window for the electron-nitrogen swap: low field (0.05-0.15 T) for ENDOR enhancement, away from the NV level anticrossings | `stage2.md` | weak (known physics) |
| 4 | the method chain from coherence fits to a predicted paramagnetic-impurity density, as a diagnostic service | `coherence_opportunity.md` | method or know-how; better kept as a trade secret than patented |

**Recommendation:**
- Do not file anything yet [Reversible].
- Keep items 1 and 4 confidential until M4a and M1 report.
- Revisit item 1 after the crosstalk scheme is simulated.

## Fundraising narrative (honest version)

**What the work establishes:**
- **Room temperature.** It shows where room-temperature logical qubits with endofullerenes fail:
  - readout x T1, and photodegradation (measured);
  - with quantitative bounds that stand on their own.
- **Low temperature.** It identifies the one low-temperature architecture that survives,
  together with the cheap experiments that decide it (EUR 40-80k, 3 months).

**What strengthens the story:** a rigorous evidence pipeline that partners can buy now
(diagnostics and audits).

**What complicates it:**
- the logical-qubit route needs cryogenics (5-10 K);
- it competes with NV-13C registers, which have already run a fault-tolerant protocol;
- its distinguishing features are not yet demonstrated (M5).
