# Reusing external DFT and chemistry databases

Assessment of 2026-10-04: which public databases are useful for AlphaQChip,
what is integrated, and the rules for using them. The catalog in code
(`alphaqchip.databases.catalog`, `alphaqchip db datasets`) is the source of
truth for URLs and licence notes.

## Usefulness assessment

| source | access | what it gives AlphaQChip | status |
|---|---|---|---|
| **Materials Project** (OPTIMADE) | public, no key | DFT-relaxed host structures (diamond mp-66, 4H-SiC mp-11714, Si mp-149, C60 crystals mp-667273/mp-680372/mp-630227), atom densities, `_mp_stability` (energy above hull, formation energy per functional) | **integrated**; the 4H-SiC seeds cite mp-11714 |
| **Materials Project** (native API) | free key `MP_API_KEY` | band gaps, symmetry, more properties | **working**: all default summary fields confirmed with a key on 2026-10-04 (mp-149) |
| **Alexandria** (PBE, PBEsol) | OPTIMADE | functional cross-checks, extra configurations | integrated; PBEsol answers, PBE structure queries returned HTTP 500 on 2026-10-04 (their side) |
| **COD** | OPTIMADE, CC0 | *experimental* crystal structures, incl. molecular crystals | integrated (experimental provenance, F6); the diamond seed cites COD 9008564 |
| **CMR** (C2DB, QPOD) | download only | 2D hosts and point defects in 2D materials | OPTIMADE endpoint **retired**: every request redirects to optimade.org (2026-10-04), although the registry still lists it |
| **JARVIS-DFT**, OQMD, AFLOW, NOMAD, 2DMatpedia | OPTIMADE | more hosts; JARVIS meta-GGA gaps | reachable (2026-10-04); OQMD slow and intermittent (HTTP 502, timeouts); JARVIS non-standard (rule 8) |
| **PubChem** | public REST | identity (formula, SMILES, InChIKey), computed 3D conformers of small molecules | **integrated**; no 3D conformer exists for C60 |
| **MPtrj** | download (MIT) | pre-training data of universal MLIPs (MACE-MP-0) | catalogued; subset tooling ready |
| **OMat24** | Hugging Face (CC BY 4.0) | non-equilibrium structures (rattled, AIMD) closest to collision regimes | catalogued; subset tooling ready |
| **OMol25**, **tmQM** | Hugging Face (access-controlled) / GitHub (MIT) | open-shell molecules and transition-metal complexes: seed pool for molecular spin qubits | catalogued |
| SPICE, QM9 | download | closed-shell organics (linkers only / benchmarks) | catalogued, low relevance |

What none of them provides: N⁺ + C60 implantation trajectories, spin
coherence times, or single-shot readout data. Those still need targeted DFT /
spin-dynamics calculations and experiments.

## Commands

```bash
alphaqchip db providers [--discover]
alphaqchip db structures mp 'elements HAS ONLY "C" AND nsites=60'
alphaqchip db structure mp:mp-66 --yaml           # config block with provenance
alphaqchip db structure mp:mp-667273 --save c60_fcc.extxyz
alphaqchip db structures cod 'elements HAS "C" AND nelements=1'   # COD: no HAS ONLY / nsites
alphaqchip db structure cod:9008564                # experimental diamond
alphaqchip db molecule <name|CID> --save-3d mol.xyz
alphaqchip db mp-summary mp-66 mp-11714            # needs MP_API_KEY; values with units
alphaqchip db mp-summary mp-149 --json             # numbers as {value, unit}
alphaqchip db check                                # live status of every service
alphaqchip db check cod jarvis --timeout 60        # selected OPTIMADE providers
alphaqchip db datasets --relevance medium
```

## Live status check

`alphaqchip db check` queries the OPTIMADE registry, every known OPTIMADE
provider (`/v1/info` plus a one-result silicon query that must return an
entry), the MP API (only if a key is set) and PubChem, bypassing the cache.
It exits with code 3 if any service failed. Result on 2026-10-04: registry,
Materials Project, Alexandria PBEsol, COD, NOMAD, JARVIS, AFLOW, 2DMatpedia,
MP API and PubChem answered; Alexandria PBE (HTTP 500) and OQMD (timeout
after 15 s; 11 s on an earlier run) failed on the provider side.

### Setting `MP_API_KEY` on macOS

Store the key in the login Keychain. Run the command unchanged: macOS asks
twice for it ("password data for new item", "retype password for new item")
and you paste the key at each prompt. Nothing is echoed, and the key never
enters the command line, the shell history or the process list. Do not type
the key into the command itself.

```bash
security add-generic-password -U -a "$USER" -s MP_API_KEY -w
```

Load it in every new shell (add once):

```bash
echo 'export MP_API_KEY="$(security find-generic-password -a "$USER" -s MP_API_KEY -w 2>/dev/null)"' >> ~/.zshrc
```

`-U` replaces an existing item (use it after regenerating a key). Terminals
opened before the change keep the old value: open a new one or re-run the
`export` line. HTTP 401 means Materials Project rejected the key that was
sent. On Linux and HPC systems, set the key only in the shell where you fetch
data (`read -rs MP_API_KEY && export MP_API_KEY`).

## Cross-check performed (2026-10-04)

| host | Materials Project (DFT) | COD (experiment) | difference |
|---|---|---|---|
| diamond | mp-66: 177.20 atoms/nm³ | 9008564 (a = 3.5668 Å): 176.30 atoms/nm³ | 0.5 % |
| C60, fcc | mp-667273: 82.85 atoms/nm³ | 9011073 (a = 14.26 Å): 82.77 atoms/nm³ | 0.1 % |

The 2 % heuristic uncertainty on DFT densities covers these differences.

## C60 host crystals (2026-10-09)

`scripts/nc60_host_screen.py` searches the databases for crystals that could host N@C60:

- **COD.** Its text search (`fullerene`, `C60`, `fullerite`, `buckminsterfullerene`) returns
  the entries. The CIF files are downloaded and symmetry-expanded with ASE, because the COD
  OPTIMADE endpoint is too slow for about 1200 large structures.
- **Materials Project.** Structures with at least 60 sites that contain carbon, fetched over
  OPTIMADE.

`alphaqchip.databases.fullerene_hosts` finds the C60 cages in each periodic structure:
- clusters of bonded carbon atoms, located with a k-d tree over periodic images;
- at least 60 atoms on a 3.55 ± 0.35 Å sphere around a robust centre;
- no atom between the cage sphere and a bonded substituent, which separates C60 from C70, C76
  and fused cages.

It then classifies each structure:
- pristine;
- derivatised (an atom bonded to the cage);
- endohedral;
- fulleride (alkali or alkaline-earth present: C60 anions carry spin);
- metal present (the spin state cannot be read from the structure).

Each pristine, metal-free host is described:
- the nearest cage-cage spacing;
- the nuclear spins near a cage, from the isotope table;
- partial occupancy (disorder);
- optionally the nuclear-bath limit of the N@C60 T2 by CCE, with N at a cage centre.

Minimum images in skewed cells (e.g. the 60° primitive cell of fcc C60) need the 27
neighbouring images: rounding fractional coordinates alone picks wrong images beyond about
half the cell width.

## Rules

1. **Provenance is automatic.** Values built from a record carry provider,
   entry id, canonical URL, entry modification date, retrieval date, level of
   theory and licence note. DFT databases give `simulation`/F3, COD gives
   `experiment`/F6, PubChem conformers are force-field geometries.
2. **Uncertainty is stated, not implied.** Database values have no error bars;
   AlphaQChip attaches a labelled heuristic (2 % on DFT densities, 0.5 % on
   experimental ones). Replace it with a measured spread when one exists.
3. **Do not mix label sources in one MLIP training set.** Energies from
   different functionals, codes or U settings are not on a common scale.
   `atomistics.datasets.check_label_consistency` refuses such merges. Use
   MPtrj/OMat24 through a foundation model, then fine-tune on one consistent
   DFT set.
4. **Semi-local band gaps are too small.** Use them as descriptors, never as
   ground truth for feasibility.
5. **Licences.** COD (CC0), MPtrj (MIT), OMat24 (CC BY 4.0) and tmQM (MIT)
   were verified on 2026-10-04. The rest are marked "verify" and must be
   checked before publishing derived data.
6. **Offline / HPC.** Responses are cached in `$ALPHAQCHIP_DATA/cache/databases`
   (override with `ALPHAQCHIP_DB_CACHE`). Fetch on a login node, then run jobs
   with `ALPHAQCHIP_OFFLINE=1`: cached queries replay, uncached ones fail
   cleanly (exit code 3).
7. **Identify phases by lattice, not by site count.** The 8-site SiC entries
   in COD are cubic 3C-SiC conventional cells (a ≈ 4.35 Å); 4H-SiC (mp-11714)
   is hexagonal with c ≈ 10.07 Å. Check lattice vectors (or space group)
   before citing an entry for a polytype.
11. **Two ID formats.** The native MP API returns the new alphabetical IDs:
   `mp-149` came back as `mp-aaaaaaft` (149 in base 26 with a = 0, padded to
   8 letters), while OPTIMADE returned `mp-66` and `mp-11714` on the same day.
   Seeds cite the OPTIMADE form. The API JSON carries no units; per the MP
   documentation `volume` is in Å³ (per cell), `density` in g/cm³, `band_gap`
   in eV, `formation_energy_per_atom` and `energy_above_hull` in eV/atom
   (checked for mp-149: 2 × 28.0855 u / 40.3295 Å³ = 2.3128 g/cm³).
8. **Provider capabilities differ.** COD caps `page_limit` at 10 (the client
   adapts automatically) and does not support `HAS ONLY` or `nsites` queries;
   unsupported filters return HTTP 501 with an explanation. JARVIS returns
   nothing for `elements HAS` filters and for unfiltered queries, and lists
   one element per site; filter on `chemical_formula_reduced` there (the
   client normalises `elements`). An empty answer is not proof of absence.
9. **Credentials.** `MP_API_KEY` is read from the environment, stripped of
   surrounding whitespace (a line break pasted with the key is the usual
   mistake), sent only as a request header, and never cached or logged. A key
   with inner whitespace or control characters is refused without being shown.
   CLI errors, `--debug` tracebacks and run records redact the values of
   variables whose names contain KEY, TOKEN, SECRET, PASSWORD, ... . Compute
   nodes do not need the key: fetch on a login node, then run offline (rule 6).
10. **TLS.** Some Python builds (e.g. python.org on macOS) have no system CA
   store; the client uses `certifi` or `SSL_CERT_FILE`. Verification is never
   disabled.
