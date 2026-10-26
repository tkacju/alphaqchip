# Evidence matrix: room-temperature ququart study (2026-10-20)

Generated from `evidence_matrix.yaml` by `scripts/rtq_evidence_table.py`; edit the YAML.

**How to read the matrix:**
- Values are as read in the source, with the conditions stated there.
- **What was read** says whether this is the full text, the supplied text, the abstract or a secondary description.
- Measured, simulated and proposed results are listed separately.
- A preprint and its published version are one entry.
- *n.r.* means not reported in the material read.

## Summary table

| id | source | read | system and conditions | room-temperature relevance |
|---|---|---|---|---|
| `chen2026` | B.-C. Chen et al., doi 10.26434/chemrxiv.15006604/v1 | supplied_text (full main text supplied by the user on 2026-10-12; the ChemRxiv page retur... | 14N@C60-C9H8O (indano[60]fullerene ketone adduct), S = 3/2, I = 1, 5-300 (relaxation); 295 for the quantum-control and sensing results | room-temperature ensemble EPR/ENDOR spectroscopy; selective Rabi rotations on resolved transitions (ensemble, orientation subset); four-level nutation in the m_I = +1 manifold; triple-quantum (cat) and double-quantum coherence with phase interferometry; AC se... |
| `pinto2020` | D. Pinto et al., doi 10.1038/s41467-020-20202-3 | full_text (Europe PMC PMC7746685); SI not read | 14N@C60 (pristine), single molecules drop-cast (filling 1e-4) on O-terminated (100) diamond, 4.7 (all positive results); 300 (negative test) | single-N@C60 detection, Rabi oscillations (up to 12.47 MHz) and spin echo at 4.7 K |
| `eckardt2015` | M. Eckardt et al., doi 10.1016/j.carbon.2015.08.073 | abstract-level only (ScienceDirect 403; abstract elided in OpenAlex/Semantic Scholar; con... | N@C60 ensembles, n.r. (thermal-stability limit ~550 K quoted by pinto2020) | complete decay of the N@C60 spin signal within minutes under high-power CW 532 nm; significantly lower decay with pulsed 532 nm |
| `gorgon2023` | S. Gorgon et al., doi 10.1038/s41586-023-06222-1 | full_text (PMC10432275); SI not read | TTM-1Cz-An and TTM-1Cz-PhAn radical-anthracene (R-A) and (TTM-1Cz)2-An (R-A-R), 10 (ODMR), 80 (nutation, Rabi, T_m), 295 (trESR, ODMR, pulsed ESR in films) | room-temperature trESR, ODMR and pulsed ESR of a photoexcited quartet (ensemble); Rabi oscillations of the quartet at 80 K (Omega_M up to ~70) |
| `privitera2025` | A. Privitera et al., doi 10.1021/jacs.4c10632 | full_text of the published version (PMC11726572); arXiv v1 PDF also retrieved; SI not read | VO(IV) porphyrin - free-base porphyrin meso-meso dimer (VO-FP); 51V I = 7/2, 85 and room temperature | room-temperature spin polarisation of a photoexcited quartet with resolved 51V hyperfine structure |
| `mena2024` | A. Mena et al., doi 10.1103/PhysRevLett.133.120801 | full_text arXiv v1; published abstract (Europe PMC) | pentacene in p-terphenyl (photoexcited triplet, S = 1), 293 | optically detected Rabi, Ramsey and Hahn echo at room temperature (ensemble) |
| `soltamov2019` | V. A. Soltamov et al., doi 10.1038/s41467-019-09429-x | full_text (PMC6459825); SI not read | V_Si (S = 3/2) in 6H-28SiC (29Si 1 %), 4H-28SiC, natural 4H-SiC; made by 2 MeV electron (1e18 cm^-2) or neutron (1e15 cm^-2) irradiation, room temperature | room-temperature excitation and coherent control (Rabi, pi 1.2 us; Ramsey) of qudit modes in an inhomogeneous ensemble |
| `xiong2025` | Q. Xiong et al., doi 10.1021/acs.jpclett.5c01611 | abstract (ACS page, Europe PMC); full text and SI not accessible (ACS 403/paywall; the Ox... | 14N@C60 in the cocrystal PdF20TPP.C60/N@C60.8Benzene (ENF-PdTPP), 250 ('near-room temperature') | three-level superposition prepared at 250 K and validated by quantum phase interference; controllable quantum phase vs evolution time |
| `farrington2012` | B. J. Farrington et al., doi 10.1002/anie.201107490 | abstract (OpenAlex) + secondary description (Macpherson et al., R. Soc. Open Sci. 5, 1803... | N@C60-N@C60 linked by double 1,3-dipolar cycloaddition to an oligo(p-phenylene) bis(aldehyde) | synthesis of a chemically linked two-spin N@C60 dimer; measurement of the paramagnetic dipolar coupling strength (value not verified here) |
| `brown2011` | R. M. Brown et al., doi 10.1103/PhysRevLett.106.110504 | full_text (arXiv) | 15N@C60 (I = 1/2) in solid C60, dilute, 10 (storage result); relaxation data 10-80 K | two-way process fidelity 0.88 (process tomography); about 94 % with BB1 composite microwave pulses |
| `zhou2022` | S. Zhou et al., doi 10.1002/anie.202115263 | full_text (accepted manuscript, University of Greenwich repository) | N@C60 / N@C70 bis-adducts with spiro addends: \|D\| 8.4, 8.9, 14.7, 5.0 MHz, 80-100 | addressing of all three transitions in an aligned ensemble (a powder overlaps); multilevel Rabi; geometric-phase manipulation (EPR, ensemble) |
| `fu2022` | P.-X. Fu et al., doi 10.1002/anie.202212939 | abstract only |  | ensemble EPR on subgroups of the 12 levels split by hyperfine coupling; parallel Z and X gates; an ensemble 'QEC' raising the correct rate by up to 17.82 % (temperature and protocol not verified) |
| `liu2012` | G. Liu et al., doi 10.1021/ja209763u | abstract |  | a Cu(II) tetraphenylporphyrin suppressed the N@C60 ESR signal through a 27.0 MHz intramolecular dipolar coupling; demetalation recovered 82 % of the signal |
| `zhou2016` | S. Zhou et al., doi 10.1021/jacs.5b11641 | abstract |  | distance-dependent N@C60-CuPc dipolar coupling; tuning by spacer and concentration; CuPc aggregation |
| `liu2011` | G. Liu et al., doi 10.1016/j.cplett.2011.04.039 | abstract (recorded 2026-10-12) |  | a pyrrolidine adduct significantly lowers the photolytic stability of N@C60; proposed mechanism: C-C bond dissociation and inversion of the endohedral N |
| `pdp_c60_2025` | Photoexcited Triplet State of Fullerene-Palladium Porphyrin Dyad as a Spin Qutrit et al., doi 10.1002/adfm.202426013 | abstract |  | three-level superposition and phase interference in the photoexcited triplet of a C60-PdP dyad (temperature not verified) |
| `dreau2013` | A. Dreau et al., doi 10.1103/PhysRevLett.110.060502 | full_text (arXiv:1210.6195 v2) |  | room-temperature single-shot readout of a 13C (A_zz 380 kHz) at 0.2 T: F = 96 +- 1.2 %, 120 ms (~20 000 repetitions); initialisation > 99 % by thresholding; 14N readout F = 83 +- 2 % at 0.528 T, limited by 14N relaxation under illumination |
| `neumann2010` | P. Neumann et al., doi 10.1126/science.1189075 | abstract |  | single-shot QND readout of a single nuclear spin in a room-temperature solid |
| `schlipf2017` | L. Schlipf et al., doi 10.1126/sciadv.1701116 | full_text (PMC5553819) |  | NV DEER of spin-labelled peptides on diamond; side peaks under ambient conditions (likely >= 50 spins); label-label coupling 5.2 +- 1.0 MHz |
| `azafullerene_nv_2025` | Interaction between shallow NV- centers and spin-active azafullerenes on hydrogenated and fluorinated diamond (001) surfaces (2025) et al., doi 10.1103/wphk-p6qb | abstract |  | first principles: H-terminated diamond quenches the C59N radical spin (charge transfer, NV0); F-termination keeps NV- and the radical; consistent with observed PL quenching |
| `triangulene2026` | Solution-synthesized stable triaza[4]triangulene triradical with a quartet ground state et al., doi 10.1038/s41467-026-69048-1 | abstract |  | an organic S = 3/2 ground state stable under ambient conditions (half-life ~9 days solid, 28 h air-saturated solution); doublet-quartet gap 3.18 kcal/mol; cw and pulsed EPR |

## Full entries

### `chen2026`

B.-C. Chen, P.-X. Fu, J.-Y. Yuan, Y.-S. Zhang, S.-S. Wang, S. Zhou, Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, ChemRxiv (2026). doi: 10.26434/chemrxiv.15006604/v1

- **Status / version:** preprint v1, posted 27 July 2026, not peer reviewed (CC-BY-NC-ND); OpenAlex lists 0 citations
- **What was read:** supplied_text (full main text supplied by the user on 2026-10-12; the ChemRxiv page returns HTTP 403 to automated access). Supplementary Information (Figs S4-S10, Supplementary Note 4, synthesis characterisation) NOT available
- **Author group:** NUDT / SCUT Spin-X (S. Zhou); shares authors with xiong2025, zhou2022, fu2022
- **Material:** 14N@C60-C9H8O (indano[60]fullerene ketone adduct), S = 3/2, I = 1
- **Isotope:** 14N
- **Host / concentration:** powder: ~7e-3 % N@C60-C9H8O in the empty C60-C9H8O precursor (fraction ~7e-5), flame-sealed under N2; CS2 solution samples also prepared (no solution data reported)
- **Orientation:** random (powder); ZFS axis along the addend; satellites spread with orientation, central line orientation-independent; nine transitions partly overlap
- **Temperature (K):** 5-300 (relaxation); 295 for the quantum-control and sensing results
- **Field / band:** X band: pulsed 9.60 GHz, cw 9.57 GHz (~0.343 T); ENDOR at 3441 and 3463 G
- **Ensemble or single:** ensemble (inductive pulsed EPR)
- **Computational manifold:** ground state
- **Spin Hamiltonian:** g 2.00165; |D| 17.17 MHz (D > 0 from room-temperature ENDOR); E 0.39 MHz; A(14N) 15.86 MHz; ENDOR lines 6.8 / 9.0 / 22.8 / 24.9 MHz for mS = +1/2 / -1/2 / +3/2 / -3/2
- **T1:** slow component of a biexponential inversion recovery, four transitions: 174-273 us at room temperature; 0.34-1.19 s at 5 K; 1/T1 ~ T^1.3 below 20 K, T^2.2 above (Raman)
- **T2*:** n.r.
- **Echo T2:** 7.63 us at room temperature, Hahn, single exponential (which transition: n.r.)
- **Protected coherence:** 38.2 us with CPMG (T2 ~ n^0.62 with the number of pulses); this is the '~38 us' of the abstract
- **State lifetime:** not applicable (ground state)
- **Transitions / coherence orders:** single-quantum (all transitions, nutation, Rabi ratio sqrt3:2); double-quantum T2 3.68 us; triple-quantum 'cat' (|-3/2,+1> + |+3/2,+1>)/sqrt2 T2 2.27 us from the envelope of a phase interferogram with five refocusing pulses; all in the m_I = +1 manifold
- **Initialisation:** thermal (Boltzmann) only, ~1.5e-3 polarisation per transition at X band, 295 K
- **Readout:** inductive echo of an ensemble; no single-molecule or single-shot readout; population changes inferred from echo intensity on |1> <-> |4>
- **Averaging / uncertainty:** error bars are standard errors of fits; number of averages n.r.; Allan deviation saturates beyond ~5 s
- **Demonstrated (measured):** room-temperature ensemble EPR/ENDOR spectroscopy; selective Rabi rotations on resolved transitions (ensemble, orientation subset); four-level nutation in the m_I = +1 manifold; triple-quantum (cat) and double-quantum coherence with phase interferometry; AC sensitivity 4e-8 T Hz^-1/2 (CPMG); relative sensitivity 1.84x (DQ) and 1.87x (cat) vs single-quantum
- **Simulated:** EasySpin spectra; numerical simulation of the cat-state interferogram (Supplementary Fig. S10, not available)
- **Proposed (untested):** 10^-9-10^-10 T Hz^-1/2 with 100x concentration and a permanent magnet; 'advanced quantum information processing'
- **Not reported:** gate fidelity, randomized benchmarking or state tomography; single-molecule data; any optical exposure, photostability or optical interface; initialisation beyond thermal; entanglement
- **Optical / thermal exposure:** thermal stability of the precursor by TGA (higher decomposition onset than other C60 derivatives; numbers in SI, not available); no optical data
- **Caveats:** 'beyond the SQL' compares coherence orders within one ensemble with thermal polarisation; it is not an entanglement claim; orientation-selected subsets of a powder are addressed; 'full coherent control' applies to the resonant subset; the bath causing the n^0.62 CPMG scaling is called an electron-spin bath while the sample is called dilute: unresolved
- **Used in:** C1; C2; C3; C5; C7

### `pinto2020`

D. Pinto, D. Paone, B. Kern, T. Dierker, R. Wieczorek, A. Singha, D. Dasari, A. Finkler, W. Harneit, J. Wrachtrup, K. Kern, Readout and control of an endofullerene electronic spin, Nat. Commun. 11, 6405 (2020). doi: 10.1038/s41467-020-20202-3

- **Status / version:** peer reviewed
- **What was read:** full_text (Europe PMC PMC7746685); SI not read
- **Material:** 14N@C60 (pristine), single molecules drop-cast (filling 1e-4) on O-terminated (100) diamond
- **Isotope:** 14N
- **Host / concentration:** diamond surface, ultrahigh vacuum 1e-10 mbar
- **Orientation:** uncontrolled; surface-induced D 1.52 MHz (fit), hyperfine fitted 19 MHz
- **Temperature (K):** 4.7 (all positive results); 300 (negative test)
- **Field / band:** 9.697 mT
- **Ensemble or single:** single molecule via one shallow NV (3-8 nm deep), DEER
- **Computational manifold:** ground state
- **T1:** n.r.
- **T2*:** n.r.
- **Echo T2:** single N@C60 T2 >= 1 us (lower limit, set by the NV echo T2 ~ 2.5 us)
- **Coupling:** NV-N@C60 dipolar 0.29 +- 0.02 MHz, distance 5.6(1) nm
- **Initialisation:** none (unpolarised)
- **Readout:** detection through NV DEER (averaged, not single-shot)
- **Demonstrated (measured):** single-N@C60 detection, Rabi oscillations (up to 12.47 MHz) and spin echo at 4.7 K
- **Negative result:** at 300 K under the readout laser all hyperfine side peaks vanished, leaving a broad featureless dip; consistent with earlier room-temperature attempts; proposed causes: thermo-optical decay (photoreaction to a radical) or thermally assisted fast dephasing of an intact spin; at 4.7 K stable for weeks
- **Optical / thermal exposure:** laser power and exposure time of the 300 K test n.r. in the text read
- **Caveats:** about 1 NV in 22 coupled to a molecule; room-temperature NV readout of a fullerene spin has not been demonstrated
- **Used in:** C3; C4; F-optical

### `eckardt2015`

M. Eckardt, R. Wieczorek, W. Harneit, Stability of C60 and N@C60 under thermal and optical exposure, Carbon 95, 601 (2015). doi: 10.1016/j.carbon.2015.08.073

- **Status / version:** peer reviewed
- **What was read:** abstract-level only (ScienceDirect 403; abstract elided in OpenAlex/Semantic Scholar; content as recorded from the abstract on 2026-10-12 in configs/evidence/nc60.yaml)
- **Material:** N@C60 ensembles
- **Temperature (K):** n.r. (thermal-stability limit ~550 K quoted by pinto2020)
- **Ensemble or single:** ensemble ESR
- **Demonstrated (measured):** complete decay of the N@C60 spin signal within minutes under high-power CW 532 nm; significantly lower decay with pulsed 532 nm
- **Proposed (untested):** mechanism: radical formation (adiabatic photoreaction) or thermally assisted fast dephasing
- **Missing for this study:** intensity, fluence, decay constants, wavelength dependence, quantum yield: needed to convert to a per-photon destruction yield
- **Used in:** C3; F-optical

### `gorgon2023`

S. Gorgon, K. Lv, J. Grune, B. H. Drummond, W. K. Myers et al., Reversible spin-optical interface in luminescent organic radicals, Nature 620, 538 (2023). doi: 10.1038/s41586-023-06222-1

- **Status / version:** peer reviewed
- **What was read:** full_text (PMC10432275); SI not read
- **Material:** TTM-1Cz-An and TTM-1Cz-PhAn radical-anthracene (R-A) and (TTM-1Cz)2-An (R-A-R)
- **Host / concentration:** 200 uM toluene (optics, ESR), 5 % in PMMA films (ODMR, room-temperature ESR)
- **Temperature (K):** 10 (ODMR), 80 (nutation, Rabi, T_m), 295 (trESR, ODMR, pulsed ESR in films)
- **Field / band:** X band ~9.4-9.8 GHz
- **Ensemble or single:** ensemble
- **Computational manifold:** photoexcited quartet 4[D0T1] (R-A), quintet (R-A-R); ground state doublet
- **T1:** ground-state D0 of R-A-R in film at 295 K: 20 +- 1 us (pulsed inversion recovery)
- **Echo T2:** quartet T_m 1.5 +- 0.1 us at 80 K (frozen toluene); not reported at 295 K
- **State lifetime:** TTM-1Cz-An emission 55 +- 1 ns and 434 +- 5 ns components (295 K, toluene)
- **Signal detectability (not a T2):** quartet echoes detectable up to 10 us after photoexcitation at 295 K (NOT a coherence time)
- **Initialisation:** ISC-type polarisation, prompt majority in m_s = +-1/2; quartet yield ~73 % (toluene, room temperature) vs 'near-unity generation yield' in the abstract (different quantities; we use 73 %)
- **Readout:** ODMR at 293-295 K in PMMA films, negative sign; contrast magnitude n.r. in the text read ('comparable to 10 K')
- **Demonstrated (measured):** room-temperature trESR, ODMR and pulsed ESR of a photoexcited quartet (ensemble); Rabi oscillations of the quartet at 80 K (Omega_M up to ~70)
- **Proposed (untested):** qudit and sensing applications
- **Not reported:** photostability; single-molecule readout; gates or fidelities
- **Used in:** C6

### `privitera2025`

A. Privitera, A. Chiesa, F. Santanni, A. Carella, D. Ranieri, A. Caneschi, M. D. Krzyaniak, R. M. Young, M. R. Wasielewski, S. Carretta, R. Sessoli, Room-Temperature Optical Spin Polarization of an Electron Spin Qudit in a Vanadyl-Free Base Porphyrin Dimer, J. Am. Chem. Soc. (2025). doi: 10.1021/jacs.4c10632

- **Status / version:** peer reviewed (published version read)
- **What was read:** full_text of the published version (PMC11726572); arXiv v1 PDF also retrieved; SI not read
- **Material:** VO(IV) porphyrin - free-base porphyrin meso-meso dimer (VO-FP); 51V I = 7/2
- **Host / concentration:** ~200 uM toluene (room temperature, liquid solution); frozen toluene and 5CB liquid crystal at 85 K
- **Temperature (K):** 85 and room temperature
- **Field / band:** X band TREPR (300-380 mT)
- **Ensemble or single:** ensemble, TREPR (direct detection, cw microwaves)
- **Computational manifold:** photoexcited trip-quartet; ground-state doublet NOT polarised ('rules out a significant polarization of the ground state D0')
- **T1:** inferred long (several us) from polarisation persistence; not measured by inversion recovery
- **Echo T2:** n.r. (no pulsed experiments at room temperature)
- **State lifetime:** FP triplet decays in 46.3 +- 0.4 us at room temperature (160 +- 1 us at 85 K)
- **Signal detectability (not a T2):** room temperature: net emissive at 0.5 us, absorptive within ~1 us (spin-lattice relaxation), signal persists > 14 us (NOT a coherence time)
- **Initialisation:** non-Boltzmann trip-quartet populations from simulation fits (parameters a, r ~ 0.1); sizable hyperfine-state polarisation in the simulation
- **Demonstrated (measured):** room-temperature spin polarisation of a photoexcited quartet with resolved 51V hyperfine structure
- **Simulated:** TREPR spectra and population model
- **Proposed (untested):** polarising/coupling ground-state qubits and qudits with photoinduced triplets; ground-state D0 polarisation by tuning exchange
- **Preprint / versions:** arXiv:2408.02104 v1 (4 Aug 2024): the same work, counted once
- **Used in:** C6

### `mena2024`

A. Mena, S. K. Mann, A. Cowley-Semple, E. Bryan, S. Heutz, D. R. McCamey, M. Attwood, S. L. Bayliss, Room-Temperature Optically Detected Coherent Control of Molecular Spins, Phys. Rev. Lett. 133, 120801 (2024). doi: 10.1103/PhysRevLett.133.120801

- **Status / version:** peer reviewed (only arXiv v1 full text read)
- **What was read:** full_text arXiv v1; published abstract (Europe PMC)
- **Material:** pentacene in p-terphenyl (photoexcited triplet, S = 1)
- **Host / concentration:** 0.01 % crystal; 0.1 % 100 nm evaporated film
- **Temperature (K):** 293
- **Field / band:** zero applied field (sublevels Tx, Ty, Tz; D 1396 MHz, E -53 MHz)
- **Ensemble or single:** ensemble ODMR
- **Computational manifold:** photoexcited triplet
- **T2*:** 390 +- 20 ns (crystal); 120 +- 50 ns (film)
- **Echo T2:** 1.17 +- 0.02 us (Tx-Tz), 1.56 +- 0.01 us (Ty-Tz with multi-level control); film 750 +- 30 ns
- **State lifetime:** triplet sublevel depopulation ~35-500 us
- **Initialisation:** Px:Py:Pz ~ 0.76:0.16:0.08 after optical pumping; ISC yield ~63 %
- **Readout:** PL contrast ~10 % (Rabi), up to 11 % pulsed ODMR in film; 7 % with multi-level driving vs ~0.4 % single tone on Ty-Tz
- **Demonstrated (measured):** optically detected Rabi, Ramsey and Hahn echo at room temperature (ensemble)
- **Proposed (untested):** single-chromophore room-temperature readout; sensing
- **Preprint / versions:** arXiv:2402.07572 v1 (12 Feb 2024): the same work, counted once; v1 abstract says PL contrast 'exceeding 10 %', the published abstract 'exceeding 15 %' (version difference; full published text not read)
- **Used in:** C6

### `soltamov2019`

V. A. Soltamov, C. Kasper, A. V. Poshakinskiy, A. N. Anisimov, E. N. Mokhov, A. Sperlich, S. A. Tarasenko, P. G. Baranov, G. V. Astakhov, V. Dyakonov, Excitation and coherent control of spin qudit modes in silicon carbide at room temperature, Nat. Commun. 10, 1678 (2019). doi: 10.1038/s41467-019-09429-x

- **Status / version:** peer reviewed
- **What was read:** full_text (PMC6459825); SI not read
- **Material:** V_Si (S = 3/2) in 6H-28SiC (29Si 1 %), 4H-28SiC, natural 4H-SiC; made by 2 MeV electron (1e18 cm^-2) or neutron (1e15 cm^-2) irradiation
- **Temperature (K):** room temperature
- **Field / band:** 0-222 uT; 2D = 26.8 MHz (V3 in 6H)
- **Ensemble or single:** ensemble, two-frequency ODMR (788 nm, ~10 mW, 10 um spot)
- **Computational manifold:** ground state (optically pumped)
- **T2*:** spin packets 168 +- 7 ns and 357 +- 24 ns (two-frequency Ramsey)
- **Initialisation:** optical pumping preferentially into m_S = +-1/2 (a Kramers pair, not one level)
- **Readout:** Delta PL/PL; spectral holes down to 250 kHz
- **Demonstrated (measured):** room-temperature excitation and coherent control (Rabi, pi 1.2 us; Ramsey) of qudit modes in an inhomogeneous ensemble
- **Simulated:** multipole relaxation theory of qudit-mode spectra
- **Proposed (untested):** absolute DC magnetometry, qudit protocols
- **Role:** mechanism benchmark (S = 3/2 optical interface in a crystal); different material, dimension of the optical cycle and operating field
- **Used in:** C6; C7

### `xiong2025`

Q. Xiong, Y.-H. Wang, P.-X. Fu, C.-H. Wu, B.-C. Chen, J.-Y. Liu, S. Gao, Z. Liu, Y.-X. Wang, S. Zhou, S.-D. Jiang, Near-Room-Temperature Phase Gate in a Molecular High-Spin Qudit of Cocrystallized Endofullerene, J. Phys. Chem. Lett. 16, 7710 (2025). doi: 10.1021/acs.jpclett.5c01611

- **Status / version:** peer reviewed
- **What was read:** abstract (ACS page, Europe PMC); full text and SI not accessible (ACS 403/paywall; the Oxford repository file found by search is a different paper, Hu et al. 2018 Gd2@C79N)
- **Author group:** same group as chen2026 (correlated evidence)
- **Material:** 14N@C60 in the cocrystal PdF20TPP.C60/N@C60.8Benzene (ENF-PdTPP)
- **Orientation:** crystalline (fixed orientations); 'distinct transition addressability in the frequency domain'
- **Temperature (K):** 250 ('near-room temperature')
- **Echo T2:** ~5.47 us at 250 K
- **Demonstrated (measured):** three-level superposition prepared at 250 K and validated by quantum phase interference; controllable quantum phase vs evolution time
- **Simulated:** the C-phase gate: the SI contents list 'simulation of the C-phase gate'; the '23.5 MHz' gate is a proposal or simulation, not an executed gate (as far as the accessible material shows)
- **Not reported:** 295-300 K data; fidelity
- **Used in:** K-su4-rt; ladder

### `farrington2012`

B. J. Farrington, M. Jevric, G. A. Rance, A. Ardavan, A. N. Khlobystov, G. A. D. Briggs, K. Porfyrakis, Chemistry at the Nanoscale: Synthesis of an N@C60-N@C60 Endohedral Fullerene Dimer, Angew. Chem. Int. Ed. 51, 3587 (2012). doi: 10.1002/anie.201107490

- **Status / version:** peer reviewed
- **What was read:** abstract (OpenAlex) + secondary description (Macpherson et al., R. Soc. Open Sci. 5, 180338 (2018), full text); Wiley 403; repository copy behind a bot check (not bypassed)
- **Material:** N@C60-N@C60 linked by double 1,3-dipolar cycloaddition to an oligo(p-phenylene) bis(aldehyde)
- **Ensemble or single:** cw-EPR of the dimer; two-spin signal obtained by subtracting a one-spin spectrum; starting material spin fraction > 50 % (per Macpherson 2018)
- **Demonstrated (measured):** synthesis of a chemically linked two-spin N@C60 dimer; measurement of the paramagnetic dipolar coupling strength (value not verified here)
- **Proposed (untested):** use as an element of a quantum computing register
- **Not reported:** any entangling gate or entanglement
- **Related:** plant2013 (Chem. Sci. 4, 2971): two-step route to (14N@C60)2, (15N@C60)2 and 14N@C60-15N@C60 dimers; 'may be used to demonstrate entanglement' (proposed); 15N@C60-C60 dimer D 14.6 MHz, E 0.56 MHz. macpherson2018: controlled entanglement 'will require a high spin purity N@C60 sample'
- **Used in:** C5

### `brown2011`

R. M. Brown, A. M. Tyryshkin, K. Porfyrakis, E. M. Gauger, B. W. Lovett, A. Ardavan, S. A. Lyon, G. A. D. Briggs, J. J. L. Morton, Coherent state transfer between an electron and nuclear spin in 15N@C60, Phys. Rev. Lett. 106, 110504 (2011). doi: 10.1103/PhysRevLett.106.110504

- **Status / version:** peer reviewed (arXiv v2 full text read)
- **What was read:** full_text (arXiv)
- **Material:** 15N@C60 (I = 1/2) in solid C60, dilute
- **Isotope:** 15N
- **Temperature (K):** 10 (storage result); relaxation data 10-80 K
- **Field / band:** X band, ~0.35 T
- **Ensemble or single:** ensemble pulsed EPR/ENDOR
- **Encoded dimension:** a qubit: the inner m_S = +-1/2 pair in m_I = -1/2, stored in the m_S = +1/2 nuclear subspace; storage in the m_S = +-3/2 subspaces 'not possible using this sequence'
- **Storage time:** T2n = 135 +- 13 ms at 10 K (T2e = 160 us at 10 K)
- **Transfer fidelity:** two-way process fidelity 0.88 (process tomography); about 94 % with BB1 composite microwave pulses
- **Preprint / versions:** arXiv:1011.5157 v2: the same work, counted once
- **Used in:** C1; K-nuclear-memory

### `zhou2022`

S. Zhou, J. Yuan, Z.-Y. Wang, K. Ling, P.-X. Fu, Y.-H. Fang, Y.-X. Wang, Z. Liu, K. Porfyrakis, G. A. D. Briggs, S. Gao, S.-D. Jiang, Implementation of Quantum Level Addressability and Geometric Phase Manipulation in Aligned Endohedral Fullerene Qudits, Angew. Chem. Int. Ed. 61, e202115263 (2022). doi: 10.1002/anie.202115263

- **What was read:** full_text (accepted manuscript, University of Greenwich repository)
- **Author group:** same group as chen2026
- **Material:** N@C60 / N@C70 bis-adducts with spiro addends: |D| 8.4, 8.9, 14.7, 5.0 MHz
- **Host / concentration:** nematic MBBA, aligned at room temperature in 350 mT, then frozen to 100 K; order parameter Ozz up to 0.61
- **Temperature (K):** 80-100
- **Demonstrated (measured):** addressing of all three transitions in an aligned ensemble (a powder overlaps); multilevel Rabi; geometric-phase manipulation (EPR, ensemble)
- **Not reported:** error-tolerance evaluation or fidelity ('beyond the scope')
- **Used in:** C1; X2

### `fu2022`

P.-X. Fu et al., Multiprocessing Quantum Computing through Hyperfine Couplings in Endohedral Fullerene Derivatives, Angew. Chem. Int. Ed. 61, e202212939 (2022). doi: 10.1002/anie.202212939

- **What was read:** abstract only
- **Author group:** same group as chen2026
- **Demonstrated (measured):** ensemble EPR on subgroups of the 12 levels split by hyperfine coupling; parallel Z and X gates; an ensemble 'QEC' raising the correct rate by up to 17.82 % (temperature and protocol not verified)
- **Caveat:** ensemble error-correction demonstrations are not fault-tolerant QEC with mid-circuit measurement

### `liu2012`

G. Liu et al., N@C60-Porphyrin: A Dyad of Two Radical Centers, J. Am. Chem. Soc. (2012). doi: 10.1021/ja209763u

- **What was read:** abstract
- **Demonstrated (measured):** a Cu(II) tetraphenylporphyrin suppressed the N@C60 ESR signal through a 27.0 MHz intramolecular dipolar coupling; demetalation recovered 82 % of the signal
- **Used in:** route B

### `zhou2016`

S. Zhou, M. Yamamoto, G. A. D. Briggs, H. Imahori, K. Porfyrakis, Probing the Dipolar Coupling in a Heterospin Endohedral Fullerene-Phthalocyanine Dyad, J. Am. Chem. Soc. 138, 1313 (2016). doi: 10.1021/jacs.5b11641

- **What was read:** abstract
- **Demonstrated (measured):** distance-dependent N@C60-CuPc dipolar coupling; tuning by spacer and concentration; CuPc aggregation
- **Used in:** route B

### `liu2011`

G. Liu, A. N. Khlobystov, A. Ardavan, G. A. D. Briggs, K. Porfyrakis, Photochemical stability of N@C60 and its pyrrolidine derivatives, Chem. Phys. Lett. 508, 187 (2011). doi: 10.1016/j.cplett.2011.04.039

- **What was read:** abstract (recorded 2026-10-12)
- **Demonstrated (measured):** a pyrrolidine adduct significantly lowers the photolytic stability of N@C60; proposed mechanism: C-C bond dissociation and inversion of the endohedral N
- **Relevance here:** C9H8O adducts untested; an exohedral adduct can lower photostability

### `pdp_c60_2025`

Photoexcited Triplet State of Fullerene-Palladium Porphyrin Dyad as a Spin Qutrit, Adv. Funct. Mater. (2025). doi: 10.1002/adfm.202426013

- **What was read:** abstract
- **Demonstrated (measured):** three-level superposition and phase interference in the photoexcited triplet of a C60-PdP dyad (temperature not verified)
- **Used in:** route B; route C

### `dreau2013`

A. Dreau, P. Spinicelli, J. R. Maze, J.-F. Roch, V. Jacques, Single-Shot Readout of Multiple Nuclear Spin Qubits in Diamond under Ambient Conditions, Phys. Rev. Lett. 110, 060502 (2013). doi: 10.1103/PhysRevLett.110.060502

- **What was read:** full_text (arXiv:1210.6195 v2)
- **Demonstrated (measured):** room-temperature single-shot readout of a 13C (A_zz 380 kHz) at 0.2 T: F = 96 +- 1.2 %, 120 ms (~20 000 repetitions); initialisation > 99 % by thresholding; 14N readout F = 83 +- 2 % at 0.528 T, limited by 14N relaxation under illumination
- **Used in:** C4

### `neumann2010`

P. Neumann et al., Single-Shot Readout of a Single Nuclear Spin, Science 329, 542 (2010). doi: 10.1126/science.1189075

- **What was read:** abstract
- **Demonstrated (measured):** single-shot QND readout of a single nuclear spin in a room-temperature solid

### `schlipf2017`

L. Schlipf et al., A molecular quantum spin network controlled by a single qubit, Sci. Adv. 3, e1701116 (2017). doi: 10.1126/sciadv.1701116

- **What was read:** full_text (PMC5553819)
- **Demonstrated (measured):** NV DEER of spin-labelled peptides on diamond; side peaks under ambient conditions (likely >= 50 spins); label-label coupling 5.2 +- 1.0 MHz
- **Relevance here:** NV detection of molecular electron spins at room temperature is demonstrated elsewhere for photostable nitroxides

### `azafullerene_nv_2025`

Interaction between shallow NV- centers and spin-active azafullerenes on hydrogenated and fluorinated diamond (001) surfaces (2025). doi: 10.1103/wphk-p6qb

- **What was read:** abstract
- **Simulated:** first principles: H-terminated diamond quenches the C59N radical spin (charge transfer, NV0); F-termination keeps NV- and the radical; consistent with observed PL quenching
- **Relevance here:** surface charge transfer is a route-A failure mode; passivation by fluorination proposed

### `triangulene2026`

Solution-synthesized stable triaza[4]triangulene triradical with a quartet ground state, Nat. Commun. (2026). doi: 10.1038/s41467-026-69048-1

- **What was read:** abstract
- **Demonstrated (measured):** an organic S = 3/2 ground state stable under ambient conditions (half-life ~9 days solid, 28 h air-saturated solution); doublet-quartet gap 3.18 kcal/mol; cw and pulsed EPR
- **Relevance here:** route C candidate class (ground-state quartet, no optical interface reported)

## Parameters taken from the literature

| parameter | value | source |
|---|---|---|
| NV- absorption cross-section at 532 nm | 3.1e-17 cm^2 | Wee et al., J. Phys. Chem. A 111, 9379 (2007) (as widely quoted; not re-read here) |
| C60 molar absorptivity at 532 nm | 940 M^-1 cm^-1 (toluene) | secondary table in arXiv:cond-mat/0604653; C60-C9H8O not measured [I] |
| NV m_S = 0 population after optical pumping at room temperature | ~0.8-0.9 | commonly quoted range (secondary); scanned 0.7-1.0 in the calculations |
| NV zero-field splitting temperature coefficient | -74.2 kHz/K near 300 K | Acosta et al., Phys. Rev. Lett. 104, 070801 (2010) |
| separable ball for two ququarts | ||rho - I/16||_2 <= 1/sqrt(240) = 0.0645 | Gurvits and Barnum, Phys. Rev. A 66, 062311 (2002) |
| fidelity-based Schmidt-number witness, two measurement bases |  | Bavaresco et al., Nat. Phys. 14, 1032 (2018) |

## Recorded absences (searched, not found)

- No publication found on how a photoexcited C60 cage triplet affects the populations or coherence of the encapsulated N spin (searched 2026-10-20). This is the key unknown for route A backaction and route B.
- No room-temperature single-molecule N@C60 (or derivative) readout exists; the only attempt (pinto2020) is negative.
- No entangling gate between two N@C60 spins has been executed (synthesis and coupling characterisation only).
- No room-temperature gate fidelity, randomized benchmarking or tomography exists for any N@C60 system.
