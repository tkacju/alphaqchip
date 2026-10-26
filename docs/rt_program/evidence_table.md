# AlphaQChip evidence database: room-temperature program

73 records, 61 usable as simulator parameters (measured/transferred/computed and verified from the full text or the 2026-10-09 library). Abstract-only and unknown records are kept to document what is missing; they never enter a simulation.

## nc60 (6 records, 5 usable)

| id | quantity | value | T (K) | B (T) | basis | method | provenance | verified | usable | reference |
|---|---|---|---|---|---|---|---|---|---|---|
| nc60.T1.crystal.300K | T1 | 120 us | 300.0 |  | ensemble | ESR | measured | library | yes | Toth et al., Phys. Rev. B 77, 214409 (2008), doi:10.1103/PhysRevB.77.214409, arXiv:0801.4783 |
| nc60.T2_hahn.cs2.300K | T2_hahn | 80 us | 300.0 |  | ensemble | Hahn echo | measured | library | yes | Morton et al., J. Chem. Phys. 124, 014508 (2006), doi:10.1063/1.2147262, arXiv:cond-mat/0510610 |
| nc60.degenerate_lines | zfs_D | 0 MHz | 300.0 |  | ensemble | ESR / ESEEM: the three Delta mS = 1 lines are degenerate (second-order hyperfine only) | measured | full_text | yes | Morton et al., J. Chem. Phys. 124, 014508 (2006); Toth et al., Phys. Rev. B 77, 214409 (2008), doi:10.1063/1.2147262 |
| nc60.coherence_ratios | T2_inner_over_T1 | 0.667 | 300.0 |  | ensemble | inversion recovery and ESEEM-resolved inner/outer coherences | measured | full_text | yes | Morton et al., J. Chem. Phys. 124, 014508 (2006), doi:10.1063/1.2147262, arXiv:cond-mat/0510610 |
| nc60.15N.hyperfine | hyperfine_A_iso | 22 MHz ± 0.5 |  |  | ensemble | ESR | measured | library | yes | Brown et al., Phys. Rev. Lett. 106, 110504 (2011), doi:10.1103/PhysRevLett.106.110504, arXiv:1011.5157 |
| nc60.single_molecule_readout | readout_fidelity |  | 295.0 |  | single | none demonstrated at room temperature | unknown | secondary | no | no source (absence of evidence recorded deliberately); NV-based detection of single N@C60 reported at 4.7 K (Pinto et al. 2020) |

## nc60_derivative (13 records, 9 usable)

| id | quantity | value | T (K) | B (T) | basis | method | provenance | verified | usable | reference |
|---|---|---|---|---|---|---|---|---|---|---|
| nc60.cocrystal.addressable | T2_hahn | 5.47 us | 250.0 |  | ensemble | pulsed EPR (sequence not verified from the full text) | measured | abstract | no | Xiong et al., J. Phys. Chem. Lett. 16, 7710 (2025), doi:10.1021/acs.jpclett.5c01611 |
| nc60.buckycatcher.zfs | zfs_D | 14.8 MHz |  |  | ensemble | continuous-wave EPR | measured | abstract | no | Yang et al., Phys. Lett. A 376, 1748 (2012), doi:10.1016/j.physleta.2012.04.014 |
| nc60.c9h8o.zfs_D | zfs_D | 17.17 MHz | 295.0 |  | ensemble | field-swept echo-detected EPR spectrum + EasySpin fit; sign D > 0 from room-temperature EN | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.zfs_E | zfs_E | 0.39 MHz | 295.0 |  | ensemble | spectral fit (as nc60.c9h8o.zfs_D) | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.14N.hyperfine | hyperfine_A_iso | 15.86 MHz | 295.0 |  | ensemble | EPR spectrum (three 14N lines) and ENDOR at 3441 and 3463 G: 6.8, 9.0, 22.8, 24.9 MHz for  | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.g | g | 2.00165 | 295.0 |  | ensemble | EPR | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.T1.rt | T1 | 174 us | 295.0 |  | ensemble | inversion recovery, biexponential fit, slow component; four single-quantum transitions | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.T2_hahn.rt | T2_hahn | 7.63 us | 295.0 |  | ensemble | Hahn echo decay, single exponential | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.T2_dd.rt | T2_dd | 38.2 us | 295.0 |  | ensemble | CPMG dynamical decoupling, T2 ~ n^0.62 with the number of refocusing pulses | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.T2_double_quantum.rt | T2_multiquantum | 3.68 us | 295.0 |  | ensemble | double-quantum coherence, envelope decay (2D FFT of phase interferograms) | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.T2_triple_quantum.rt | T2_multiquantum | 2.27 us | 295.0 |  | ensemble | spin cat state (/-3/2> + /+3/2>)/sqrt2 (Delta mS = 3), envelope decay of the phase interfe | measured | full_text | yes | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.qudit_control | coherent_control |  | 295.0 |  | ensemble | multi-frequency AWG pulses (Gaussian, 0-200 MHz IF on 9.5 GHz LO): four-level nutation, tr | measured | full_text | no | Chen, Fu, Yuan, Zhang, Wang, Zhou, ChemRxiv (2026), Room-Temperature Quantum Sensing based on Endohedral Fullerene Spin Qudits, doi:10.26434/chemrxiv.15006604/v1 |
| nc60.c9h8o.readout | readout_fidelity |  | 295.0 |  | ensemble | inductive pulsed EPR (X band, 9.6 GHz) on a spin ensemble; no single-molecule or single-sh | unknown | full_text | no | Chen et al., ChemRxiv (2026) (absence recorded deliberately), doi:10.26434/chemrxiv.15006604/v1 |

## nv_diamond (44 records, 40 usable)

| id | quantity | value | T (K) | B (T) | basis | method | provenance | verified | usable | reference |
|---|---|---|---|---|---|---|---|---|---|---|
| nv.zfs_D | zfs_D | 2.872 GHz ± 0.002 | 295.0 |  | ensemble | EPR | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), doi:10.1103/PhysRevB.79.075203 |
| nv.g | g | 2.003 ± 0.0002 | 295.0 |  | ensemble | EPR | measured | library | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), doi:10.1103/PhysRevB.79.075203 |
| nv.14N.A_par | hyperfine_A_par | -2.14 MHz ± 0.07 | 295.0 |  | ensemble | EPR fit (Table II) | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), Table II, doi:10.1103/PhysRevB.79.075203 |
| nv.14N.A_perp | hyperfine_A_perp | -2.7 MHz ± 0.07 | 295.0 |  | ensemble | EPR fit (Table II) | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), Table II, doi:10.1103/PhysRevB.79.075203 |
| nv.14N.P_par | quadrupole_P | -5.01 MHz | 295.0 |  | ensemble | EPR fit (Table II) | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), Table II, doi:10.1103/PhysRevB.79.075203 |
| nv.15N.A_par | hyperfine_A_par | 3.03 MHz ± 0.03 | 295.0 |  | ensemble | EPR fit (Table II) | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), Table II, doi:10.1103/PhysRevB.79.075203 |
| nv.15N.A_perp | hyperfine_A_perp | 3.65 MHz ± 0.03 | 295.0 |  | ensemble | EPR fit (Table II) | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), Table II, doi:10.1103/PhysRevB.79.075203 |
| nv.13Ca.A_par | hyperfine_A_par | 198.2 MHz ± 0.3 | 295.0 |  | ensemble | EPR fit (Table III) | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), Table III, doi:10.1103/PhysRevB.79.075203 |
| nv.13Ca.A_perp | hyperfine_A_perp | 120.8 MHz | 295.0 |  | ensemble | EPR fit (Table III) | measured | full_text | yes | Felton et al., Phys. Rev. B 79, 075203 (2009), Table III, doi:10.1103/PhysRevB.79.075203 |
| nv.13C_register.splitting_1 | hyperfine_splitting | 413 kHz | 295.0 | 0.62 | single | ODMR line splitting of the mS = 0 <-> -1 transition | measured | full_text | yes | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.13C_register.splitting_2 | hyperfine_splitting | 89 kHz | 295.0 | 0.62 | single | ODMR line splitting of the mS = 0 <-> -1 transition | measured | full_text | yes | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.T1.rt | T1 | 6 ms | 300.0 |  | ensemble | population relaxation | measured | library | yes | Jarmola et al., Phys. Rev. Lett. 108, 197601 (2012), doi:10.1103/PhysRevLett.108.197601 |
| nv.T2_hahn.rt.p_doped | T2_hahn | 2.4 ms | 295.0 |  | single | Hahn echo | measured | abstract | no | Herbschleb et al., Nat. Commun. 10, 3766 (2019), doi:10.1038/s41467-019-11776-8 |
| nv.T2_star.rt.p_doped | T2_star | 1.5 ms | 295.0 |  | single | Ramsey | measured | abstract | no | Herbschleb et al., Nat. Commun. 10, 3766 (2019), doi:10.1038/s41467-019-11776-8 |
| nv.T2_hahn.rt.natural | T2_hahn | 0.65 ms ± 0.05 | 293.0 |  | single | Hahn echo | measured | library | yes | Mizuochi et al., Phys. Rev. B 80, 041201(R) (2009), doi:10.1103/PhysRevB.80.041201 |
| nv.T2_star.rt.natural | T2_star | 1.72 us | 295.0 | 0.0513 | single | Ramsey (FID): Gaussian detuning distribution sigma = 0.131(5) MHz; T2* = sqrt(2)/(2 pi sig | measured | full_text | yes | Rong et al., Nat. Commun. 6, 8748 (2015), doi:10.1038/ncomms9748, arXiv:1506.08627 |
| nv.T2_dd.shallow | T2_dd | 190 us ± 10 | 295.0 |  | single | CPMG-16 | measured | library | yes | Myers et al., Phys. Rev. Lett. 113, 027602 (2014), doi:10.1103/PhysRevLett.113.027602 |
| nv.gate1q.error.rt | gate_error_1q | 4.8e-05 ± 6e-06 | 295.0 | 0.0513 | single | randomized benchmarking | measured | full_text | yes | Rong et al., Nat. Commun. 6, 8748 (2015), doi:10.1038/ncomms9748, arXiv:1506.08627 |
| nv.cnot.14N_e.fidelity | gate_fidelity_2q | 0.992 ± 0.0001 | 295.0 | 0.0513 | single | fit of up to 192 repeated CNOTs with a Hamiltonian + noise model (not RB, not tomography) | measured | full_text | yes | Rong et al., Nat. Commun. 6, 8748 (2015), doi:10.1038/ncomms9748, arXiv:1506.08627 |
| nv.cnot.14N_e.duration | gate_duration_2q | 696 ns | 295.0 | 0.0513 | single | optimised composite microwave pulse | measured | full_text | yes | Rong et al., Nat. Commun. 6, 8748 (2015), doi:10.1038/ncomms9748, arXiv:1506.08627 |
| nv.14N.pi_time | nuclear_pi_time | 50 us | 295.0 | 0.0513 | single | RF drive | measured | full_text | yes | Rong et al., Nat. Commun. 6, 8748 (2015), doi:10.1038/ncomms9748, arXiv:1506.08627 |
| nv.readout.14N.ssr | readout_fidelity | 0.958 | 295.0 | 0.62 | single | repetitive QND readout: nuclear-state-selective CNOT onto the electron + optical readout,  | measured | full_text | yes | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.readout.13C1.ssr | readout_fidelity | 0.969 | 295.0 | 0.62 | single | repetitive QND readout via the electron | measured | full_text | yes | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.readout.13C2.ssr | readout_fidelity | 0.996 | 295.0 | 0.62 | single | repetitive QND readout via the electron | measured | full_text | yes | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.readout.electron.scc | readout_noise | 2.76 x spin-projection limit ± 0.09 | 295.0 |  | single | spin-to-charge conversion | measured | library | yes | Shields et al., Phys. Rev. Lett. 114, 136402 (2015), doi:10.1103/PhysRevLett.114.136402, arXiv:1410.0370 |
| nv.init.register | init_fidelity | 0.99 | 295.0 | 0.62 | single | measurement-based initialisation + electron-to-nuclear polarisation transfer | measured | full_text | yes | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.charge.nv_minus.steady | charge_population | 0.753 | 295.0 | 0.0115 | single | single-shot charge readout | measured | library | yes | Hopper et al., Phys. Rev. Applied 13, 024016 (2020), doi:10.1103/PhysRevApplied.13.024016, arXiv:1907.08741 |
| nv.ghz.3nuclear | state_fidelity | 0.88 ± 0.01 | 295.0 | 0.62 | single | tomography of a GHZ-like nuclear state, corrected for readout fidelity (89 %) | measured | full_text | yes | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.qec.rt.phase_flip | qec_demonstration |  | 295.0 | 0.62 | single | three-qubit phase-flip code, coherent correction (no syndrome measurement, no repetition) | measured | full_text | no | Waldherr et al., Nature 506, 204 (2014), doi:10.1038/nature12919, arXiv:1309.6424 |
| nv.pair.entanglement | entanglement_fidelity | 0.67 ± 0.04 | 295.0 |  | single | dipolar evolution with refocusing; state tomography | measured | full_text | yes | Dolde et al., Nat. Phys. 9, 139 (2013), doi:10.1038/nphys2545, arXiv:1212.2804 |
| nv.pair.yield | pair_yield | 0.02 | 295.0 |  | ensemble | implantation statistics | measured | full_text | yes | Dolde et al., Nat. Phys. 9, 139 (2013), doi:10.1038/nphys2545, arXiv:1212.2804 |
| nv.pair.nuclear_storage | storage_time | 1 ms | 295.0 |  | single | entanglement swap to 15N with a nonaligned field and selective gates | measured | full_text | yes | Dolde et al., Nat. Phys. 9, 139 (2013), doi:10.1038/nphys2545, arXiv:1212.2804 |
| nv.relaxation.gamma_over_omega.rt | gamma_over_omega | 2 | 295.0 |  | ensemble | state-resolved population relaxation; Omega: /0> <-> /+-1>, gamma: /-1> <-> /+1>; T1 = 1/( | measured | full_text | yes | Cambria et al., Phys. Rev. Lett. 130, 256903 (2023), doi:10.1103/PhysRevLett.130.256903, arXiv:2209.14446 |
| nv.13C.T2star.dark.rt | T2_star | 8.2 ms ± 1.3 | 295.0 | 0.024442 | single | NMR Ramsey with repetitive single-shot readout | measured | full_text | yes | Maurer et al., Science 336, 1283 (2012), doi:10.1126/science.1220513 |
| nv.T1.rt.population_lifetime | T1 | 7.5 ms ± 0.8 | 295.0 |  | single | population lifetime | measured | full_text | yes | Maurer et al., Science 336, 1283 (2012), doi:10.1126/science.1220513 |
| nv.13C.A_par.maurer | hyperfine_A_par | 2.66 kHz ± 0.08 | 295.0 | 0.024442 | single | NMR spectrum: lines at 258.86, 261.52, 264.18 kHz for mS = +1, 0, -1 | measured | full_text | yes | Maurer et al., Science 336, 1283 (2012), doi:10.1126/science.1220513 |
| nv.13C.T2star.illuminated.rt | T2_star | 0.53 s ± 0.14 | 295.0 | 0.024442 | single | NMR Ramsey under 10 mW of 532 nm light | measured | full_text | yes | Maurer et al., Science 336, 1283 (2012), doi:10.1126/science.1220513 |
| nv.13C.memory_fidelity.1s.rt | average_fidelity | 0.87 ± 0.05 | 295.0 | 0.024442 | single | quantum process tomography after 1 s storage, 30 mW green | measured | full_text | yes | Maurer et al., Science 336, 1283 (2012), doi:10.1126/science.1220513 |
| nv.readout.13C.weak.maurer | readout_fidelity | 0.919 ± 0.025 | 295.0 | 0.024442 | single | repetitive readout: electron Ramsey CnNOTe (free precession pi/A_par) + optical readout, r | measured | full_text | yes | Maurer et al., Science 336, 1283 (2012), doi:10.1126/science.1220513 |
| nv.readout.13C.dreau | readout_fidelity | 0.96 ± 0.012 | 295.0 | 0.161 | single | repetitive readout: nuclear-state-selective 4 us MW pi + 300 ns laser pulse, about 20,000  | measured | full_text | yes | Dréau et al., Phys. Rev. Lett. 110, 060502 (2013), doi:10.1103/PhysRevLett.110.060502, arXiv:1210.6195 |
| nv.readout.13C.dreau.duration | readout_duration | 120 ms | 295.0 | 0.161 | single | photoluminescence accumulated for tau_b = 120 ms, about 20,000 repetitions of the readout  | measured | full_text | yes | Dréau et al., Phys. Rev. Lett. 110, 060502 (2013), doi:10.1103/PhysRevLett.110.060502, arXiv:1210.6195 |
| nv.readout.14N_13C.dreau | readout_fidelity | 0.83 ± 0.02 | 295.0 | 0.528 | single | repetitive readout, about 3000 repetitions (20 ms) | measured | full_text | yes | Dréau et al., Phys. Rev. Lett. 110, 060502 (2013), doi:10.1103/PhysRevLett.110.060502, arXiv:1210.6195 |
| nv.remote_entanglement.lowT | entanglement_fidelity | 0.73 ± 0.04 |  |  | single | Barrett-Kok two-round protocol on the spin-selective Ey transition; lower bound 0.69 +- 0. | measured | full_text | yes | Bernien et al., Nature 497, 86 (2013), doi:10.1038/nature12016, arXiv:1212.6136 |
| nv.remote_entanglement.rt | entanglement_fidelity |  | 295.0 |  | single | none demonstrated: the protocols use spin-selective resonant optical transitions and indis | unknown | secondary | no | no source (absence recorded deliberately); see nv.remote_entanglement.lowT |

## sic_divacancy (3 records, 0 usable)

| id | quantity | value | T (K) | B (T) | basis | method | provenance | verified | usable | reference |
|---|---|---|---|---|---|---|---|---|---|---|
| sic.divacancy.rt_control | coherent_control_temperature_range | 300 K | 300.0 |  | ensemble | optically detected coherent control (infrared initialisation, microwave control, PL readou | measured | abstract | no | Koehl et al., Nature 479, 84 (2011), doi:10.1038/nature10562 |
| sic.divacancy.ensemble_bell | entanglement_fidelity | 0.88 ± 0.07 | 295.0 |  | ensemble | optical initialisation (0.95) + deterministic Bell-state preparation; register-specific to | measured | abstract | no | Klimov et al., Sci. Adv. 1, e1501015 (2015), doi:10.1126/sciadv.1501015 |
| sic.single_shot_readout.rt | readout_fidelity |  | 295.0 |  | single | none demonstrated at room temperature | unknown | secondary | no | no source (absence of evidence recorded deliberately) |

## sic_pl6 (7 records, 7 usable)

| id | quantity | value | T (K) | B (T) | basis | method | provenance | verified | usable | reference |
|---|---|---|---|---|---|---|---|---|---|---|
| sic.pl6.T1.rt | T1 | 149.1 us ± 12.4 | 295.0 | 0.022 | single | spin population relaxation (optical readout) | measured | library | yes | Li et al., Natl. Sci. Rev. 9, nwab122 (2022), doi:10.1093/nsr/nwab122 |
| sic.pl6.T2_hahn.rt | T2_hahn | 23.2 us ± 2.5 | 295.0 | 0.033 | single | Hahn echo | measured | library | yes | Li et al., Natl. Sci. Rev. 9, nwab122 (2022), doi:10.1093/nsr/nwab122 |
| sic.pl6.T2_star.rt | T2_star | 463 ns ± 35 | 295.0 |  | single | Ramsey | measured | library | yes | Li et al., Natl. Sci. Rev. 9, nwab122 (2022), doi:10.1093/nsr/nwab122 |
| sic.pl6.zfs_D | zfs_D | 1.3514 GHz | 295.0 |  | single | zero-field ODMR, ms = 0 <-> +-1 | measured | library | yes | Li et al., Natl. Sci. Rev. 9, nwab122 (2022), doi:10.1093/nsr/nwab122 |
| sic.pl6.contrast.rt | contrast | 0.28 | 295.0 |  | single | ODMR contrast | measured | library | yes | Li et al., Natl. Sci. Rev. 9, nwab122 (2022), doi:10.1093/nsr/nwab122 |
| sic.pl6.nearsurface.T1 | T1 | 85 us | 295.0 | 0.018 | single | spin relaxation | measured | library | yes | Li et al., Nat. Mater. 24, 1913 (2025) |
| sic.pl6.nearsurface.T2_star | T2_star | 1 us | 295.0 | 0.018 | single | Ramsey | measured | library | yes | Li et al., Nat. Mater. 24, 1913 (2025) |

