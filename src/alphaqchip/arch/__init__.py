"""Architecture discovery beyond R4 (architecture breakthrough program, 2026-10-12).

Modules:
- :mod:`noise`: dephasing mechanisms of the S = 3/2 molecule, inferred from the measured
  coherence-order and CPMG scaling;
- :mod:`clock`: clock transitions of the N@C60-C9H8O Hamiltonian;
- :mod:`adduct`: a model C60-C9H8O solid for nuclear-bath CCE;
- :mod:`dipolar`: lattices, orientations and the full dipolar couplings of molecular spins;
- :mod:`addressing`: spectral classes and the analytic gate and round error model of 2D
  arrays;
- :mod:`grape`: optimal control with amplitude and bandwidth limits, and controllability;
- :mod:`decoupling`: Hamiltonian engineering (decoupling with selective recoupling);
- :mod:`hybrid`: molecule-NV/SiC interfaces (coupling, readout statistics, temperature);
- :mod:`search`: the staged multi-objective architecture search.

Every parameter is taken from the evidence database or declared as a what-if or requirement.
"""
