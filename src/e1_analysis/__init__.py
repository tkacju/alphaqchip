"""E1 analysis: a protected 13C-pair memory under repeated NV readout at room temperature.

A standalone package for the partner laboratory and for independent reviewers. It imports
only numpy and scipy (a test enforces this), so it runs without any AlphaQChip code.

**Modules:**
- ``schema``: the raw-data format (``manifest.json`` + ``records.csv``) and its validation;
- ``model``: the measurement model (signals, phase cycling, photon counts);
- ``simulate``: synthetic datasets for testing the pipeline and planning;
- ``fit``: weighted decay fits with covariance;
- ``analyze``: the pre-registered pipeline, validity gates and tests T1-T3;
- ``power``: precision, pass probability and measurement time of a design;
- ``criteria``: the frozen pre-registered criteria and their SHA-256 hash.

**Command line:** ``python -m e1_analysis {simulate,analyze,power,verify-criteria} --help``.
"""

__version__ = "1.0.0"
