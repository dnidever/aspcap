HGE Irregular Grid
==================

The HGE RBF model (:doc:`rbf-model`) is built from about 370,000 synthetic spectra at irregular
nodes covering the HGE cool-giant range. It is a development model: the numbers below are its current
validation status, and the model will be rebuilt when new atmospheres are adopted.

Synthesis
---------

* synspec with the DR17 line lists and DR17 microturbulence relation, 15120–16980 Å, saved at
  **R = 40,000** on a **vacuum** log-lambda grid (:math:`\log_{10}\lambda = 4.180476 + 3\times10^{-6}k`),
  so the LSF of any spectrum can be applied later. Every second pixel coincides with an APOGEE DR17
  pixel. Each spectrum stores the normalized flux and the continuum.
* Atmospheres: the APOGEE DR17 MARCS_v3_2016 grid, interpolated to every node. Holes are filled by
  interpolation done separately on each side of C/O = 1, using directions that keep C/O fixed first;
  [C/M] < −1 uses the [C/M] = −1 atmosphere. Element offsets change only the abundances given to synspec,
  not the atmosphere.
* Labels: C, N, alpha, M ([C/M], [N/M], [alpha/M], [M/H]), logg and Teff, over
  Teff 2800–5500 K, logg −0.5 to 3, [M/H] −2.5 to 1, [alpha/M] −0.75 to 1, [C/M] −1.5 to 1,
  [N/M] −0.5 to 2, restricted to the HGE giant Teff–logg footprint.

Node design
-----------

=====================  ===========  ==================================================================
Set                    Spectra      Purpose
=====================  ===========  ==================================================================
Core, C/O ≤ 0.54       ~42,000      Scrambled Sobol nodes over the full footprint
Core, C/O > 0.54       ~17,000      Sobol nodes on the carbon-rich side
Adaptive core          ~75,000      Placed where leave-out RBF error was largest
Cool extension         ~21,000      2800–3050 K, logg −0.5 to 1
Element responses      ~160,000     ±0.25 dex per element at ~3,000 nodes, pairs, all-element tests
±0.5 dex responses     ~56,000      Cubic and quartic response terms
=====================  ===========  ==================================================================

Most nodes are at C/O ≤ 0.54, where most HGE stars lie. Each region of the model is trained only on
nodes from its own side of C/O = 1, with small margins.

Accuracy of the model
---------------------

Errors of the emulator against held-out synspec spectra (worst pixel per spectrum, smoothed to
R = 22,500):

.. list-table::
   :header-rows: 1

   * - Region
     - Median worst pixel
     - 90th percentile
   * - Core, C/O ≤ 0.54
     - 0.085%
     - 0.32%
   * - Core, 0.54 < C/O < 1
     - 0.35%
     - 1.7%
   * - Core, C/O ≥ 1
     - 0.5–1.0%
     - 2–4%
   * - Core, 2800–3050 K, C/O ≤ 0.54
     - 0.34%
     - 1.9%
   * - Core + all 14 elements offset at once
     - 0.54%
     - 1.4%

The coolest carbon-rich stars (below 3500 K at C/O > 0.54) and nodes whose atmospheres come mostly
from filled holes have the largest errors.

Mock-star tests
---------------

New synspec stars **not** on the grid, each with its own random abundances, were turned into mock
apStar spectra with the measured APOGEE LSF and fitted blind with :func:`~aspcap.rbf.fit_blind`.
For 60 stars at 3150–5070 K and C/O ≤ 0.54 with element offsets up to ±0.4 dex:

* at S/N 100 per pixel the label and abundance pulls are about 1 and the [Fe/H] scatter (0.007 dex)
  equals its formal error; no parameter ends on a bound;
* at S/N 300 the pulls rise to 1.2–3, so model error starts to matter.

With every element offset by ±0.5 dex and only quadratic response terms, the worst-pixel model error
rises to about 0.9% and the [Fe/H] scatter to 0.013 dex; the cubic and quartic terms are meant to remove
most of this. Tests at C/O 0.54–1, C/O ≥ 1, 2800–3150 K and the grid edges are in progress.

Reproducing the build
---------------------

The synthesis, design, atmosphere-interpolation, analysis and model-building scripts, and the Slurm
files used on the MSU Tempest cluster, are in ``examples/rbf/grid`` with a README giving the order of
the steps. They contain site-specific paths and are kept as a record, not as package code.
