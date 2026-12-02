HGE Irregular Grid
==================

The HGE RBF model (:doc:`rbf-model`) is built from about 395,000 synthetic spectra at irregular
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
Element responses      ~160,000     ±0.25 dex per element at ~4,000 nodes, pairs, all-element tests
±0.5 dex responses     ~56,000      Cubic and quartic response terms
Co and Nd responses    24,000       Added to the model as a separate response group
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

Five further sets of 60 mock stars test the rest of the parameter space (S/N 100, robust scatter
about the truth):

.. list-table::
   :header-rows: 1

   * - Set
     - Teff
     - log g
     - [Fe/H]
     - [Mg/H]
     - Median worst-pixel model error
   * - Grid edges (log g −0.3 to 3, C/O ≤ 0.54, offsets to ±0.4)
     - 5 K
     - 0.016
     - 0.007
     - 0.011
     - 0.22%
   * - 2800–3150 K
     - 6 K
     - 0.016
     - 0.007
     - 0.018
     - 0.74%
   * - 0.54 < C/O < 1
     - 11 K
     - 0.020
     - 0.008
     - 0.013
     - 0.40%
   * - C/O ≥ 1
     - 15 K
     - 0.024
     - 0.014
     - 0.017
     - 0.80%
   * - All 14 offsets ±0.5 dex (quadratic terms only)
     - 9 K
     - 0.033
     - 0.016
     - 0.018
     - 0.92%

Pulls are about 1–1.3 for most elements in the first three sets and 1.5–2 for C/O ≥ 1 and the ±0.5 dex
set, where model error adds to the noise. Na, S, K and V have the largest scatter (weak lines); S is not
measurable below about 3150 K. One metal-poor, very carbon-rich star (4800 K, [M/H] −1.3) converged to a
wrong local minimum 264 K too hot; more starting points in that corner are being tested.

With the cubic and quartic terms, the ±0.5 dex set improves modestly: the median worst-pixel model error
falls from 0.92% to 0.72% and the Na scatter at S/N 100 from 0.071 to 0.043 dex, but Fe, Mg and Si pulls
stay at 1.5–2. K showed an error of about 0.025 dex even in noise-free fits. Its only lines
(15167 and 15173 Å, vacuum) lie about 15 Å from the blue end of the first chip, where a 4th-order
continuum polynomial is poorly constrained. With a 6th-order polynomial per chip, now the default, the
noise-free K scatter falls to 0.004 dex and the other elements improve slightly, with unchanged formal errors.

**Co and Nd.** Both were added later with 24,000 response spectra (±0.25 dex at every response node,
±0.5 dex at every second node). On 60 new mock stars with all 16 elements offset by up to ±0.4 dex
(3300–5160 K, C/O ≤ 0.54), the scatter at S/N 100 is 0.027 dex for Co and 0.062 dex for Nd
(0.011 and 0.024 dex at S/N 300), consistent with their predicted errors. The other elements were
unaffected (Fe 0.007, Mg 0.011 dex).

Reproducing the build
---------------------

The synthesis, design, atmosphere-interpolation, analysis and model-building scripts, and the Slurm
files used on the MSU Tempest cluster, are in ``examples/rbf/grid`` with a README giving the order of
the steps. They contain site-specific paths and are kept as a record, not as package code.
