RBF Model with Element Responses
================================

:mod:`aspcap.rbf` is a FERRE-free way to fit spectra. A spectral model built from an
**irregular** grid of synthetic spectra predicts the normalized flux at any labels and individual
element abundances, with analytic derivatives. The line-spread function (LSF), the wavelength sampling
and the continuum of the observed spectrum are applied at fit time, so one model serves every
instrument, fiber and visit.

The model has two parts:

* a **core** spectrum over six labels (C, N, alpha, M, logg, Teff), interpolated with radial basis
  functions (RBF) over the irregular grid nodes;
* an **element response expansion (ERE)** for individual elements (Na, Mg, Al, Si, S, K, Ca, Ti, V,
  Cr, Mn, Fe, Ni, Ce, Co and Nd in the HGE model). Each element's effect is a polynomial in its offset from the
  abundance pattern implied by the core labels, and every coefficient spectrum is itself RBF-interpolated
  over the core labels.

All element abundances are fitted together with the core labels over the whole spectrum, so no
element windows are needed and blends between elements are modelled directly. This avoids using
[M/H] or [alpha/M] as a proxy for one element, which changes the whole spectrum (see :doc:`index`).

See :doc:`hge-irregular-grid` for how the HGE model was built and validated.

The model
---------

For core labels :math:`\theta` and element offsets :math:`\Delta_X` (dex, relative to the
abundance implied by M, plus alpha for Mg, Si, S, Ca and Ti), the log flux at R = 40,000 is

.. math::

   \ln F(\theta, \Delta) = c(\theta)
   + \sum_X \Big[ R_X(\theta)\,\Delta_X + \tfrac12 Q_X(\theta)\,\Delta_X^2
   + T_X(\theta)\,\frac{\Delta_X^3 - h^2\Delta_X}{6}
   + U_X(\theta)\,\frac{\Delta_X^4 - h^2\Delta_X^2}{24} \Big]
   + \sum_{X<Y} P_{XY}(\theta)\,\Delta_X\Delta_Y .

* :math:`R_X` and :math:`Q_X` come from synthetic spectra with only element X changed by
  :math:`\pm h` (:math:`h = 0.25` dex) at a set of response nodes.
* :math:`T_X` and :math:`U_X` come from spectra at :math:`\pm 2h = \pm 0.5` dex. Their basis
  functions vanish at :math:`\pm h`, so the expansion still reproduces the :math:`\pm 0.25` spectra
  exactly while also passing through the :math:`\pm 0.5` spectra. The expansion therefore is an
  interpolating polynomial in each element, not a Taylor series about zero.
* :math:`P_{XY}` are pair (cross) terms from spectra with two elements changed at once.

The coefficient spectra vary slowly with the core labels, so they need far fewer nodes than the
core: about 4,000 response nodes against about 135,000 core nodes in the HGE model.

**Core RBF.** The core is a cubic RBF with a quadratic polynomial tail and tuned per-axis scales
(:class:`~aspcap.rbf.RBFInterpolator`). The weights are kept in double precision; single
precision measurably degrades models with tens of thousands of nodes.

**Regions.** The spectrum changes abruptly at C/O = 1, where d = [C/M] − [alpha/M] = 0.268
(C/O = 0.54·10^d). The label space is therefore split into regions that are never interpolated
across: d ≤ 0, 0 < d < 0.268 and d ≥ 0.268. Each region is divided into overlapping Teff bins that
are blended with a smooth cosine weight over ±75 K, so the model and its derivatives are continuous.

**PCA compression.** The RBF weights of every bin are projected on a PCA basis of its spectra,
:math:`W V^\top`. Because the RBF is linear in its weights, this is exact up to the PCA truncation:
evaluating the compressed model is the same as compressing the full RBF prediction. The HGE model
keeps 200 components per core bin, 60 per element and term, and 15 per pair, about 1.2 GB in all.
See :class:`~aspcap.rbf.PCABlock`.

Getting the model
-----------------

Released models are listed by :func:`~aspcap.rbf.released_models`. :func:`~aspcap.rbf.fetch_model`
downloads one from public Google Drive on first use (about 1.6 GB for ``hge-rbf-v0.1``), checks its
pinned size and SHA-256, unpacks it into ``~/.cache/aspcap/rbf-models`` and loads it; later calls work
offline. No Google account or extra package is needed. Set ``ASPCAP_RBF_MODEL`` to a model directory to
use a local copy instead.

.. code-block:: python

   from aspcap.rbf import fetch_model

   model = fetch_model("hge-rbf-v0.1")
   model.start_labels          # labels for StartLibrary (blind starts), shipped with the model

Evaluating the model
--------------------

.. code-block:: python

   from aspcap.rbf import SpectralModel

   model = SpectralModel.load("hge-rbf-v0.1")     # a model directory; or use fetch_model
   labels = [0.0, 0.3, 0.1, -0.2, 0.8, 3600.0]          # C, N, alpha, M, logg, Teff
   offsets = {"Mg": 0.2, "Al": -0.1}                       # dex, all others zero
   offs = [offsets.get(e, 0.0) for e in model.elements]
   flux = model.evaluate(labels, offs)                     # normalized flux on model.wavelength
   flux, dlab, doff = model.evaluate(labels, offs, derivative=True)

``model.wavelength`` is a vacuum log-lambda grid at R = 40,000 with step
:math:`\log_{10}\lambda = 3\times10^{-6}`, aligned so that every second pixel falls on an APOGEE
DR17 / apStar pixel. ``model.attrs`` records the frame and resolution.

LSF convolution and resampling
------------------------------

The model is never interpolated in wavelength. Instead one sparse **observation matrix** maps model
pixels to observed pixels: row *i* holds the weight of every model pixel in observed pixel *i*, so LSF
convolution and resampling are a single sparse product (about 0.25 ms per spectrum).

.. code-block:: python

   from aspcap.rbf import GaussianLSF, GaussHermiteLSF, observation_matrix, kernel_matrix

   A = observation_matrix(model.wavelength, obs_wave, GaussianLSF(resolution=22500))
   model_obs = A @ model.evaluate(labels, offs)

Because the model already has R = 40,000, its own width is removed: in quadrature for Gaussian LSFs,
and by Fourier division for others. Available LSFs:

* :class:`~aspcap.rbf.GaussianLSF` — constant resolving power or FWHM(λ);
* :class:`~aspcap.rbf.GaussHermiteLSF` — the APOGEE Gauss–Hermite LSF of one chip, from apVisit
  parameters or a Doppler ``lsf`` object (``GaussHermiteLSF.from_doppler``). It uses ASPCAP's
  evaluator, which is normalized correctly;
* :class:`~aspcap.rbf.SampledLSF` — any tabulated response;
* :func:`~aspcap.rbf.kernel_matrix` — the validated apStar matching kernels from
  :func:`aspcap.lsf.from_apstar` (see :doc:`lsf-matching`), derived for R = 40,000 with
  ``resolving_power=40000``.

A radial velocity can be applied in the matrix (``vrad`` in km/s). Rows where the LSF is undefined
are left empty and ignored by the fit.

Fitting a spectrum
------------------

:func:`~aspcap.rbf.fit_spectrum` fits the six labels, all element offsets and the continuum together
with a bounded Levenberg–Marquardt solver. The continuum is a Chebyshev polynomial per chip (6th order by
default; lower orders bias K, whose lines lie at the blue chip edge) that
multiplies the model; its coefficients are solved linearly at every step (variable projection), so the
data need not be normalized first.

Alternatively, ``continuum="running"`` divides the data and the model each by its own running mean over
``width`` Å (good pixels only, per chip). On mock stars a 25 Å window performs like the 6th-order polynomial;
50 Å and wider windows bias K, whose lines lie at the blue chip edge, and 10 Å loses some precision.

.. code-block:: python

   from aspcap.rbf import fit_spectrum, absolute_abundances

   segments = [(15152, 15806), (15860, 16430), (16476, 16952)]   # one continuum per chip
   result = fit_spectrum(model, wave, flux, error, None, start, matrix=A,
                         segments=segments, mask=good)
   print(result.labels, result.label_errors, result.reduced_chi2)
   abund = absolute_abundances(model, result)       # {"Fe": ([Fe/H], error), ...}

:class:`~aspcap.rbf.FitResult` holds the labels, element offsets, their errors and covariance, χ², the
best model and continuum, and ``at_bound`` listing any parameter left on a bound.
:func:`~aspcap.rbf.absolute_abundances` converts offsets to [X/H] = M + offset (+ alpha for the
alpha elements).

**Blind starts.** :class:`~aspcap.rbf.StartLibrary` holds model spectra at a coarse set of labels
(a few hundred grid nodes). :func:`~aspcap.rbf.fit_blind` takes the best library points, runs
labels-only fits from them, then the full fit from the best one and from the best point in each
other region, and returns the lowest χ². No prior knowledge of the star is needed.

.. code-block:: python

   from aspcap.rbf import StartLibrary, fit_blind

   library = StartLibrary(model, A, library_labels)    # reuse for every spectrum with this matrix
   result = fit_blind(model, wave, flux, error, A, library, segments=segments, mask=good)

**Spec1D input.** :func:`~aspcap.rbf.fit_spec1d` fits an :class:`aspcap.Spec1D` with any number of
orders, one continuum polynomial per order. Air wavelengths are converted to the model's vacuum frame
(Ciddor 1996, :mod:`aspcap.airvac`) instead of being rejected.

Timing
------

On a laptop CPU, one model evaluation takes about 60 ms (90 ms with derivatives) and the observation
matrix about 0.25 ms. A fit from a nearby start takes about 0.6 s and a blind fit about 4 s. The RBF
sum over nodes dominates; it has not yet been optimized.

Building a model
----------------

Elements can be added to an existing model without rebuilding it:
:meth:`SpectralModel.add_elements <aspcap.rbf.SpectralModel.add_elements>` appends a separate response
group (quadratic and, optionally, cubic/quartic terms) per region. Co and Nd were added to the HGE model
this way.

:meth:`SpectralModel.save <aspcap.rbf.SpectralModel.save>` writes ``model.json``,
``wavelength.npz`` and one ``region{i}.npz`` per region. Models are built from full-spectrum RBF
weights with :meth:`PCABlock.from_weights <aspcap.rbf.PCABlock.from_weights>`. The scripts used for
the HGE model are in ``examples/rbf/grid`` in the repository.

Reference
---------

.. automodule:: aspcap.rbf
   :no-members:

.. autoclass:: aspcap.rbf.SpectralModel
   :members: evaluate, add_elements, save, load

.. autoclass:: aspcap.rbf.PCABlock
   :members: from_weights

.. autoclass:: aspcap.rbf.RBFInterpolator

.. autofunction:: aspcap.rbf.fetch_model

.. autofunction:: aspcap.rbf.model_path

.. autofunction:: aspcap.rbf.released_models

.. autofunction:: aspcap.rbf.fit_spectrum

.. autofunction:: aspcap.rbf.fit_blind

.. autofunction:: aspcap.rbf.fit_spec1d

.. autofunction:: aspcap.rbf.absolute_abundances

.. autoclass:: aspcap.rbf.StartLibrary
   :members: best

.. autoclass:: aspcap.rbf.FitResult

.. autoclass:: aspcap.rbf.GaussianLSF

.. autoclass:: aspcap.rbf.GaussHermiteLSF

.. autoclass:: aspcap.rbf.SampledLSF

.. autofunction:: aspcap.rbf.observation_matrix

.. autofunction:: aspcap.rbf.kernel_matrix

.. autofunction:: aspcap.rbf.chebyshev_basis

.. autofunction:: aspcap.rbf.pseudo_continuum

.. autofunction:: aspcap.airvac.airtovac

.. autofunction:: aspcap.airvac.vactoair
