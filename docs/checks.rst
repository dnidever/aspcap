Checking your installation
==========================

aspcap comes with two quick checks that confirm the HGE RBF model and its fitting work on your machine:

* the **mock check** fits mock APOGEE spectra whose true labels and abundances are known;
* the **real check** fits one real APOGEE spectrum and compares the fit with a stored reference result.

Each check prints a table and ends with ``PASS`` or ``FAIL``. Both can be run from the command line or from
Python, and both need the ``hge-rbf-v0.3`` model. The data they use is installed with aspcap, so no copy of the
source repository is needed. Each takes a few minutes. Most of that time goes into building the start library
once; each fit then takes 15–30 seconds.

Getting the model
-----------------

Download the ``hge-rbf-v0.3`` folder (about 1.6 GB) from the ``aspcap_data`` Google Drive folder. Give its
location in one of these ways:

* set it once for your shell: ``export ASPCAP_RBF_MODEL=/path/to/hge-rbf-v0.3``
* on the command line: ``--model /path/to/hge-rbf-v0.3``
* in Python: as the first argument, ``check_mock("/path/to/hge-rbf-v0.3")``

From the command line
---------------------

.. code-block:: bash

   aspcap check mock --model /path/to/hge-rbf-v0.3 --plot
   aspcap check real --model /path/to/hge-rbf-v0.3 --plot m67_fit.png

The command exits with status 0 when the check passes and 1 when it fails, so it can also be used in scripts.
Options for ``aspcap check mock``:

``--snr``
   S/N per pixel of the mock spectra (default 100; 0 gives noise-free mocks).
``--seed``
   Random seed for the element offsets, continuum and noise (default 1).
``--outdir``
   Directory for the mock apStar files (default ``mock-check``).
``--plot``
   Save a PNG of each fit next to its mock file.

``aspcap check real`` takes ``--plot FILE`` to save a plot of the fit. Plots need matplotlib
(``pip install "aspcap[plotting]"``). The same checks are also available as ``examples/rbf/check_mock.py`` and
``examples/rbf/check_real.py`` in the repository.

From Python
-----------

.. code-block:: python

   from aspcap.rbf import check_mock, check_real

   mock = check_mock("/path/to/hge-rbf-v0.3", plot=True)
   real = check_real("/path/to/hge-rbf-v0.3", plot="m67_fit.png")
   print(mock.passed, real.passed)

Each call prints the same table as the command line (pass ``verbose=False`` to turn it off) and returns a
:class:`~aspcap.rbf.CheckResult`:

* ``passed``: True when the check passes.
* ``rows``: one dict per star and quantity, with the fitted ``value`` and ``error``, the ``expected`` value
  (truth or reference), the ``difference``, the ``limit`` and ``ok``.
* ``fits``: the :class:`~aspcap.rbf.FitResult` of each star.
* ``files``: the apStar file fitted for each star.

``failures()`` lists the rows outside their limit. The rows convert directly to a table, for example
``pandas.DataFrame(mock.rows)``.

To check several models or runs, load the model once and pass it in. It then keeps the start library's model
spectra between calls:

.. code-block:: python

   from aspcap.rbf.checks import load_check_model

   model = load_check_model("/path/to/hge-rbf-v0.3")
   for snr in (50, 100, 300):
       result = check_mock(model, snr=snr, outdir=f"mock-snr{snr}", verbose=False)
       print(snr, result.passed, len(result.failures()))

What the mock check does
------------------------

It makes four mock stars that span the model:

* a red-clump giant (4750 K, log g 2.5, [M/H] 0);
* a metal-poor giant (4300 K, 1.3, −1.2, [α/M] +0.3);
* a cool metal-rich giant (3800 K, 1.0, +0.25);
* an M giant (3300 K, 0.3, 0).

Each star also gets random element offsets of up to ±0.2 dex. Each mock is the model spectrum at the true values,
convolved with the APOGEE line-spread function of the M67 star below and multiplied by a smooth continuum. Noise
is then added at the chosen S/N.

The mocks are written as ordinary apStar FITS files, with the true values in the primary header (``TRUE Teff``,
``TRUE Fe``, ...), so you can fit them yourself (see below). Each is then fitted blind, with no starting guess.
The table lists, for the six labels and 16 elements, the true value, the fitted value, the difference, the formal
error and the pull (difference / error). A value passes when it is within 4σ of the truth plus a small floor:
20 K in Teff, 0.04 in log g and 0.03 dex otherwise.

What to expect: reduced χ² near 1, pulls mostly within ±2, and no parameter at a bound. The mocks come from the
same model that fits them. This check therefore tests the installation and the fitting machinery: the LSF,
continuum, blind start and minimizer. It does not test how well the synthetic spectra match real stars.

What the real check does
------------------------

The star is 2M08512618+1153520, a red-clump giant in the open cluster M67, from SDSS DR17 (S/N 790). aspcap
includes its combined spectrum together with an ``LSF TABLE`` added to the DR17 apStar file; the fit takes the
line-spread function from that table.

The fit is compared with a reference result for the same model and passes when every label and abundance agrees
within its tolerance: 15 K in Teff, 0.03 in log g, 0.03 dex for most elements, and 5% in reduced χ². For context the
table also lists the DR17 ASPCAP values. Those come from a different grid and pipeline, so they are not part of the
pass/fail test. M67 has about solar metallicity, so [Fe/H] should come out close to 0; v0.3 gives +0.00. The
reduced χ² is about 79, because at S/N 790 the remaining differences between model and data, about 1% in places,
are much larger than the noise. The plot shows the normalized spectrum, the model and the residuals for the three
chips.

Fitting your own apStar files
-----------------------------

Both checks use :func:`aspcap.rbf.fit_apstar`, which fits any apStar file that has an ``LSF TABLE`` HDU (see
:doc:`lsf-matching`):

.. code-block:: python

   from aspcap.rbf import fit_apstar
   from aspcap.rbf.checks import load_check_model

   model = load_check_model("/path/to/hge-rbf-v0.3")    # also loads the start library labels
   result = fit_apstar(model, "mock-check/apStar-mock1.fits")
   print(dict(zip(model.labels, result.labels)))
   print(result.abundances["Fe"])                        # ([Fe/H], error)

The model spectra for the start library are computed on the first call and kept on the model, so later stars fit
in seconds.

Reference
---------

.. autofunction:: aspcap.rbf.check_mock

.. autofunction:: aspcap.rbf.check_real

.. autoclass:: aspcap.rbf.CheckResult
   :members: failures

.. autofunction:: aspcap.rbf.checks.load_check_model

.. autofunction:: aspcap.rbf.fit_apstar

.. autofunction:: aspcap.rbf.apstar_matrix

.. autofunction:: aspcap.rbf.start_library
