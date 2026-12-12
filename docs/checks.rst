Checking your installation
==========================

Two short scripts in ``examples/rbf/`` let you confirm that aspcap and the HGE RBF model work on your machine:
one fits mock APOGEE spectra with known answers, the other fits one real APOGEE spectrum. Each prints a table and
ends with ``PASS`` or ``FAIL``. Both need the ``hge-rbf-v0.3`` model directory (about 1.6 GB) and take a few
minutes. Most of that time goes into building the start library once; each fit then takes 15–30 seconds.

Getting the model
-----------------

Download the ``hge-rbf-v0.3`` folder from the ``aspcap_data`` Google Drive folder, then either pass it with
``--model`` or set it once:

.. code-block:: bash

   export ASPCAP_RBF_MODEL=/path/to/hge-rbf-v0.3

Mock spectra
------------

.. code-block:: bash

   cd examples/rbf
   python check_mock.py --model /path/to/hge-rbf-v0.3 --plot

The script makes four mock stars that span the model:

* a red-clump giant (4750 K, log g 2.5, [M/H] 0);
* a metal-poor giant (4300 K, 1.3, −1.2, [α/M] +0.3);
* a cool metal-rich giant (3800 K, 1.0, +0.25);
* an M giant (3300 K, 0.3, 0).

Each star also gets random element offsets of up to ±0.2 dex. Each mock is the model spectrum at the true values,
convolved with the APOGEE line-spread function from the apStar file in ``examples/rbf/data/``. It is then
multiplied by a smooth continuum and given noise at S/N 100 per pixel. You can change these with ``--snr`` and
``--seed``; ``--snr 0`` gives noise-free mocks.

The mocks are written as ordinary apStar FITS files in ``mock-check/``, with the true values in the primary
header (``TRUE Teff``, ``TRUE Fe``, ...). You can fit them yourself as shown below. The script fits each one blind
and prints the true value, the fitted value, the difference, the formal error and the pull (difference / error) for
the six labels and 16 elements. A value passes when it is within 4σ of the truth, plus a small floor (20 K,
0.04 in log g, 0.03 dex otherwise). With ``--plot``, each fit is also saved as a PNG next to its mock file.

What to expect: reduced χ² near 1, pulls mostly within ±2, and no parameter at a bound. The mocks come from the
same model that fits them. This check therefore tests the installation and the fitting machinery: the LSF,
continuum, blind start and minimizer. It does not test how well the synthetic spectra match real stars.

A real APOGEE spectrum
----------------------

.. code-block:: bash

   cd examples/rbf
   python check_real.py --model /path/to/hge-rbf-v0.3 --plot m67_fit.png

The star is 2M08512618+1153520, a red-clump giant in the open cluster M67, from SDSS DR17 (S/N 790). The file
``data/apStar-dr17-2M08512618+1153520-row0-lsf.fits`` holds its combined spectrum and an ``LSF TABLE`` added to the
DR17 apStar file; the fit takes the line-spread function from that table.

The script compares the fit with a reference result for the same model, stored in
``data/m67-check-reference.json``, and passes when every label and abundance agrees within its tolerance
(15 K, 0.03 in log g, 0.03 dex for most elements). For context it also prints the DR17 ASPCAP values. Those come
from a different grid and pipeline, so they are not part of the pass/fail test. M67 has about solar metallicity,
and the expected [Fe/H] is close to 0. The plot shows the normalized spectrum, the model and the residuals for the
three chips.

Fitting your own apStar files
-----------------------------

Both checks use :func:`aspcap.rbf.fit_apstar`, which needs an apStar file with an ``LSF TABLE`` HDU (see
:doc:`lsf-matching`):

.. code-block:: python

   from aspcap.rbf import SpectralModel, fit_apstar
   import numpy as np

   model = SpectralModel.load("/path/to/hge-rbf-v0.3")
   model.start_labels = np.loadtxt("/path/to/hge-rbf-v0.3/start_library.csv", delimiter=",")
   result = fit_apstar(model, "mock-check/apStar-mock1.fits")
   print(dict(zip(model.labels, result.labels)))
   print(result.abundances["Fe"])          # ([Fe/H], error)

The model spectra for the start library are computed on the first call and kept on the model, so later stars fit
in seconds.

.. autofunction:: aspcap.rbf.fit_apstar

.. autofunction:: aspcap.rbf.apstar_matrix

.. autofunction:: aspcap.rbf.start_library
