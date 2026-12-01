Matching a Gaussian grid to an apStar LSF
=========================================

A synthetic library can be convolved once with a narrower Gaussian, sampled on
the apStar log-wavelength grid, and then given an additional spectrum-specific
kernel during fitting. This module derives that additional kernel from the
row-matched ``LSF TABLE`` produced by the APOGEE DRP. It preserves wavelength
sampling and treats each chip separately.

The source Gaussian must describe the grid's actual preconvolution. Existing
DR17 grids convolved with a representative APOGEE LSF cannot be treated as
Gaussian grids merely by assigning them a resolving power. Building the proposed
Gaussian library requires suitable higher-resolution synthetic spectra.

Usage
-----

.. code-block:: python

    from aspcap.lsf import from_apstar

    kernels, wavelength = from_apstar(
        "apStar-example.fits", row=0, resolving_power=40000,
    )
    kernels.save("matching-kernels.npz")
    kernels.plot("matching-kernels.pdf")

    # model_flux must already have the declared Gaussian broadening and use
    # precisely this wavelength array, with the same length and zero point.
    matched_flux = kernels.apply(model_flux)
    fitting_mask = kernels.valid  # combine with the observation's own mask

``row`` selects the actual flux row being fitted, including an individual visit
row if appropriate. Old apStar files without the new LSF table need that table
derived first. No average LSF is silently substituted. The returned wavelength
array follows the apStar FITS header; sharing its pixel spacing alone is not
sufficient to establish that another library uses the same grid.

Alternatively give ``sigma_pixels`` instead of ``resolving_power``. The Gaussian
is continuous and point sampled after preconvolution, with no extra output-pixel
integration. The target LSF already contains native pixel integration and visit
resampling. Do not integrate either response a second time.

The runnable example ``examples/derive_grid_kernel.py`` writes the kernel
archive, exact wavelength array and valid-row mask; ``--plot`` adds a diagnostic
PDF. Plotting requires the optional matplotlib dependency (the ``plotting``
extra); solving and exporting kernels do not. Its required
``--resolving-power`` specifies known input broadening; it does not infer the
library resolution or rebuild the library.

How it works
------------

At each output wavelength the code solves for weights on neighboring grid
samples. It evaluates both Gaussian source responses and target apStar responses
for narrow lines at several fractional pixel positions. Target polynomial
coefficients are evaluated at each source position, retaining wavelength
variation and asymmetry. The fitted weights sum to one to preserve constant
flux. Independent fractional phases test sampling loss. This is a regularized
real-space operator fit rather than unconstrained Fourier deconvolution.

Kernels are solved at wavelength anchors (64-pixel spacing by default),
interpolated between anchors within each chip and checked at intermediate
wavelengths (at most 16-pixel spacing plus midpoints). Failing intervals are
excluded. Wavelength validation is sampled, not exhaustive. Full profile support
is required, so chip gaps and conservative edge margins are also excluded.

Small signed weights are allowed to represent the non-Gaussian/resampling
response. ``nonnegative=True`` instead constrains all weights to be nonnegative.
The defaults reject matches exceeding 1% profile error, 1.02 maximum frequency
gain or 0.25 total negative weight. These are provisional engineering limits,
not calibrated abundance-error thresholds. Signed weights do not by themselves
imply amplification; the frequency-gain check tests for that separately.

Rejected rows contain identity placeholders in saved arrays and must be masked.
``apply`` returns NaN there. No-data rows are never declared matched. Stored
``target_status`` and ``target_max_error`` retain the apStar model's own quality
information; the incremental kernel test does not include that model error or
the native calibration uncertainty.

FERRE
-----

.. code-block:: python

    options = kernels.write_ferre("object.lsf", allow_invalid=True)
    # LSF=12, NLSF=25 by default, LSFFILE="object.lsf"
    # Exclude every pixel where kernels.valid is False from the fit.

The file is one object's wavelength-dependent sampled kernel, in the Fortran
array ordering consumed by FERRE. Its wavelength count and ordering must exactly
match the synthetic library. Concatenated-chip libraries need corresponding
indexing; do not use a full-apStar kernel file unchanged for a shorter library.
For multiple objects, supply one record per object in the same order as the
spectra. The returned weights follow FERRE's input-offset convention and must
not be reversed. ``write_ferre`` refuses unmatched rows unless explicitly allowed;
allowing export does not remove the requirement to mask those rows.

The implementation was checked against FERRE's unchanged ``convol.f90``.
A Fortran update is not required for this sampled-kernel path. Pipeline-level
installation of the file and mask remains the caller's responsibility.

Initial sampling study
----------------------

On the supplied calibration and visit geometry, Gaussian preconvolution near
R=35,000--40,000 was compatible with the existing apStar step of 6e-6 in
log10 wavelength. R=40,000 corresponds to sigma=0.76845 pixels (FWHM=1.81).
For fiber 22, the worst error against 105 native/resampled reference profiles
was 0.863% of the profile peak. Incremental matching errors relative to the
stored apStar model were smaller. Five further native fiber models passed the
R=35,000--45,000 tests using the same visit geometry; these are not independent
observations of those fibers.

A too-broad source can require sharpening. A too-narrow Gaussian can lose
information when sampled: R=60,000 failed the initial off-pixel tests despite
having higher intrinsic resolution. Retain the fractional-phase tests when
choosing sampling and preconvolution. The current results are preliminary;
more calibration exposures, actual fiber wavelength solutions, telescopes and
coadds must be tested before fixing the production library resolution. No new
Gaussian-convolved spectral library has been generated by these routines.
