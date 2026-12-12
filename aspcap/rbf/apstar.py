"""Fit an apStar spectrum with an RBF model, using the LSF table stored in the apStar file."""

import numpy as np

from ..lsf import from_apstar
from ..readers import read_apstar
from .fit import StartLibrary, absolute_abundances, fit_blind
from .lsf import kernel_matrix

#: apStar pixel flags treated as bad: bits 0-7 (bad pixels, saturation, persistence, ...) and 12 (SIG_SKYLINE).
APSTAR_BAD_BITS = 255 | (1 << 12)


def apstar_matrix(model, path, *, row=0, min_pixels=200):
    """Observation matrix from the model to the pixels of one apStar row, from the file's own LSF table.

    Returns ``(matrix, wave, segments, covered)``: the sparse matrix (apStar pixels x model pixels), the apStar
    vacuum wavelengths, one (lower, upper) wavelength range per chip (continuum segments), and the pixels the
    matrix covers. The model must be in vacuum wavelengths, like apStar files.
    """
    if model.attrs.get("frame", "vacuum") != "vacuum":
        raise ValueError("apStar wavelengths are in vacuum; the model is not")
    resolution = model.attrs.get("resolution")
    if resolution is None:
        raise ValueError("The model does not record its resolving power (attrs['resolution'])")
    kernels, wave = from_apstar(path, resolving_power=resolution, row=row)
    matrix = kernel_matrix(kernels, wave, model.wavelength)
    covered = np.diff(matrix.indptr) > 0
    edges = np.diff(np.r_[0, covered.astype(int), 0])
    runs = zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))
    segments = [(wave[a], wave[b - 1]) for a, b in runs if b - a > min_pixels]
    return matrix, wave, segments, covered


def start_library(model, matrix):
    """A :class:`StartLibrary` from the model's own start labels (``model.start_labels``, see ``fetch_model``).

    The model spectra at the start labels are computed once and kept on the model, so later stars only pay for
    the (fast) LSF step.
    """
    labels = getattr(model, "start_labels", None)
    if labels is None:
        raise ValueError("The model has no start library (start_library.csv); pass library= instead")
    spectra = model.__dict__.get("_start_spectra")
    if spectra is None or len(spectra) != len(labels):
        spectra = np.array([model.evaluate(p) for p in labels])
        model._start_spectra = spectra
    return StartLibrary.from_spectra(model, matrix, labels, spectra)


def fit_apstar(model, path, *, row=0, library=None, bad_bits=APSTAR_BAD_BITS, **options):
    """Blind fit of one apStar row: labels, element abundances and a continuum per chip.

    The LSF comes from the file's ``LSF TABLE`` (see :func:`aspcap.lsf.from_apstar`). No starting guess is
    needed: the best points of the start library seed :func:`fit_blind`. Extra ``options`` go to
    :func:`fit_blind` (``max_iterations`` defaults to 40).

    Returns the :class:`FitResult`, with two attributes added: ``abundances``, a dict of element ->
    ([X/H], error) from :func:`absolute_abundances`, and ``wave``, the apStar wavelengths.
    """
    matrix, wave, segments, covered = apstar_matrix(model, path, row=row)
    spectrum = read_apstar(path, row=row, bad_bits=bad_bits)
    flux, error = np.asarray(spectrum.flux, float), np.asarray(spectrum.err, float)
    if flux.shape != wave.shape or not np.allclose(spectrum.wave, wave, rtol=0, atol=2e-3):
        raise ValueError("apStar flux and LSF-table wavelengths do not match")
    good = covered & np.asarray(spectrum.valid, bool) & (flux > 0)
    if library is None:
        library = start_library(model, matrix)
    options.setdefault("max_iterations", 40)
    result = fit_blind(model, wave, flux, error, matrix, library, segments=segments, mask=good, **options)
    result.abundances = absolute_abundances(model, result)
    result.wave = wave
    return result
