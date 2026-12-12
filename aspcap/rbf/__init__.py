"""Radial-basis-function spectral model with element responses, and full-spectrum abundance fits.

The model is built on an irregular set of synthetic spectra at high resolution. It predicts the normalized
flux for any labels and element offsets, with analytic derivatives. The line-spread function, the wavelength
sampling and the continuum of the observed spectrum are applied on the fly.
"""

from .apstar import APSTAR_BAD_BITS, apstar_matrix, fit_apstar, start_library
from .checks import CheckResult, check_mock, check_real
from .continuum import chebyshev_basis, pseudo_continuum
from .fit import FitResult, StartLibrary, absolute_abundances, fit_blind, fit_spec1d, fit_spectrum
from .lsf import GaussHermiteLSF, GaussianLSF, SampledLSF, kernel_matrix, observation_matrix
from .model import PCABlock, RBFInterpolator, SpectralModel
from .release import fetch_model, model_path, released_models

__all__ = ["CheckResult", "check_mock", "check_real", "APSTAR_BAD_BITS", "apstar_matrix", "fit_apstar", "start_library", "FitResult", "GaussHermiteLSF", "GaussianLSF", "absolute_abundances", "fit_spec1d", "kernel_matrix", "PCABlock", "RBFInterpolator", "SampledLSF", "SpectralModel", "StartLibrary", "fit_blind",
           "chebyshev_basis", "fit_spectrum", "observation_matrix", "pseudo_continuum", "released_models", "fetch_model",
           "model_path"]
