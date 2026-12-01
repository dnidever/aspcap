"""Radial-basis-function spectral model with element responses, and full-spectrum abundance fits.

The model is built on an irregular set of synthetic spectra at high resolution. It predicts the normalized
flux for any labels and element offsets, with analytic derivatives. The line-spread function, the wavelength
sampling and the continuum of the observed spectrum are applied on the fly.
"""

from .continuum import chebyshev_basis, pseudo_continuum
from .fit import FitResult, fit_spectrum
from .lsf import GaussianLSF, SampledLSF, observation_matrix
from .model import RBFInterpolator, SpectralModel

__all__ = ["FitResult", "GaussianLSF", "RBFInterpolator", "SampledLSF", "SpectralModel",
           "chebyshev_basis", "fit_spectrum", "observation_matrix", "pseudo_continuum"]
