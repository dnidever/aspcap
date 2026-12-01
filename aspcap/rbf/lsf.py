"""Line-spread functions and the one-step LSF convolution + resampling onto observed pixels.

``observation_matrix`` builds a sparse matrix that maps the high-resolution model grid directly to the observed
pixels: each row is the LSF of that pixel, already sampled on the model grid and normalized. The LSF must be
narrower than 40,000 only by the model's own resolution, so a model at R = 40,000 is convolved with the
difference kernel (in quadrature for Gaussians). Interpolating the LSF kernel rather than the spectrum keeps the
result exact for smooth kernels, even when the observed grid is not aligned with the model grid.
"""

import numpy as np
from scipy import sparse

SIGMA_PER_FWHM = 1 / 2.354820045


class GaussianLSF:
    """Gaussian LSF with resolving power R, or with FWHM(wavelength) in Angstrom given as a callable."""

    def __init__(self, resolution=None, fwhm=None):
        if (resolution is None) == (fwhm is None):
            raise ValueError("Give either a resolving power or a FWHM function")
        self._r, self._fwhm = resolution, fwhm

    def sigma(self, wave):
        return np.asarray(wave) / self._r * SIGMA_PER_FWHM if self._fwhm is None else np.asarray(self._fwhm(wave)) * SIGMA_PER_FWHM

    def kernel(self, offset, wave):
        s = self.sigma(wave)
        return np.exp(-0.5 * (offset / s) ** 2) / s


class SampledLSF:
    """LSF from any function kernel(offset_angstrom, wavelength) with a given half-width, for example Doppler's Gauss-Hermite LSF."""

    def __init__(self, function, sigma, half_width):
        self.kernel, self.sigma, self.half_width = function, sigma, half_width


def observation_matrix(model_wave, obs_wave, lsf, model_resolution=40000.0, half_width=5.0, vrad=0.0):
    """Sparse matrix (n_obs, n_model): LSF convolution + resampling in one step.

    vrad is in km/s; a positive velocity shifts model lines to longer observed wavelengths. Gaussian LSFs narrower
    than the model's own resolution are rejected.
    """
    model_wave, obs_wave = np.asarray(model_wave, float), np.asarray(obs_wave, float)
    rest = obs_wave / (1 + vrad / 299792.458)
    sigma = lsf.sigma(obs_wave) / (1 + vrad / 299792.458)
    intrinsic = rest / model_resolution * SIGMA_PER_FWHM
    if np.any(sigma < intrinsic * (1 - 1e-9)):
        raise ValueError("The LSF is narrower than the model resolution")
    eff = np.sqrt(np.maximum(sigma ** 2 - intrinsic ** 2, 0)) if isinstance(lsf, GaussianLSF) else sigma
    if isinstance(lsf, GaussianLSF):
        reach = half_width * np.maximum(eff, 1e-6)
    else:
        reach = np.full(len(obs_wave), lsf.half_width)
    spacing = np.gradient(model_wave)
    lo = np.searchsorted(model_wave, rest - reach - spacing[0])
    hi = np.searchsorted(model_wave, rest + reach + spacing[0])
    rows, cols, vals = [], [], []
    for i in range(len(obs_wave)):
        j = np.arange(max(lo[i], 0), min(hi[i], len(model_wave)))
        offset = model_wave[j] - rest[i]
        if isinstance(lsf, GaussianLSF):
            if eff[i] < 0.1 * spacing[j].mean():       # LSF equals the model resolution: pick the nearest pixel
                v = (np.abs(offset) == np.abs(offset).min()).astype(float)
            else:
                v = np.exp(-0.5 * (offset / eff[i]) ** 2)
        else:
            v = lsf.kernel(offset, rest[i])
        v = v * spacing[j]
        total = v.sum()
        if total > 0:
            rows.extend([i] * len(j))
            cols.extend(j)
            vals.extend(v / total)
    return sparse.csr_matrix((vals, (rows, cols)), shape=(len(obs_wave), len(model_wave)))
