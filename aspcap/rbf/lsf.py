"""Line-spread functions, and LSF convolution plus resampling in one sparse matrix.

Row i of the matrix holds the weight of every model pixel in observed pixel i, so the model is never interpolated. The
model already has a finite resolution (R = 40,000 by default), which is removed from the LSF: analytically for a Gaussian,
and by Fourier division for any other shape.
"""

import numpy as np
from scipy import sparse

SIGMA_PER_FWHM = 1 / np.sqrt(8 * np.log(2))
C_KMS = 299792.458


class GaussianLSF:
    """Gaussian LSF of constant resolving power, or with FWHM(wavelength) in Angstrom."""

    gaussian = True

    def __init__(self, resolution=None, fwhm=None):
        if (resolution is None) == (fwhm is None):
            raise ValueError("Give either a resolving power or a FWHM function")
        self._resolution, self._fwhm = resolution, fwhm

    def sigma(self, wave):
        wave = np.asarray(wave, float)
        return (wave / self._resolution if self._fwhm is None else np.asarray(self._fwhm(wave), float)) * SIGMA_PER_FWHM


class SampledLSF:
    """Any LSF: response(observed wavelength, line wavelength) (arrays of equal shape), and its sigma(wavelength)."""

    gaussian = False

    def __init__(self, response, sigma):
        self.response, self.sigma = response, sigma


class DopplerLSF(SampledLSF):
    """One order of a Doppler ``GaussHermiteLsf`` (the APOGEE LSF), including its pixel integration and wings."""

    def __init__(self, lsf, order=0):
        from doppler.lsf import ghlsf, unpack_ghlsf_params      # optional dependency
        pars = lsf.pars if np.ndim(lsf.pars) == 1 else lsf.pars[:, order]

        def response(observed, line):
            center = np.asarray(lsf.wave2pix(line.ravel(), order=order), float)
            offset = np.asarray(lsf.wave2pix(observed.ravel(), order=order), float) - center
            return np.reshape(ghlsf(offset[:, None], center, pars), line.shape)

        unpacked = unpack_ghlsf_params(np.asarray(pars)) if not isinstance(pars, dict) else pars
        grid = np.asarray(lsf.wave, float).reshape(len(lsf.wave), -1)[:, order]
        pixels = np.asarray(lsf.wave2pix(grid, order=order), float)
        width = np.polynomial.Polynomial(unpacked["GHcoefs"][0])(pixels + unpacked["Xoffset"])
        width = np.abs(width * np.gradient(grid, pixels))          # core sigma in Angstrom
        use = np.argsort(grid)
        super().__init__(response, lambda wave: np.interp(wave, grid[use], width[use]))


def _sharpen(kernel, sigma_pixels, floor=1e-4):
    """Divide the rows of ``kernel`` by a Gaussian of the given sigma in Fourier space (regularized)."""
    n = kernel.shape[1]
    freq = np.fft.rfftfreq(n)
    gauss = np.exp(-2 * (np.pi * freq * np.asarray(sigma_pixels)[:, None]) ** 2)
    return np.fft.irfft(np.fft.rfft(kernel, axis=1) * gauss / (gauss ** 2 + floor ** 2), n, axis=1)


def observation_matrix(model_wave, obs_wave, lsf, model_resolution=40000.0, half_width=None, vrad=0.0):
    """Sparse (n_obs, n_model) matrix. ``model_wave`` must be uniform in log wavelength.

    ``vrad`` (km/s) is positive for lines shifted to longer wavelengths. The LSF is taken at the observed wavelength.
    ``half_width`` is the kernel reach in sigma: 6 for a Gaussian, 18 otherwise because real LSFs have broad wings.
    """
    model_wave, obs_wave = np.asarray(model_wave, float), np.asarray(obs_wave, float)
    lnw = np.log(model_wave)
    step = (lnw[-1] - lnw[0]) / (len(lnw) - 1)
    if not np.allclose(np.diff(lnw), step, rtol=1e-3):
        raise ValueError("The model wavelengths must be uniform in log wavelength")
    shift = 1 + vrad / C_KMS
    good = np.isfinite(obs_wave) & (obs_wave > 0)
    safe = np.where(good, obs_wave, model_wave[0])
    sigma = lsf.sigma(safe) / safe / step                         # in model pixels
    intrinsic = SIGMA_PER_FWHM / model_resolution / step
    if np.any(sigma[good] < intrinsic * (1 - 1e-6)):
        raise ValueError("The LSF is narrower than the model resolution")
    center = (np.log(safe / shift) - lnw[0]) / step
    half_width = (6.0 if lsf.gaussian else 18.0) if half_width is None else half_width
    half = int(np.ceil(half_width * np.nanmax(sigma[good]))) + 2
    j = np.rint(center).astype(int)[:, None] + np.arange(-half, half + 1)
    delta = j - center[:, None]
    if lsf.gaussian:
        eff = np.sqrt(np.maximum(sigma ** 2 - intrinsic ** 2, 0))
        tiny = eff < 0.45                 # too narrow to sample: linear interpolation
        kernel = np.where(tiny[:, None], np.maximum(1 - np.abs(delta), 0),
                          np.exp(-0.5 * (delta / np.where(tiny, 1, eff)[:, None]) ** 2))
    else:
        line = np.exp(lnw[0] + j * step) * shift
        kernel = lsf.response(np.broadcast_to(safe[:, None], line.shape), line)
        kernel = _sharpen(kernel, np.full(len(safe), intrinsic))
    inside = good & (j[:, 0] >= 0) & (j[:, -1] < len(model_wave))
    total = kernel.sum(1)
    inside &= np.isfinite(total) & (total > 0)                    # the LSF is undefined in chip gaps
    kernel = kernel[inside] / total[inside, None]
    rows = np.repeat(np.flatnonzero(inside), j.shape[1])
    return sparse.csr_matrix((kernel.ravel(), (rows, j[inside].ravel())), shape=(len(obs_wave), len(model_wave)))


def kernel_matrix(kernels, wavelength, model_wave):
    """Observation matrix from :class:`aspcap.lsf.MatchingKernels`, the validated apStar residual kernels.

    ``wavelength`` is the array returned with the kernels. Its pixels must coincide with pixels of ``model_wave``, which
    may be finer by an integer factor. Rows that failed the kernel validation, or that the model does not cover, are
    empty, and the fit ignores them. The kernels must have been derived for the resolution of the model.
    """
    lnw = np.log(np.asarray(model_wave, float))
    step = (lnw[-1] - lnw[0]) / (len(lnw) - 1)
    position = (np.log(np.asarray(wavelength, float)) - lnw[0]) / step
    center = np.rint(position).astype(int)
    stride = int(np.rint(np.median(np.diff(position))))
    if np.abs(position - center).max() > 0.01 or np.any(np.diff(center) != stride):
        raise ValueError("The kernel wavelengths do not coincide with model pixels")
    weights = np.asarray(kernels.weights, float)
    half = weights.shape[1] // 2
    j = center[:, None] + stride * np.arange(-half, half + 1)
    use = np.asarray(kernels.valid, bool) & (j[:, 0] >= 0) & (j[:, -1] < len(lnw))
    rows = np.repeat(np.flatnonzero(use), weights.shape[1])
    return sparse.csr_matrix((weights[use].ravel(), (rows, j[use].ravel())), shape=(len(center), len(lnw)))
