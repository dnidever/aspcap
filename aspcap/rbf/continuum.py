"""Continuum terms for the full-spectrum fit.

The fit multiplies the model by Chebyshev polynomials per chip, whose coefficients are eliminated analytically. Use
:mod:`aspcap.continuum` to normalize a spectrum beforehand. ``pseudo_continuum`` is a light version of its percentile
estimator for code that must normalize data and model identically."""

import numpy as np


def chebyshev_basis(wave, segments, order=4):
    """Design matrix (n_pix, n_segments * (order + 1)); columns outside their own segment are zero."""
    wave = np.asarray(wave, float)
    columns = []
    for lo, hi in segments:
        inside = (wave >= lo) & (wave <= hi)
        x = np.where(inside, 2 * (wave - lo) / (hi - lo) - 1, 0.0)
        columns += [np.where(inside, np.polynomial.chebyshev.Chebyshev.basis(k)(x), 0.0) for k in range(order + 1)]
    return np.array(columns).T


def pseudo_continuum(wave, flux, error, segments, order=4, percentile=90.0, nbins=20, iterations=5):
    """Polynomial through high percentiles of flux in bins, with outlier rejection.

    Apply the SAME function to the data and to the model (after LSF convolution and resampling) so that any
    difference in continuum placement cancels. Returns the continuum.
    """
    wave, flux = np.asarray(wave, float), np.asarray(flux, float)
    cont = np.ones(len(wave))
    for lo, hi in segments:
        inside = (wave >= lo) & (wave <= hi)
        good = inside & np.isfinite(flux) & (flux > 0) & (np.ones(len(wave), bool) if error is None else np.isfinite(error) & (error > 0))
        if good.sum() < 4 * nbins:
            continue
        edges = np.linspace(lo, hi, nbins + 1)
        xc, yc = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            s = good & (wave >= a) & (wave < b)
            if s.sum() >= 5:
                xc.append(wave[s].mean())
                yc.append(np.percentile(flux[s], percentile))
        x, y = np.array(xc), np.array(yc)
        u = lambda v: 2 * (v - lo) / (hi - lo) - 1
        keep = np.ones(len(x), bool)
        for _ in range(iterations):
            c = np.polynomial.chebyshev.chebfit(u(x[keep]), y[keep], min(order, keep.sum() - 1))
            res = y - np.polynomial.chebyshev.chebval(u(x), c)
            mad = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep])))
            new = np.abs(res) < 4 * max(mad, 1e-9)
            if new.sum() == keep.sum():
                break
            keep = new
        cont[inside] = np.polynomial.chebyshev.chebval(u(wave[inside]), c)
    return cont
