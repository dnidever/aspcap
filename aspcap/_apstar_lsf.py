"""Evaluate row-matched apStar LSF coefficients without importing APOGEE DRP.

The packed coefficient layout is the APOGEE/Doppler format. This reader supports
Gaussian wings and arbitrary stored Hermite/polynomial orders; native fitting
and visit resampling remain the responsibility of apogee_drp.
"""

import math
import numpy as np
from scipy.special import ndtr, eval_hermitenorm
from ._lsf_parameters import unpack_parameters


def integrated_basis(offset, sigma, order, binsize=1.0):
    """Unit-area, pixel-integrated probabilists' Hermite basis, H0 through Horder.

    Integration is over one *output* pixel. This function describes the fitted
    output profile; it is never applied as a second integration to the reference
    native profiles that have already been sampled by the visit resampler.
    """
    offset, sigma = np.broadcast_arrays(offset, sigma)
    lo = (offset - 0.5 * binsize) / sigma
    hi = (offset + 0.5 * binsize) / sigma
    phi_lo = np.exp(-0.5 * lo**2) / np.sqrt(2 * np.pi)
    phi_hi = np.exp(-0.5 * hi**2) / np.sqrt(2 * np.pi)
    basis = [ndtr(hi) - ndtr(lo)]
    for m in range(1, order + 1):
        basis.append(
            (
                phi_lo * eval_hermitenorm(m - 1, lo)
                - phi_hi * eval_hermitenorm(m - 1, hi)
            )
            / np.sqrt(math.factorial(m))
        )
    return np.stack(basis, axis=-1)


def evaluate_apogee_gh(offsets, centers, parameters):
    """Evaluate packed APOGEE GH-plus-Gaussian-wing parameters as in IDL.

    Uses the APOGEE parameter layout and applies the unit-area Hermite
    normalization exactly once and retains every requested polynomial term.
    This avoids two translation defects in existing Doppler ghlsf/gausshermitebin.
    Only the Gaussian wing type used by the supplied APOGEE visits is supported;
    other wing types raise NotImplementedError. Negative GH values are retained.
    """

    p = unpack_parameters(np.asarray(parameters))
    if p["Wproftype"] != 1 or p["nWpar"] != 2:
        raise NotImplementedError("Only the APOGEE Gaussian wing model is supported")
    if p["binsize"] <= 0:
        raise ValueError("A positive native pixel integration width is required")
    centers = np.atleast_1d(centers).astype(float)
    offsets = np.broadcast_to(offsets, (len(centers), np.shape(offsets)[-1]))
    coordinate = centers + p["Xoffset"]
    gh = np.array(
        [np.polynomial.polynomial.polyval(coordinate, row) for row in p["GHcoefs"]]
    )
    wings = np.array(
        [np.polynomial.polynomial.polyval(coordinate, row) for row in p["Wcoefs"]]
    )
    if np.any(gh[0] <= 0) or np.any(wings[1] <= 0):
        raise ValueError("Nonpositive native core or wing width")
    basis = integrated_basis(offsets, gh[0, :, None], p["Horder"], p["binsize"])
    core = basis[..., 0].copy()
    for m in range(1, p["Horder"] + 1):
        core += gh[m, :, None] * basis[..., m]
    wing = integrated_basis(offsets, wings[1, :, None], 0, p["binsize"])[..., 0]
    result = (1 - wings[0, :, None]) * core + wings[0, :, None] * wing
    return result[0] if len(centers) == 1 else result


def evaluate_lsf_table(table, row, centers, offsets):
    """Evaluate a row-matched packed apStar LSF; return NaN outside its domains."""
    matches = np.flatnonzero(np.asarray(table["ROW"]) == row)
    if len(matches) != 1:
        raise ValueError("No unique LSF entry for flux row")
    r = table[matches[0]]
    if str(r["STATUS"]) not in ("OK", "WARN"):
        raise ValueError(f'LSF row unavailable: {r["STATUS"]}')
    centers = np.atleast_1d(centers).astype(float)
    offsets = np.broadcast_to(
        np.asarray(offsets, float), (len(centers), np.shape(offsets)[-1])
    )
    domains = np.asarray(r["DOMAINS"]).reshape(3, 2)
    valid = np.any(
        (centers[:, None] >= domains[:, 0]) & (centers[:, None] <= domains[:, 1]),
        axis=1,
    )
    result = np.full(offsets.shape, np.nan)
    if valid.any():
        result[valid] = evaluate_apogee_gh(
            offsets[valid], centers[valid], r["PARAMETERS"][: r["NPARS"]]
        )
    return result
