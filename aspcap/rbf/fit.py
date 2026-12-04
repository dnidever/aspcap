"""Bounded Levenberg-Marquardt fit of labels, element abundances and continuum coefficients to one spectrum."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse

from ..airvac import airtovac, vactoair
from .continuum import chebyshev_basis
from .lsf import observation_matrix


@dataclass
class FitResult:
    labels: np.ndarray
    label_errors: np.ndarray
    offsets: np.ndarray
    offset_errors: np.ndarray
    covariance: np.ndarray
    chi2: float
    npix: int
    iterations: int
    converged: bool
    at_bound: tuple
    model: np.ndarray
    continuum: np.ndarray
    used: np.ndarray

    @property
    def reduced_chi2(self):
        return self.chi2 / max(self.npix - len(self.labels) - len(self.offsets), 1)


def _solve_continuum(y, w, f, design):
    """Best multiplicative continuum coefficients for a model f (weighted linear least squares)."""
    a = design * f[:, None] * w[:, None]
    coef, *_ = np.linalg.lstsq(a, np.where(w > 0, y, 0) * w, rcond=None)
    return design @ coef


def running_mean_matrix(wave, good, segments, width):
    """Sparse operator: mean of the good pixels within +-width/2 Angstrom, computed separately in each segment."""
    rows, cols, vals = [], [], []
    for lo, hi in segments:
        idx = np.flatnonzero(good & (wave >= lo) & (wave <= hi))
        if not len(idx):
            continue
        x = wave[idx]
        a, b = np.searchsorted(x, x - width / 2), np.searchsorted(x, x + width / 2, side="right")
        for k in range(len(idx)):
            n = b[k] - a[k]
            rows.append(np.full(n, idx[k])); cols.append(idx[a[k]:b[k]]); vals.append(np.full(n, 1.0 / n))
    n = len(wave)
    return sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


def fit_spectrum(model, wave, flux, error, lsf, start, *, offsets0=None, segments=None, order=6, mask=None,
                 fit_offsets=True, vrad=0.0, matrix=None, max_iterations=20, tol=1e-3, offset_bound=1.0,
                 model_resolution=40000.0, region=None, label_priors=None, continuum="polynomial", width=50.0):
    """Fit labels, element offsets and continuum of one spectrum.

    ``wave`` is in the model's air/vacuum convention. ``start`` gives initial labels, for example from a
    nearest-node search. ``segments`` are the wavelength ranges that share one continuum polynomial (chips). The model is
    fitted to ``flux`` directly: the continuum coefficients multiply it and are eliminated at each step, so no
    separate normalization of the data is needed.

    ``continuum="running"`` instead divides the data and the model each by its own running mean over ``width`` Angstrom
    (good pixels only, separately per segment), as FERRE-style running-mean normalization; ``order`` is then unused.

    ``label_priors`` is an optional array of (mean, sigma) per label. Mask pixels with mask=False entries or nonpositive errors.
    """
    wave, flux, error = (np.asarray(v, float) for v in (wave, flux, error))
    good = np.isfinite(flux) & np.isfinite(error) & (error > 0)
    if mask is not None:
        good &= np.asarray(mask, bool)
    segments = segments or [(wave[good].min(), wave[good].max())]
    good &= np.any([(wave >= lo) & (wave <= hi) for lo, hi in segments], axis=0)
    w = np.where(good, 1 / np.where(good, error, 1), 0.0)
    if matrix is None:
        matrix = observation_matrix(model.wavelength, wave, lsf, model_resolution, vrad=vrad)
    good &= np.diff(matrix.indptr) > 0              # pixels that the model covers
    w = np.where(good, 1 / np.where(good, error, 1), 0.0)
    design = chebyshev_basis(wave, segments, order)
    labels = np.asarray(start, float).copy()
    offsets = np.zeros(len(model.elements)) if offsets0 is None else np.asarray(offsets0, float).copy()
    span = model.upper - model.lower
    region = model.region_of(labels) if region is None else region
    nl, ne = len(labels), len(offsets)
    use = np.r_[np.ones(nl, bool), np.full(ne, bool(fit_offsets))]
    prior_w = np.zeros(nl)
    prior_mean = np.zeros(nl)
    if label_priors is not None:
        prior_mean, sig = np.asarray(label_priors, float).T
        prior_w = np.where(np.isfinite(sig) & (sig > 0), 1 / np.where(sig > 0, sig, 1), 0.0)

    running = continuum == "running"
    if running:
        smooth = running_mean_matrix(wave, good, segments, width)
        level = smooth @ np.where(good, flux, 0)
        good &= level > 0

    def residual_running(labels, offsets, want):
        f, dl, do = model.evaluate(labels, offsets, derivative=True, region=region) if want else (
            model.evaluate(labels, offsets, region=region), None, None)
        fo = matrix @ f
        mo = smooth @ fo
        ok = good & (mo > 0)
        cont = np.where(ok, level / np.where(ok, mo, 1), 0.0)          # data / normalized data = model / normalized model
        r = np.where(ok, (np.where(ok, flux, 0) - cont * fo) * w, 0.0)
        pen = (labels - prior_mean) * prior_w
        chi2 = (r ** 2).sum() + (pen ** 2).sum()
        if not want:
            return chi2, fo, cont
        jac = np.vstack([matrix @ (d * 1.0) for d in np.vstack([dl, do])])
        sj = (smooth @ jac.T).T
        jw = (jac - fo * sj / np.where(ok, mo, 1)) * cont * w
        return chi2, fo, cont, np.where(ok, jw, 0.0), r, pen

    def residual(labels, offsets, want):
        if running:
            return residual_running(labels, offsets, want)
        f, dl, do = model.evaluate(labels, offsets, derivative=True, region=region) if want else (
            model.evaluate(labels, offsets, region=region), None, None)
        fo = matrix @ f
        cont = _solve_continuum(flux, w, fo, design)
        r = np.where(good, (np.where(good, flux, 0) - cont * fo) * w, 0.0)
        pen = (labels - prior_mean) * prior_w
        chi2 = (r ** 2).sum() + (pen ** 2).sum()
        if not want:
            return chi2, fo, cont
        jac = np.vstack([matrix @ (d * 1.0) for d in np.vstack([dl, do])])
        # variation of the continuum with the model is projected out (variable projection)
        a = design * (fo * w)[:, None]
        q, _ = np.linalg.qr(a)
        jw = jac * cont * w
        jw = jw - (jw @ q) @ q.T
        return chi2, fo, cont, jw, r, pen

    scale = np.r_[span, np.ones(ne)]
    lower = np.r_[np.asarray(model.attrs.get("label_min", model.lower), float), np.full(ne, -offset_bound)]
    upper = np.r_[np.asarray(model.attrs.get("label_max", model.upper), float), np.full(ne, offset_bound)]
    p = np.r_[labels, offsets]
    chi2, fo, cont, jw, r, pen = residual(p[:nl], p[nl:], True)
    lam, converged, it = 1e-3, False, 0
    for it in range(1, max_iterations + 1):
        jac = (jw * scale[:, None])[use]
        prior = np.r_[prior_w * span, np.zeros(ne)]                    # priors in scaled units
        penalty = np.r_[pen * prior_w * span, np.zeros(ne)]
        hess = jac @ jac.T + np.diag(prior[use] ** 2)
        grad = jac @ r - penalty[use]
        accepted = False
        for _ in range(10):
            diag = np.diag(hess)
            step = np.zeros(nl + ne)
            # drop parameters that are pushed outside their bounds: solve on the free set
            free = np.ones(use.sum(), bool)
            for _ in range(3):
                idx = np.where(free)[0]
                h = hess[np.ix_(idx, idx)] + lam * np.diag(diag[idx] + 1e-12)
                s = np.linalg.solve(h, grad[idx])
                trial = p.copy()
                full = np.zeros(use.sum())
                full[idx] = s
                trial[use] = p[use] + full * scale[use]
                out = (trial[use] < lower[use]) | (trial[use] > upper[use])
                if not (out & free).any():
                    break
                free &= ~out
            trial[use] = np.clip(trial[use], lower[use], upper[use])
            c2 = residual(trial[:nl], trial[nl:], False)[0]
            if c2 < chi2:
                accepted = True
                break
            lam *= 5
        if not accepted:
            converged = True
            break
        drop = chi2 - c2
        p, chi2 = trial, c2
        lam = max(lam / 5, 1e-8)
        chi2, fo, cont, jw, r, pen = residual(p[:nl], p[nl:], True)
        if drop < tol * max(chi2, 1e-12) and drop < 0.05:
            converged = True
            break
    jac = (jw * scale[:, None])[use]
    cov_small = np.linalg.pinv(jac @ jac.T + np.diag(np.r_[prior_w * span, np.zeros(ne)][use] ** 2))
    cov = np.zeros((nl + ne, nl + ne))
    cov[np.ix_(use, use)] = cov_small * np.outer(scale[use], scale[use])
    err = np.sqrt(np.maximum(np.diag(cov), 0))
    names = [*model.labels, *model.elements]
    bound = tuple(n for n, v, lo, hi in zip(names, p, lower, upper) if v <= lo + 1e-9 * (hi - lo) or v >= hi - 1e-9 * (hi - lo))
    return FitResult(p[:nl], err[:nl], p[nl:], err[nl:], cov, chi2, int(good.sum()), it, converged, bound, cont * fo, cont, good)


def absolute_abundances(model, result, alpha_elements=("Mg", "Si", "S", "Ca", "Ti"), metals="M", alpha="alpha"):
    """[X/H] = metals + (alpha if an alpha element) + offset, with propagated uncertainties."""
    nl, ne = len(model.labels), len(model.elements)
    im, ia = model.labels.index(metals), model.labels.index(alpha)
    out = {}
    for k, el in enumerate(model.elements):
        v = np.zeros(nl + ne)
        v[im] = 1
        v[nl + k] = 1
        if el in alpha_elements:
            v[ia] = 1
        value = v @ np.r_[result.labels, result.offsets]
        out[el] = (value, np.sqrt(max(v @ result.covariance @ v, 0)))
    return out


def fit_spec1d(model, spectrum, lsf, start, *, order=6, vrad=0.0, model_resolution=40000.0, **options):
    """Fit an :class:`aspcap.Spec1D` (any number of orders). One continuum polynomial per order.

    ``lsf`` is one LSF for all orders or a sequence with one per order. Air and vacuum wavelengths are converted to the
    model's frame (without changing the spectrum); a wavelength-dependent LSF must use the model's frame too.
    The spectrum may be raw or normalized: the fitted continuum multiplies the model in either case.
    """
    wave = np.asarray(spectrum.wave, float)
    frame = model.attrs.get("frame")
    if frame is not None:
        if spectrum.wavevac is None:
            raise ValueError("Set the spectrum's wavevac: the model is in " + frame + " wavelengths")
        if frame == "vacuum" and not spectrum.wavevac:
            wave = airtovac(wave)
        elif frame == "air" and spectrum.wavevac:
            wave = vactoair(wave)
    if spectrum.err is None:
        raise ValueError("The spectrum has no uncertainties")
    wide = [np.asarray(v).reshape(spectrum.npix, spectrum.norder) for v in (wave, spectrum.flux, spectrum.err, spectrum.valid)]
    blocks, segments = [], []
    for k in range(spectrum.norder):
        one = lsf[k] if isinstance(lsf, (list, tuple)) else lsf
        blocks.append(observation_matrix(model.wavelength, wide[0][:, k], one, model_resolution, vrad=vrad))
        w = wide[0][:, k][wide[3][:, k]]
        segments.append((w.min(), w.max()))
    flat = [v.T.ravel() for v in wide]
    return fit_spectrum(model, flat[0], flat[1], flat[2], None, start, mask=flat[3], segments=segments, order=order,
                        matrix=sparse.vstack(blocks).tocsr(), **options)


class StartLibrary:
    """Coarse library of model spectra for blind starting points: no prior knowledge of the star is needed.

    ``labels`` (n, n_labels) are the library points, for example a subset of the grid nodes. Element offsets are zero. The
    same library serves every spectrum with the same observation matrix.
    """

    def __init__(self, model, matrix, labels):
        self.model, self.labels = model, np.asarray(labels, float)
        self.spectra = np.array([matrix @ model.evaluate(p) for p in self.labels])

    def best(self, wave, flux, error, *, segments, order=6, mask=None, n=3):
        """The ``n`` library points of lowest chi-square, each with its own best continuum."""
        wave, flux, error = (np.asarray(v, float) for v in (wave, flux, error))
        good = np.isfinite(flux) & np.isfinite(error) & (error > 0)
        if mask is not None:
            good &= np.asarray(mask, bool)
        good &= np.any([(wave >= lo) & (wave <= hi) for lo, hi in segments], axis=0)
        design = chebyshev_basis(wave, segments, order)[good]
        y, w = flux[good], 1 / error[good]
        chi2 = np.empty(len(self.labels))
        for k, f in enumerate(self.spectra[:, good]):
            a = design * (f * w)[:, None]
            coef, *_ = np.linalg.lstsq(a, y * w, rcond=None)
            chi2[k] = ((y * w - a @ coef) ** 2).sum()
        return self.labels[np.argsort(chi2)[:n]]


def fit_blind(model, wave, flux, error, matrix, library, *, segments, order=6, mask=None, n_starts=3, co_band=0.2, **options):
    """Labels-only fits from the best library points, then the full fit from the best of them (and from each region).

    If the result has C/O within ``co_band`` of 1, a second fit starts on the other side of C/O = 1 (0 turns this off).
    """
    common = dict(segments=segments, order=order, mask=mask, matrix=matrix)
    first = [fit_spectrum(model, wave, flux, error, None, s, fit_offsets=False, **common, **options)
             for s in library.best(wave, flux, error, segments=segments, order=order, mask=mask, n=n_starts)]
    best = min(first, key=lambda r: r.chi2)
    final = fit_spectrum(model, wave, flux, error, None, best.labels, **common, **options)
    others = [r for r in first if model.region_of(r.labels) is not model.region_of(best.labels)]
    for r in others:
        trial = fit_spectrum(model, wave, flux, error, None, r.labels, **common, **options)
        final = min(final, trial, key=lambda q: q.chi2)
    # Near C/O = 1 the spectrum changes fast and the model switches region, so a fit can settle on the wrong side.
    # Refit from a start mirrored to the other side of C/O = 1 and keep the lower chi-square.
    # Candidates: the final fit and every labels-only fit near C/O = 1, each also mirrored across C/O = 1.
    starts = []
    for lab in [final.labels] + [r.labels for r in first]:
        mirror = _other_side_of_co1(model, lab, co_band)
        if mirror is not None:
            if lab is not final.labels:
                starts.append(np.array(lab, float))
            starts.append(mirror)
    for start in starts:
        probe = fit_spectrum(model, wave, flux, error, None, start, fit_offsets=False, **common, **options)
        trial = fit_spectrum(model, wave, flux, error, None, probe.labels, **common, **options)
        final = min(final, trial, key=lambda q: q.chi2)
    return final


def _other_side_of_co1(model, labels, band, co_solar=0.54, target=0.12):
    """Labels moved to C/O = 1 -/+ ``target`` on the other side of C/O = 1, if C/O is within ``band`` of 1; else None."""
    if not band or "C" not in model.labels or "alpha" not in model.labels:
        return None
    ic, ia = model.labels.index("C"), model.labels.index("alpha")
    co = co_solar * 10 ** (labels[ic] - labels[ia])
    if abs(co - 1) > band:
        return None
    new = np.array(labels, float)
    new[ic] = labels[ia] + np.log10(((1 + target) if co < 1 else (1 - target)) / co_solar)
    new[ic] = np.clip(new[ic], model.lower[ic], model.upper[ic])
    return new
