"""Additional broadening of a Gaussian-preconvolved grid to an apStar LSF.

All coordinates are zero-based pixels on ONE uniform log-wavelength grid.
The preconvolution is a continuous, unit-area Gaussian sampled at these pixels,
not a Gaussian integrated over an extra output pixel. Target profiles already
include the detector response and resampling. Do not integrate them again.
"""

from dataclasses import dataclass
from pathlib import Path
import json
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize


def gaussian_sigma(resolving_power, dlog10_wave):
    """Convert Gaussian FWHM resolving power to sigma in log-grid pixels.

    Uses the narrow-line approximation FWHM(log lambda)=1/R. Both arguments
    must be positive; ``dlog10_wave`` is the actual synthetic grid's spacing.
    """
    if (
        not np.isfinite(resolving_power)
        or not np.isfinite(dlog10_wave)
        or resolving_power <= 0
        or dlog10_wave <= 0
    ):
        raise ValueError(
            "Positive resolving power and logarithmic wavelength step required"
        )
    return 1 / (resolving_power * np.log(10) * dlog10_wave * np.sqrt(8 * np.log(2)))


def _problem(target, center, sigma, offsets, phases, radius):
    # u is the position of an intrinsically narrow input line; k is a sample
    # of the prebroadened spectrum relative to the output pixel. Thus A @ w
    # predicts output flux with FERRE's y[i]=sum(w[k]*x[i+k]) convention.
    u = (np.arange(-radius, radius + 1)[:, None] + np.asarray(phases)[None, :]).ravel()
    source = center + u
    width = np.broadcast_to(sigma(source) if callable(sigma) else sigma, u.shape)
    if not np.isfinite(width).all() or np.any(width <= 0):
        raise ValueError("Finite positive source Gaussian sigma required")
    a = np.exp(-0.5 * ((offsets[None, :] - u[:, None]) / width[:, None]) ** 2) / (
        np.sqrt(2 * np.pi) * width[:, None]
    )
    b = np.asarray(target(source, -u[:, None]), float).reshape(-1)
    if b.shape != u.shape or not np.isfinite(b).all():
        raise ValueError("Target LSF unavailable over the required source positions")
    return a, b


def _metrics(a, b, w):
    residual = a @ w - b
    peak = max(float(np.max(np.abs(b))), 1e-30)
    frequency_gain = float(np.max(np.abs(np.fft.rfft(w, n=8192))))
    return dict(
        max_error=float(np.max(np.abs(residual)) / peak),
        rms_error=float(np.sqrt(np.mean(residual**2)) / peak),
        negative_mass=float(np.maximum(-w, 0).sum()),
        noise_gain=float(np.linalg.norm(w)),
        frequency_gain=frequency_gain,
        sum=float(w.sum()),
    )


def solve_kernel(
    target,
    center,
    sigma,
    *,
    halfwidth=12,
    profile_radius=24,
    nonnegative=False,
    regularization=1e-5,
    max_error=0.01,
    max_frequency_gain=1.02,
    max_negative_mass=0.25,
):
    """Derive one residual kernel, testing off-pixel lines on held-out phases.

    ``target(centers, offsets)`` returns the effective apStar response at offset
    output_pixel minus source_center, including its existing pixel integration.
    ``sigma`` is the grid's known Gaussian preconvolution width in these same
    pixels, scalar or a callable of source position. The output weights follow
    FERRE's input-offset convention: y[i]=sum(weights[k]*x[i+offsets[k]]).

    Fit simultaneously at phases -0.5,-0.25,0,0.25. Validate on eight distinct
    interleaved phases. Polynomial LSF variation is evaluated at every source
    center, so this solves a local row of the variable convolution operator,
    rather than dividing Fourier transforms of two stationary profiles.

    Unity weight sum preserves constant flux. Signed kernels permit resampling
    lobes; acceptance additionally limits negative mass and frequency gain.
    A failed match is returned with accepted=False, never silently certified.
    Limits are engineering tolerances, not calibrated abundance-error limits.
    """
    if max_error <= 0 or max_frequency_gain < 1 or max_negative_mass < 0:
        raise ValueError("Invalid matching acceptance limits")
    if (
        halfwidth < 1
        or int(halfwidth) != halfwidth
        or profile_radius < halfwidth + 4
        or regularization < 0
    ):
        raise ValueError(
            "Require positive integer halfwidth, sufficient profile radius and nonnegative regularization"
        )
    offsets = np.arange(-halfwidth, halfwidth + 1)
    a, b = _problem(
        target, center, sigma, offsets, [-0.5, -0.25, 0, 0.25], profile_radius
    )
    n = len(offsets)
    anchor = np.zeros(n)
    anchor[halfwidth] = 1
    smooth = np.diff(np.eye(n), n=2, axis=0)
    design = np.vstack([a, np.sqrt(regularization) * smooth])
    rhs = np.r_[b, np.zeros(len(smooth))]
    if nonnegative:
        h = design.T @ design
        g = design.T @ rhs
        result = minimize(
            lambda w: 0.5 * w @ h @ w - g @ w,
            anchor,
            jac=lambda w: h @ w - g,
            bounds=[(0, None)] * n,
            constraints=[
                dict(type="eq", fun=lambda w: w.sum() - 1, jac=lambda w: np.ones(n))
            ],
            method="SLSQP",
            options=dict(ftol=1e-13, maxiter=500),
        )
        if not result.success:
            raise RuntimeError(result.message)
        weights = result.x
    else:
        basis = null_space(np.ones((1, n)))
        weights = (
            anchor
            + basis
            @ np.linalg.lstsq(design @ basis, rhs - design @ anchor, rcond=None)[0]
        )
    av, bv = _problem(
        target, center, sigma, offsets, np.arange(-0.4375, 0.5, 0.125), profile_radius
    )
    metrics = _metrics(av, bv, weights)
    metrics["training_max_error"] = _metrics(a, b, weights)["max_error"]
    reasons = []
    if metrics["max_error"] > max_error:
        reasons.append("PROFILE_MISMATCH")
    if metrics["frequency_gain"] > max_frequency_gain:
        reasons.append("REQUIRES_SHARPENING")
    if metrics["negative_mass"] > max_negative_mass:
        reasons.append("EXCESS_NEGATIVE_WEIGHT")
    metrics.update(
        accepted=not reasons, status="OK" if not reasons else "+".join(reasons)
    )
    return weights, metrics


@dataclass
class MatchingKernels:
    """Sampled, validated residual kernels in FERRE input-offset convention.

    ``weights`` has one row per integer output pixel. ``valid`` identifies rows
    whose held-out fractional-phase profile test passed. Invalid rows contain
    identity placeholders and must be masked out of fits; they are not matched.
    ``domains`` are separate chip intervals; no kernel is applied across a gap.
    Validation is relative to the target model and excludes its own errors.
    """

    weights: np.ndarray
    valid: np.ndarray
    diagnostics: list
    domains: np.ndarray
    metadata: dict

    def save(self, path):
        """Save numeric arrays and JSON metadata without pickle."""
        np.savez_compressed(
            path,
            weights=self.weights,
            valid=self.valid,
            domains=self.domains,
            diagnostics=np.array(json.dumps(self.diagnostics)),
            metadata=np.array(json.dumps(self.metadata)),
        )

    @classmethod
    def read(cls, path):
        """Read an archive produced by save()."""
        with np.load(path, allow_pickle=False) as d:
            return cls(
                d["weights"],
                d["valid"],
                json.loads(str(d["diagnostics"])),
                d["domains"],
                json.loads(str(d["metadata"])),
            )

    def apply(self, flux):
        """Apply to a grid-sampled spectrum; invalid/edge/gap rows return NaN.

        Assumes the spectrum has already received exactly the Gaussian
        preconvolution specified at derivation. No resampling is performed.
        """
        flux = np.asarray(flux, float)
        if flux.shape != (len(self.weights),):
            raise ValueError("Spectrum length differs from kernel wavelength grid")
        half = self.weights.shape[1] // 2
        result = np.full(flux.shape, np.nan)
        for i in np.flatnonzero(self.valid):
            result[i] = self.weights[i] @ flux[i - half : i + half + 1]
        return result

    def plot(self, path):
        """Save kernel maps, matching errors and frequency gain to a PDF."""
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_pdf import PdfPages

        fig = Figure(figsize=(11, 9))
        axes = fig.subplots(3, 1)
        image = axes[0].imshow(
            np.where(self.valid[:, None], self.weights, np.nan).T,
            origin="lower",
            aspect="auto",
            extent=(
                -0.5,
                len(self.weights) - 0.5,
                -(self.weights.shape[1] // 2) - 0.5,
                self.weights.shape[1] // 2 + 0.5,
            ),
            cmap="coolwarm",
        )
        axes[0].set(
            ylabel="Input pixel offset",
            title="Additional smoothing kernel; blank = unmatched",
        )
        fig.colorbar(image, ax=axes[0], label="Weight")
        checks = [d for d in self.diagnostics if d["kind"] == "interpolation_check"]
        anchors = [d for d in self.diagnostics if d["kind"] == "anchor"]
        for rows, label, marker in [
            (anchors, "Solved anchors", "o"),
            (checks, "Intermediate validation", "."),
        ]:
            axes[1].plot(
                [d["pixel"] for d in rows],
                [100 * d["max_error"] for d in rows],
                marker,
                ms=3,
                label=label,
            )
            axes[2].plot(
                [d["pixel"] for d in rows],
                [d["frequency_gain"] for d in rows],
                marker,
                ms=3,
                label=label,
            )
        axes[1].axhline(
            100 * self.metadata["options"].get("max_error", 0.01),
            color="tab:red",
            ls="--",
        )
        axes[1].set(
            ylabel="Max profile error / peak (%)", title="Held-out subpixel phases"
        )
        axes[1].legend(fontsize=8)
        axes[2].axhline(
            self.metadata["options"].get("max_frequency_gain", 1.02),
            color="tab:red",
            ls="--",
        )
        axes[2].set(
            ylabel="Maximum frequency gain",
            xlabel="apStar output pixel",
            title="Gain above one indicates amplification",
        )
        fig.suptitle(
            f"Gaussian source sigma: {self.metadata['sigma_pixels']} pixels; {self.valid.sum()}/{len(self.valid)} pixels matched"
        )
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with PdfPages(path) as pdf:
            pdf.savefig(fig)
        return Path(path)

    def write_ferre(self, path, *, allow_invalid=False):
        """Write one object's LSFFILE record for LSF=12, NLSF=weights.shape[1].

        FERRE reads an (NPIX,NLSF) Fortran array: wavelength varies fastest.
        The file contains ONE record, in that order, with no object ID. Only
        supports the identical uniform wavelength grid used during derivation.
        Invalid rows are identity placeholders: export requires explicit
        allow_invalid=True AND masking ~valid in the fitting inputs. Do not
        pass these weights to LSF=14 or reverse asymmetric kernels.
        """
        if not self.valid.all() and not allow_invalid:
            raise ValueError(
                "Unmatched rows exist; mask them and explicitly set allow_invalid=True"
            )
        np.savetxt(path, self.weights.reshape(1, -1, order="F"), fmt="%.12e")
        return dict(LSF=12, NLSF=self.weights.shape[1], LSFFILE=str(path))


def derive_kernels(
    target, npix, domains, sigma, *, stride=64, validation_stride=16, **options
):
    """Derive a full-pixel kernel array separately within each chip domain.

    Solve at sparse anchors, interpolate weights, then validate intermediate
    rows against the true target using independent source phases. Any failing
    validation block is masked; anchor failures are masked too. Chip edges
    lacking the complete profile/kernel support are excluded. ``stride`` and
    ``validation_stride`` control runtime versus resolution of this provisional
    wavelength validation; this does not test every wavelength independently.
    """
    if stride < 1 or validation_stride < 1:
        raise ValueError("Positive sampling strides required")
    if not isinstance(npix, (int, np.integer)) or npix < 1:
        raise ValueError("Positive integer npix required")
    half = options.get("halfwidth", 12)
    radius = options.get("profile_radius", 24)
    weights = np.zeros((npix, 2 * half + 1))
    weights[:, half] = 1
    valid = np.zeros(npix, bool)
    diagnostics = []
    domains = np.asarray(domains, float).reshape(-1, 2)
    if not np.isfinite(domains).all() or np.any(domains[:, 1] <= domains[:, 0]):
        raise ValueError("Finite increasing chip domains required")
    domains = domains[np.argsort(domains[:, 0])]
    if len(domains) > 1 and np.any(domains[1:, 0] <= domains[:-1, 1]):
        raise ValueError("Chip domains must be disjoint")
    margin = options.pop("edge_margin", radius + 1)
    for domain in domains:
        lo = max(half, int(np.ceil(domain[0] + margin)))
        hi = min(npix - half - 1, int(np.floor(domain[1] - margin)))
        if hi < lo:
            continue
        anchors = np.unique(np.r_[np.arange(lo, hi + 1, stride), hi]).astype(int)
        solved = []
        good = []
        for p in anchors:
            w, d = solve_kernel(target, float(p), sigma, **options)
            diagnostics.append(dict(pixel=int(p), kind="anchor", **d))
            solved.append(w)
            good.append(d["accepted"])
        solved = np.array(solved)
        pixels = np.arange(lo, hi + 1)
        interpolated = np.column_stack(
            [np.interp(pixels, anchors, solved[:, k]) for k in range(len(solved[0]))]
        )
        for start, end in zip(anchors[:-1], anchors[1:]):
            k = np.searchsorted(anchors, start)
            if not (good[k] and good[k + 1]):
                continue
            checks = np.unique(
                np.r_[
                    np.arange(start, end + 1, validation_stride),
                    end,
                    (start + end) // 2,
                ]
            ).astype(int)
            passed = True
            for p in checks:
                a, b = _problem(
                    target,
                    float(p),
                    sigma,
                    np.arange(-half, half + 1),
                    np.arange(-0.4375, 0.5, 0.125),
                    radius,
                )
                d = _metrics(a, b, interpolated[p - lo])
                ok = (
                    d["max_error"] <= options.get("max_error", 0.01)
                    and d["frequency_gain"] <= options.get("max_frequency_gain", 1.02)
                    and d["negative_mass"] <= options.get("max_negative_mass", 0.25)
                )
                diagnostics.append(
                    dict(
                        pixel=int(p), kind="interpolation_check", accepted=bool(ok), **d
                    )
                )
                passed &= ok
            if passed:
                use = np.arange(start, end + 1)
                weights[use] = interpolated[use - lo]
                valid[use] = True
        if len(anchors) == 1 and good[0]:
            weights[lo] = solved[0]
            valid[lo] = True
    return MatchingKernels(
        weights,
        valid,
        diagnostics,
        domains,
        dict(
            coordinate="zero-based pixels on a uniform log-wavelength grid",
            convention="y[i] = sum(weights[i,k] * x[i+k-halfwidth])",
            source="continuous Gaussian, point sampled; no extra pixel integration",
            sigma_pixels=float(sigma) if not callable(sigma) else "callable",
            stride=int(stride),
            validation_stride=int(validation_stride),
            options=options,
        ),
    )


def _clamp_to_domains(centers, domains):
    """Move each center to the nearest point of its nearest chip domain."""
    centers = np.atleast_1d(np.asarray(centers, float))
    domains = np.asarray(domains, float).reshape(-1, 2)
    distance = np.maximum(domains[None, :, 0] - centers[:, None], 0) + np.maximum(
        centers[:, None] - domains[None, :, 1], 0
    )
    nearest = np.argmin(distance, axis=1)
    return np.clip(centers, domains[nearest, 0], domains[nearest, 1])


def from_apstar(path, *, resolving_power=None, sigma_pixels=None, row=0,
                extend_edges=True, **options):
    """Read a new apStar LSF TABLE and match a Gaussian grid on its wavelength scale.

    With ``extend_edges`` (default) kernels are derived right up to each chip
    domain edge: model lines that fall just beyond the edge, which still
    contribute flux to edge pixels, are given the LSF at the domain edge.
    Otherwise pixels within ``profile_radius`` of a domain edge are left
    without kernels (the previous behaviour).

    Select the actual flux row being fitted (row 0 is normally the combined
    spectrum). Old apStar files without the new row-matched LSF TABLE require
    deriving that table first; a generic mean instrument LSF is not substituted.
    The grid must use the exact returned apStar wavelength array. This routine
    derives kernels, not a new preconvolved spectral library.
    """
    from astropy.io import fits
    from ._apstar_lsf import evaluate_lsf_table

    if (resolving_power is None) == (sigma_pixels is None):
        raise ValueError("Supply exactly one of resolving_power or sigma_pixels")
    with fits.open(path) as h:
        table = h["LSF TABLE"].data.copy()
        header = h[1].header.copy()
        npix = h[1].data.shape[-1]
    matches = np.flatnonzero(np.asarray(table["ROW"]) == row)
    if len(matches) != 1:
        raise ValueError("No unique LSF table entry for requested flux row")
    entry = table[matches[0]]
    step = float(header["CDELT1"])
    origin = float(header["CRVAL1"])
    reference = float(header.get("CRPIX1", 1))
    if header.get("DC-FLAG", 1) != 1 or abs(step) > 1e-3 or step <= 0:
        raise ValueError("Expected increasing base-10 logarithmic apStar wavelengths")
    wave = 10 ** (origin + (np.arange(npix) + 1 - reference) * step)
    sigma = (
        gaussian_sigma(resolving_power, step)
        if resolving_power is not None
        else float(sigma_pixels)
    )
    domains = np.asarray(entry["DOMAINS"], float).reshape(-1, 2)
    if extend_edges:
        target = lambda centers, offsets: evaluate_lsf_table(
            table, row, _clamp_to_domains(centers, domains), offsets
        )
        options.setdefault("edge_margin", 0)
    else:
        target = lambda centers, offsets: evaluate_lsf_table(table, row, centers, offsets)
    result = derive_kernels(target, npix, entry["DOMAINS"], sigma, **options)
    result.metadata.update(
        apstar=str(path),
        flux_row=int(row),
        dlog10_wave=step,
        crval1=origin,
        crpix1=reference,
        npix=npix,
        resolving_power=resolving_power,
        target_status=str(entry["STATUS"]),
        target_max_error=float(entry["MAXERR"]),
        target_edge_error=float(entry["EDGEERR"]) if "EDGEERR" in entry.array.names else None,
        extend_edges=bool(extend_edges),
    )
    return result, wave
