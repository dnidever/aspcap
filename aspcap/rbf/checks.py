"""Installation checks for the RBF model: mock APOGEE spectra with known answers, and one real APOGEE spectrum.

:func:`check_mock` makes mock apStar spectra from the model, fits them blind and compares the fits with the truth.
:func:`check_real` fits a DR17 red-clump giant in M67 and compares the fit with a stored reference result.
Both print a table (unless ``verbose=False``) and return a :class:`CheckResult`. From the command line:
``aspcap check mock`` and ``aspcap check real``.
"""

from contextlib import ExitStack
from dataclasses import dataclass, field
from importlib.resources import as_file, files
import json
import os
from pathlib import Path
import time
from types import SimpleNamespace

import numpy as np

from .apstar import apstar_matrix, fit_apstar
from .fit import absolute_abundances
from .model import SpectralModel

MODEL_ID = "hge-rbf-v0.3"
APSTAR_NAME = "apStar-dr17-2M08512618+1153520-row0-lsf.fits"
REFERENCE_NAME = "m67-check-reference.json"

#: Mock stars: (description, [C/M], [N/M], [alpha/M], [M/H], logg, Teff).
MOCK_STARS = (
    ("red-clump giant", -0.10, 0.30, 0.00, 0.00, 2.50, 4750.0),
    ("metal-poor giant", -0.30, 0.50, 0.30, -1.20, 1.30, 4300.0),
    ("cool metal-rich giant", -0.15, 0.35, 0.05, 0.25, 1.00, 3800.0),
    ("M giant", -0.10, 0.30, 0.00, 0.00, 0.30, 3300.0),
)
#: Mock fits pass within 4 sigma of the truth plus these floors.
MOCK_FLOOR = {"Teff": 20.0, "logg": 0.04, "default": 0.03}
_NAMES = {"C": "[C/M]", "N": "[N/M]", "alpha": "[alpha/M]", "M": "[M/H]", "logg": "logg", "Teff": "Teff"}


@dataclass
class CheckResult:
    """Outcome of a check.

    ``rows`` has one dict per star and quantity: ``star``, ``quantity`` (a label name or element symbol),
    ``value`` and ``error`` (the fit), ``expected`` (truth or reference), ``difference``, ``limit`` and ``ok``.
    ``check_real`` rows also have ``dr17``, the DR17 ASPCAP value (or None). ``fits`` holds the
    :class:`FitResult` of each star and ``files`` the apStar file fitted for each star.
    """

    name: str
    passed: bool
    rows: list = field(default_factory=list)
    fits: list = field(default_factory=list)
    files: list = field(default_factory=list)

    def failures(self):
        """The rows that are outside their limit."""
        return [r for r in self.rows if not r["ok"]]


def check_data(name):
    """A file shipped for the checks (``aspcap/data/checks``), as an importlib.resources Traversable."""
    return files("aspcap").joinpath("data/checks").joinpath(name)


def load_check_model(model=None):
    """The model to check: a :class:`SpectralModel`, a model directory, or None.

    None means ``$ASPCAP_RBF_MODEL`` if set, else the released ``hge-rbf-v0.3`` (downloaded on first use) when the
    model catalog lists it. A directory's ``start_library.csv`` becomes ``model.start_labels``.
    """
    if isinstance(model, SpectralModel):
        return model
    path = model or os.environ.get("ASPCAP_RBF_MODEL")
    if path:
        path = Path(path).expanduser()
        if not (path / "model.json").exists():
            raise ValueError(f"{path} is not a model directory (no model.json)")
        loaded = SpectralModel.load(path)
        lib = path / "start_library.csv"
        loaded.start_labels = np.loadtxt(lib, delimiter=",") if lib.exists() else None
        return loaded
    from .release import fetch_model, released_models

    if any(e["id"] == MODEL_ID for e in released_models()):
        return fetch_model(MODEL_ID)
    raise ValueError(f"Give the {MODEL_ID} model directory (model= or --model) or set ASPCAP_RBF_MODEL; "
                     f"the {MODEL_ID}/ folder is in the aspcap_data Google Drive folder (about 1.6 GB)")


def _fit_values(model, result):
    values = {k: (float(v), float(e)) for k, v, e in zip(model.labels, result.labels, result.label_errors)}
    values.update({el: (float(v), float(e)) for el, (v, e) in result.abundances.items()})
    return values


def _fmt(key, value):
    return "" if value is None else ("%.0f" % value if key == "Teff" else "%.3f" % value)


def _print_table(header, rows):
    widths = [max(len(str(r[i])) for r in [header, *rows]) for i in range(len(header))]
    line = lambda r: "  ".join(str(v).rjust(w) for v, w in zip(r, widths))
    print(line(header))
    print("  ".join("-" * w for w in widths))
    for r in rows:
        print(line(r))


def _report_fit(result, seconds):
    print(f"Done in {seconds:.0f} s: reduced chi2 {result.reduced_chi2:.2f}, converged {result.converged}, "
          f"parameters at a bound: {', '.join(result.at_bound) or 'none'}", flush=True)


def plot_fit(result, flux, path, title=""):
    """Save the normalized data, the best-fit model and the residuals for the three APOGEE chips (needs matplotlib)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    wave, used = result.wave, result.used
    cont = np.where(result.continuum > 0, result.continuum, np.nan)
    chips = [(15140, 15810), (15850, 16440), (16470, 16960)]
    fig, axes = plt.subplots(2, 3, figsize=(15, 5.5), sharex="col", gridspec_kw=dict(height_ratios=[3, 1]))
    for k, (lo, hi) in enumerate(chips):
        sel = (wave > lo) & (wave < hi) & used
        x, data, model = wave[sel], (flux / cont)[sel], (result.model / cont)[sel]
        axes[0, k].plot(x, data, "k", lw=0.5, label="data / fitted continuum")
        axes[0, k].plot(x, model, "r", lw=0.5, label="model")
        axes[1, k].plot(x, data - model, "k", lw=0.4)
        axes[1, k].axhline(0, color="r", lw=0.5)
        axes[0, k].set_ylim(0.3, 1.15)
        axes[1, k].set_ylim(-0.08, 0.08)
        axes[1, k].set_xlabel("vacuum wavelength (Å)")
    axes[0, 0].set_ylabel("normalized flux")
    axes[1, 0].set_ylabel("data − model")
    axes[0, 0].legend(loc="lower left", fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def _maybe_plot(result, path, out, title, verbose):
    from ..readers import read_apstar
    try:
        plot_fit(result, np.asarray(read_apstar(path).flux, float), out, title)
    except ImportError:
        print("Plotting needs matplotlib (pip install 'aspcap[plotting]'); skipped.")
        return
    if verbose:
        print(f"Plot: {out}")


def make_mock(model, matrix, covered, wave, labels, offsets, snr, rng):
    """Mock apStar flux, error and pixel flags: the model through the LSF ``matrix``, times a smooth continuum,
    plus Gaussian noise at ``snr`` per pixel (no noise if ``snr`` is 0). Pixels the LSF does not reach get flag
    bit 0 (BADPIX)."""
    normalized = matrix @ model.evaluate(labels, offsets)
    phase = rng.uniform(0, 2 * np.pi, 3)
    x = (wave - 16000.0) / 900.0
    continuum = 2000.0 * (1 + 0.12 * np.sin(1.5 * x + phase[0]) + 0.05 * np.sin(4 * x + phase[1])
                          + 0.02 * np.sin(9 * x + phase[2]))
    flux = normalized * continuum
    error = np.abs(flux) / snr if snr > 0 else 1e-3 * continuum
    if snr > 0:
        flux = flux + rng.normal(size=flux.size) * error
    flags = np.where(covered, 0, 1).astype(np.int64)
    flux[~covered], error[~covered] = 0.0, 1e10
    return flux, error, flags


def write_mock_apstar(path, template, flux, error, flags, truth):
    """Write an apStar-format file: headers and LSF table from ``template``, the new spectrum, the truth in the
    primary header as ``TRUE <name>`` cards."""
    from astropy.io import fits

    with fits.open(template) as t:
        primary = fits.PrimaryHDU(header=t[0].header.copy())
        primary.header["MOCK"] = (True, "aspcap check mock spectrum")
        for key, value in truth.items():
            primary.header["HIERARCH TRUE " + key] = value
        hdus = [primary] + [fits.ImageHDU(a, header=t[i].header.copy()) for i, a in zip((1, 2, 3), (flux, error, flags))]
        hdus.append(fits.BinTableHDU(t["LSF TABLE"].data.copy(), header=t["LSF TABLE"].header.copy(), name="LSF TABLE"))
        fits.HDUList(hdus).writeto(path, overwrite=True)


def check_mock(model=None, *, snr=100.0, seed=1, outdir="mock-check", stars=None, plot=False, verbose=True):
    """Make mock apStar spectra with known labels and abundances, fit them blind, and compare with the truth.

    ``stars`` is a sequence of (description, [C/M], [N/M], [alpha/M], [M/H], logg, Teff); None means the four
    stars of ``aspcap.rbf.checks.MOCK_STARS``. Each star gets random element offsets (uniform within ±0.2 dex), the APOGEE LSF of the bundled
    M67 apStar file, a smooth continuum and noise at ``snr`` per pixel (0: none). The mocks are written to
    ``outdir`` as apStar FITS files, with the true values in the primary header, so they can be fitted again with
    :func:`fit_apstar`. A value passes within 4 sigma of the truth plus a floor (20 K, 0.04 in log g, 0.03 dex).

    The mocks are made with the model that fits them, so this tests the installation and the fitting (LSF,
    continuum, blind start, minimizer), not the accuracy of the synthetic spectra. With ``plot``, a PNG of each fit
    is saved next to its mock file (needs matplotlib).
    """
    model = load_check_model(model)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    with as_file(check_data(APSTAR_NAME)) as template:
        matrix, wave, _, covered = apstar_matrix(model, template)
        mocks = []
        for k, (name, *labels) in enumerate(MOCK_STARS if stars is None else stars):
            labels = np.array(labels, float)
            offsets = np.round(rng.uniform(-0.2, 0.2, len(model.elements)), 2)
            exact = SimpleNamespace(labels=labels, offsets=offsets, covariance=np.zeros((labels.size + offsets.size,) * 2))
            truth = {k2: float(v) for k2, v in zip(model.labels, labels)}
            truth.update({el: float(v) for el, (v, _) in absolute_abundances(model, exact).items()})
            flux, error, flags = make_mock(model, matrix, covered, wave, labels, offsets, snr, rng)
            path = outdir / f"apStar-mock{k + 1}.fits"
            write_mock_apstar(path, template, flux, error, flags, truth)
            mocks.append((name, path, truth))
    if verbose:
        print(f"Model: {model.attrs.get('name', 'unnamed model')}. Wrote {len(mocks)} mock apStar files to {outdir}/ "
              f"(S/N {snr:g}); the true values are in their headers.\n", flush=True)

    out = CheckResult("mock", True)
    for name, path, truth in mocks:
        if verbose:
            print(f"== {path.name}: {name}. Fitting (blind start) ...", flush=True)
        t0 = time.time()
        result = fit_apstar(model, path)
        if verbose:
            _report_fit(result, time.time() - t0)
        fitted = _fit_values(model, result)
        table = []
        for key, true in truth.items():
            value, error = fitted[key]
            limit = 4 * error + MOCK_FLOOR.get(key, MOCK_FLOOR["default"])
            row = dict(star=path.name, quantity=key, value=value, error=error, expected=true,
                       difference=value - true, limit=limit, ok=bool(abs(value - true) <= limit))
            out.rows.append(row)
            table.append([_NAMES.get(key, f"[{key}/H]"), _fmt(key, true), _fmt(key, value), _fmt(key, value - true),
                          _fmt(key, error), "%.1f" % ((value - true) / error) if error > 0 else "",
                          "ok" if row["ok"] else "FAIL"])
        out.fits.append(result)
        out.files.append(path)
        bad = [r["quantity"] for r in out.rows if r["star"] == path.name and not r["ok"]]
        if verbose:
            _print_table(["quantity", "true", "fitted", "difference", "error", "pull", ""], table)
            print(("FAIL: " + ", ".join(bad)) if bad else "all within 4 sigma + floor")
        if plot:
            _maybe_plot(result, path, path.with_suffix(".png"),
                        f"{path.name} ({name}): true Teff {truth['Teff']:.0f} K, fitted {fitted['Teff'][0]:.0f} K", verbose)
        if verbose:
            print()
    out.passed = not out.failures()
    if verbose:
        if out.passed:
            print(f"PASS: all {len(mocks)} mock stars recovered within 4 sigma + floor.")
        else:
            print("FAIL: " + "; ".join(f"{r['star']} {r['quantity']}" for r in out.failures()))
    return out


def _dr17_value(dr17, key):
    """DR17 ASPCAP value of a label or [X/H], on the same footing as the fit, or None."""
    fe, mh = dr17["fe_h"], dr17["m_h"]
    labels = {"Teff": dr17["teff"], "logg": dr17["logg"], "M": mh, "alpha": dr17["alpha_m"]}
    if key in labels:
        return labels[key]
    if key in ("C", "N"):
        return dr17[key.lower() + "_fe"] + fe - mh
    if key == "Fe":
        return fe
    col = key.lower() + "_fe"
    return dr17[col] + fe if col in dr17 else None


def check_real(model=None, *, plot=None, verbose=True, save_reference=None):
    """Fit one real APOGEE spectrum and compare the fit with the stored reference result for the same model.

    The star is 2M08512618+1153520, a red-clump giant in the open cluster M67 (SDSS DR17 apStar, S/N 790), shipped
    with aspcap together with its LSF table. The fit is blind. Every label and abundance must agree with the
    reference within the tolerances stored with it (15 K, 0.03 in log g, 0.03 dex for most elements); the reduced
    chi-square within 5%. DR17 ASPCAP values are returned and printed for context only. M67 has about solar
    metallicity, so [Fe/H] should be near 0.

    ``plot`` is a file name for a plot of the fit (needs matplotlib). ``save_reference`` (for maintainers, after a
    model change) writes this run as a new reference file at that path instead of comparing.
    """
    model = load_check_model(model)
    ref = json.loads(check_data(REFERENCE_NAME).read_text())
    with ExitStack() as stack:
        path = stack.enter_context(as_file(check_data(APSTAR_NAME)))
        if verbose:
            print(f"Model: {model.attrs.get('name', 'unnamed model')}. Star: {ref['star']} ({ref['description']})")
            print("Fitting (blind start) ...", flush=True)
        t0 = time.time()
        result = fit_apstar(model, path)
        if verbose:
            _report_fit(result, time.time() - t0)
        fitted = _fit_values(model, result)
        fitted["chi2"] = result.reduced_chi2
        if plot:
            _maybe_plot(result, path, plot, f"{ref['star']} (M67): Teff {fitted['Teff'][0]:.0f} K, "
                        f"logg {fitted['logg'][0]:.2f}, [Fe/H] {fitted['Fe'][0]:+.2f}", verbose)

    out = CheckResult("real", True, fits=[result], files=[ref["star"]])
    if save_reference:
        ref["model"], ref["result"] = model.attrs.get("name"), fitted
        Path(save_reference).write_text(json.dumps(ref, indent=1) + "\n")
        if verbose:
            print(f"Saved the reference to {save_reference}")
        return out
    if verbose and model.attrs.get("name") != ref["model"]:
        print(f"WARNING: the reference was made with {ref['model']}, not {model.attrs.get('name')}; "
              "differences are expected.")
    tol, table = ref["tolerance"], []
    for key in [*model.labels, *result.abundances]:
        value, error = fitted[key]
        expected = ref["result"][key][0]
        limit = tol.get(key, tol["default"])
        dr17 = _dr17_value(ref["dr17"], key)
        row = dict(star=ref["star"], quantity=key, value=value, error=error, expected=expected,
                   difference=value - expected, limit=limit, ok=bool(abs(value - expected) <= limit), dr17=dr17)
        out.rows.append(row)
        table.append([_NAMES.get(key, f"[{key}/H]"), _fmt(key, value), _fmt(key, error), _fmt(key, expected),
                      _fmt(key, value - expected), _fmt(key, limit), "ok" if row["ok"] else "FAIL", _fmt(key, dr17)])
    chi2_ref = ref["result"]["chi2"]
    out.rows.append(dict(star=ref["star"], quantity="chi2", value=fitted["chi2"], error=None, expected=chi2_ref,
                         difference=fitted["chi2"] - chi2_ref, limit=tol["chi2_fraction"] * chi2_ref,
                         ok=bool(abs(fitted["chi2"] / chi2_ref - 1) <= tol["chi2_fraction"]), dr17=None))
    out.passed = not out.failures()
    if verbose:
        print()
        _print_table(["quantity", "this run", "error", "reference", "difference", "tolerance", "", "DR17 ASPCAP"], table)
        print(f"\nreduced chi2: {fitted['chi2']:.2f} (reference {chi2_ref:.2f})  {'ok' if out.rows[-1]['ok'] else 'FAIL'}")
        print(f"[Fe/H] = {fitted['Fe'][0]:+.3f}; M67 is close to solar (DR17 ASPCAP {ref['dr17']['fe_h']:+.3f}).\n")
        if out.passed:
            print("PASS: the fit reproduces the reference result.")
        else:
            print("FAIL: " + ", ".join(r["quantity"] for r in out.failures()) + " differ from the reference by more "
                  "than the tolerance.")
    return out
