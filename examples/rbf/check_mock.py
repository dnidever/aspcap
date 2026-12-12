"""Check an aspcap installation on mock APOGEE spectra with known labels and abundances.

The script makes four mock stars (a red-clump giant, a metal-poor giant, a cool metal-rich giant and an M giant),
each with its own element abundance offsets. Each mock is the model spectrum at the true labels, put through the
APOGEE line-spread function of the M67 star in data/ (its apStar LSF table), multiplied by a smooth continuum and
given Gaussian noise at the requested S/N. The mocks are written as apStar-format FITS files (flux, error, pixel
flags and LSF table, with the true values in the header) and then fitted blind, exactly as a real apStar file.

Because the mocks are made with the same model that fits them, this tests the installation and the fitting (the
LSF, continuum, blind start and minimizer), not the accuracy of the synthetic spectra. The check PASSES when every
fitted label and abundance is within 4 sigma of the truth, plus a small floor.

Usage:
    python check_mock.py --model /path/to/hge-rbf-v0.3 [--snr 100] [--outdir mock-check] [--plot]

Takes about 3 minutes, most of it to compute the start library once.
"""

import argparse
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from check_common import APSTAR, load_model, plot_fit, print_table

# (name, [C/M], [N/M], [alpha/M], [M/H], logg, Teff)
STARS = [
    ("red-clump giant", -0.10, 0.30, 0.00, 0.00, 2.50, 4750.0),
    ("metal-poor giant", -0.30, 0.50, 0.30, -1.20, 1.30, 4300.0),
    ("cool metal-rich giant", -0.15, 0.35, 0.05, 0.25, 1.00, 3800.0),
    ("M giant", -0.10, 0.30, 0.00, 0.00, 0.30, 3300.0),
]
FLOOR = {"Teff": 20.0, "logg": 0.04, "default": 0.03}
NAMES = {"C": "[C/M]", "N": "[N/M]", "alpha": "[alpha/M]", "M": "[M/H]", "logg": "logg", "Teff": "Teff"}


def make_mock(model, matrix, covered, wave, labels, offsets, snr, rng):
    """Mock apStar flux and error: model through the LSF, times a smooth continuum, plus noise."""
    normalized = matrix @ model.evaluate(labels, offsets)
    phase = rng.uniform(0, 2 * np.pi, 3)
    x = (wave - 16000.0) / 900.0
    continuum = 2000.0 * (1 + 0.12 * np.sin(1.5 * x + phase[0]) + 0.05 * np.sin(4 * x + phase[1])
                          + 0.02 * np.sin(9 * x + phase[2]))
    flux = normalized * continuum
    error = np.abs(flux) / snr if snr > 0 else 1e-3 * continuum
    if snr > 0:
        flux = flux + rng.normal(size=flux.size) * error
    flags = np.where(covered, 0, 1).astype(np.int64)  # bit 0 (BADPIX) where the LSF does not reach
    flux[~covered], error[~covered] = 0.0, 1e10
    return flux, error, flags


def write_apstar(path, flux, error, flags, truth):
    """Copy the template apStar's headers and LSF table; replace the spectrum and record the truth."""
    from astropy.io import fits

    with fits.open(APSTAR) as t:
        primary = fits.PrimaryHDU(header=t[0].header.copy())
        primary.header["MOCK"] = (True, "aspcap check_mock.py mock spectrum")
        for key, value in truth.items():
            primary.header["HIERARCH TRUE " + key] = value
        hdus = [primary] + [fits.ImageHDU(a, header=t[i].header.copy()) for i, a in zip((1, 2, 3), (flux, error, flags))]
        hdus.append(fits.BinTableHDU(t["LSF TABLE"].data.copy(), header=t["LSF TABLE"].header.copy(), name="LSF TABLE"))
        fits.HDUList(hdus).writeto(path, overwrite=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--model", help="model directory (default: $ASPCAP_RBF_MODEL)")
    parser.add_argument("--snr", type=float, default=100.0, help="S/N per pixel (0: no noise); default 100")
    parser.add_argument("--seed", type=int, default=1, help="random seed for abundances, continuum and noise")
    parser.add_argument("--outdir", default="mock-check", help="where the mock apStar files go")
    parser.add_argument("--plot", action="store_true", help="save a plot of each fit in outdir (needs matplotlib)")
    args = parser.parse_args()

    from aspcap.rbf import absolute_abundances, apstar_matrix, fit_apstar

    model = load_model(args.model)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    matrix, wave, _, covered = apstar_matrix(model, APSTAR)

    files = []
    for k, (name, *labels) in enumerate(STARS):
        labels = np.array(labels)
        offsets = np.round(rng.uniform(-0.2, 0.2, len(model.elements)), 2)
        truth = dict(zip(model.labels, labels))
        exact = SimpleNamespace(labels=labels, offsets=offsets, covariance=np.zeros((labels.size + offsets.size,) * 2))
        truth.update({el: float(v) for el, (v, _) in absolute_abundances(model, exact).items()})
        flux, error, flags = make_mock(model, matrix, covered, wave, labels, offsets, args.snr, rng)
        path = outdir / f"apStar-mock{k + 1}.fits"
        write_apstar(path, flux, error, flags, truth)
        files.append((name, path, truth))
    print(f"Wrote {len(files)} mock apStar files to {outdir}/ (S/N {args.snr:g}); true values are in their headers.\n")

    failed = []
    for name, path, truth in files:
        print(f"== {path.name}: {name}. Fitting (blind start) ...", flush=True)
        t0 = time.time()
        r = fit_apstar(model, path)
        print(f"Done in {time.time() - t0:.0f} s: reduced chi2 {r.reduced_chi2:.2f}, converged {r.converged}, "
              f"parameters at a bound: {', '.join(r.at_bound) or 'none'}")
        fit = {k: (v, e) for k, v, e in zip(model.labels, r.labels, r.label_errors)}
        fit.update(r.abundances)
        rows, bad = [], []
        for key, true in truth.items():
            value, error = fit[key]
            limit = 4 * error + FLOOR.get(key, FLOOR["default"])
            ok = abs(value - true) <= limit
            if not ok:
                bad.append(key)
            fmt = "%.0f" if key == "Teff" else "%.3f"
            rows.append([NAMES.get(key, f"[{key}/H]"), fmt % true, fmt % value, fmt % (value - true), fmt % error,
                         "%.1f" % ((value - true) / error) if error > 0 else "", "ok" if ok else "FAIL"])
        print_table(["quantity", "true", "fitted", "difference", "error", "pull", ""], rows)
        print(("FAIL: " + ", ".join(bad)) if bad else "all within 4 sigma + floor", "\n")
        failed += [f"{path.name} {b}" for b in bad]
        if args.plot:
            from aspcap.readers import read_apstar
            plot_fit(r, np.asarray(read_apstar(path).flux, float), path.with_suffix(".png"),
                     f"{path.name} ({name}): true Teff {truth['Teff']:.0f}, fitted {r.labels[-1]:.0f} K")

    if failed:
        print(f"FAIL: {len(failed)} values off: {'; '.join(failed)}")
        return 1
    print(f"PASS: all {len(files)} mock stars recovered within 4 sigma + floor.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
