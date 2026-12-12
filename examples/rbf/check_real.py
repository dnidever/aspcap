"""Check an aspcap installation on one real APOGEE spectrum: a red-clump giant in the open cluster M67.

The star is 2M08512618+1153520 (DR17 apStar, S/N 790, Teff about 4750 K). The file in data/ holds the combined
spectrum (row 0) and its LSF table, which sets the line-spread function used in the fit. The fit is blind: no
starting guess is given.

The check compares this run with the reference result for the same model, saved in data/m67-check-reference.json.
It PASSES when every label and abundance agrees within the tolerances listed there. DR17 ASPCAP values are shown for
context only; they come from a different pipeline and grid, so they are not part of the pass/fail test. M67 has
about solar metallicity, so [Fe/H] should come out near 0.

Usage:
    python check_real.py --model /path/to/hge-rbf-v0.3 [--plot m67_fit.png]

Takes about 2 minutes, most of it to compute the start library once.
"""

import argparse
import json
import sys
import time

import numpy as np

from check_common import APSTAR, DATA, load_model, plot_fit, print_table

REFERENCE = DATA / "m67-check-reference.json"
NAMES = {"C": "[C/M]", "N": "[N/M]", "alpha": "[alpha/M]", "M": "[M/H]", "logg": "logg", "Teff": "Teff"}


def dr17_value(dr17, key):
    """DR17 ASPCAP value of a label or [X/H] on the same footing as the fit, or None."""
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


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--model", help="model directory (default: $ASPCAP_RBF_MODEL)")
    parser.add_argument("--plot", help="save a plot of the fit (PNG or PDF; needs matplotlib)")
    parser.add_argument("--save-reference", action="store_true", help="maintainers: store this run as the reference")
    args = parser.parse_args()

    from aspcap.rbf import fit_apstar

    model = load_model(args.model)
    ref = json.loads(REFERENCE.read_text())
    print(f"Star: {ref['star']} ({ref['description']})")
    print("Fitting (blind start) ...", flush=True)
    t0 = time.time()
    r = fit_apstar(model, APSTAR)
    print(f"Done in {time.time() - t0:.0f} s: reduced chi2 {r.reduced_chi2:.2f}, converged {r.converged}, "
          f"parameters at a bound: {', '.join(r.at_bound) or 'none'}\n")

    run = {"chi2": r.reduced_chi2}
    run.update({k: (float(v), float(e)) for k, v, e in zip(model.labels, r.labels, r.label_errors)})
    run.update({el: (float(v), float(e)) for el, (v, e) in r.abundances.items()})

    if args.save_reference:
        ref["model"] = model.attrs.get("name")
        ref["result"] = run
        REFERENCE.write_text(json.dumps(ref, indent=1) + "\n")
        print(f"Saved the reference to {REFERENCE}")
        return 0

    if model.attrs.get("name") != ref["model"]:
        print(f"WARNING: the reference was made with {ref['model']}, not {model.attrs.get('name')}; "
              "differences are expected.\n")
    tol = ref["tolerance"]
    rows, failed = [], []
    for key in [*model.labels, *r.abundances]:
        value, error = run[key]
        refval = ref["result"][key][0]
        limit = tol.get(key, tol["default"])
        ok = abs(value - refval) <= limit
        if not ok:
            failed.append(key)
        fmt = "%.0f" if key == "Teff" else "%.3f"
        d17 = dr17_value(ref["dr17"], key)
        rows.append([NAMES.get(key, f"[{key}/H]"), fmt % value, fmt % error, fmt % refval, fmt % (value - refval),
                     fmt % limit, "ok" if ok else "FAIL", "" if d17 is None else fmt % d17])
    print_table(["quantity", "this run", "error", "reference", "difference", "tolerance", "", "DR17 ASPCAP"], rows)

    chi2_ok = abs(run["chi2"] / ref["result"]["chi2"] - 1) <= tol["chi2_fraction"]
    if not chi2_ok:
        failed.append("chi2")
    print(f"\nreduced chi2: {run['chi2']:.2f} (reference {ref['result']['chi2']:.2f})  {'ok' if chi2_ok else 'FAIL'}")
    fe = run["Fe"][0]
    print(f"[Fe/H] = {fe:+.3f}; M67 is close to solar (DR17 ASPCAP {ref['dr17']['fe_h']:+.3f}).")
    if args.plot:
        from aspcap.readers import read_apstar
        plot_fit(r, np.asarray(read_apstar(APSTAR).flux, float), args.plot,
                 f"{ref['star']} (M67): Teff {run['Teff'][0]:.0f} K, logg {run['logg'][0]:.2f}, [Fe/H] {fe:+.2f}")
    if failed:
        print(f"\nFAIL: {', '.join(failed)} differ from the reference by more than the tolerance.")
        return 1
    print("\nPASS: the fit reproduces the reference result.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
