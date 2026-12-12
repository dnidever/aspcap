"""Shared pieces of check_mock.py and check_real.py: loading the model, printing tables, plotting fits."""

import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
APSTAR = DATA / "apStar-dr17-2M08512618+1153520-row0-lsf.fits"
MODEL_ID = "hge-rbf-v0.3"


def load_model(path=None):
    """The RBF model: ``--model`` directory, else ``$ASPCAP_RBF_MODEL``, else a download of the released model."""
    from aspcap.rbf import SpectralModel, fetch_model, released_models

    path = path or os.environ.get("ASPCAP_RBF_MODEL")
    if path:
        path = Path(path).expanduser()
        if not (path / "model.json").exists():
            raise SystemExit(f"{path} is not a model directory (no model.json)")
        model = SpectralModel.load(path)
        lib = path / "start_library.csv"
        model.start_labels = np.loadtxt(lib, delimiter=",") if lib.exists() else None
    elif any(e["id"] == MODEL_ID for e in released_models()):
        model = fetch_model(MODEL_ID)
    else:
        raise SystemExit(
            f"Give the {MODEL_ID} model directory with --model (or set ASPCAP_RBF_MODEL).\n"
            f"It is the folder {MODEL_ID}/ in the aspcap_data Google Drive folder (about 1.6 GB)."
        )
    name = model.attrs.get("name", "unnamed model")
    print(f"Model: {name}, labels {', '.join(model.labels)}; {len(model.elements)} elements", flush=True)
    return model


def print_table(header, rows):
    """Plain fixed-width table. ``rows`` hold strings."""
    widths = [max(len(str(r[i])) for r in [header, *rows]) for i in range(len(header))]
    line = lambda r: "  ".join(str(v).rjust(w) for v, w in zip(r, widths))
    print(line(header))
    print("  ".join("-" * w for w in widths))
    for r in rows:
        print(line(r))


def plot_fit(result, flux, path, title):
    """Data and best-fit model for each chip, with residuals. Needs matplotlib (the ``plotting`` extra)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("Plotting needs matplotlib (pip install 'aspcap[plotting]'); skipped.")
        return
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
    print(f"Plot: {path}")
