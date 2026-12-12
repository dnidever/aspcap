"""Check an aspcap installation on mock APOGEE spectra with known labels and abundances.

The same check as ``aspcap check mock``; see :func:`aspcap.rbf.check_mock` and docs/checks.rst.

Usage:
    python check_mock.py --model /path/to/hge-rbf-v0.3 [--snr 100] [--outdir mock-check] [--plot]
"""

import argparse
import sys

from aspcap.rbf import check_mock

parser = argparse.ArgumentParser(description="Fit mock apStar spectra with known labels and abundances.")
parser.add_argument("--model", help="model directory (default: $ASPCAP_RBF_MODEL)")
parser.add_argument("--snr", type=float, default=100.0, help="S/N per pixel (0: no noise), default 100")
parser.add_argument("--seed", type=int, default=1, help="random seed, default 1")
parser.add_argument("--outdir", default="mock-check", help="for the mock apStar files")
parser.add_argument("--plot", action="store_true", help="save a PNG of each fit next to its mock file")
args = parser.parse_args()

result = check_mock(args.model, snr=args.snr, seed=args.seed, outdir=args.outdir, plot=args.plot)
sys.exit(0 if result.passed else 1)
