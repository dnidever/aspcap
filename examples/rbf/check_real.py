"""Check an aspcap installation on one real APOGEE spectrum: a DR17 red-clump giant in M67.

The same check as ``aspcap check real``; see :func:`aspcap.rbf.check_real` and docs/checks.rst.

Usage:
    python check_real.py --model /path/to/hge-rbf-v0.3 [--plot m67_fit.png]
"""

import argparse
import sys

from aspcap.rbf import check_real

parser = argparse.ArgumentParser(description="Fit a DR17 M67 giant and compare with the reference fit.")
parser.add_argument("--model", help="model directory (default: $ASPCAP_RBF_MODEL)")
parser.add_argument("--plot", help="save a plot of the fit to this file (needs matplotlib)")
args = parser.parse_args()

result = check_real(args.model, plot=args.plot)
sys.exit(0 if result.passed else 1)
