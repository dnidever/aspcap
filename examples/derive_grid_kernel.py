"""Derive residual smoothing for a Gaussian grid on an apStar wavelength array."""

import argparse
from pathlib import Path
import numpy as np
from aspcap.lsf import from_apstar

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("apstar")
p.add_argument(
    "--resolving-power",
    required=True,
    type=float,
    help="Actual Gaussian preconvolution FWHM resolving power of the grid",
)
p.add_argument("--row", type=int, default=0, help="Actual apStar flux row being fitted")
p.add_argument("--output", required=True, help="Output .npz archive")
p.add_argument("--stride", type=int, default=64)
p.add_argument("--max-error", type=float, default=0.01)
p.add_argument("--nonnegative", action="store_true")
p.add_argument(
    "--ferre-output", help="Optional LSF=12 file; also writes a required valid-row mask"
)
p.add_argument("--plot", action="store_true", help="Save a PDF diagnostic (requires matplotlib)")
a = p.parse_args()
if Path(a.output).suffix != ".npz":
    p.error("--output must end in .npz")
k, wave = from_apstar(
    a.apstar,
    resolving_power=a.resolving_power,
    row=a.row,
    stride=a.stride,
    max_error=a.max_error,
    nonnegative=a.nonnegative,
)
k.save(a.output)
if a.plot:
    k.plot(Path(a.output).with_suffix(".pdf"))
np.save(Path(a.output).with_suffix(".wavelength.npy"), wave)
np.save(Path(a.output).with_suffix(".valid.npy"), k.valid)
print(
    f"{k.valid.sum()}/{len(k.valid)} pixels matched; exclude all other pixels from fitting"
)
if a.ferre_output:
    print(k.write_ferre(a.ferre_output, allow_invalid=True))
    np.save(str(a.ferre_output) + ".valid.npy", k.valid)
print(
    "Only use with the exact saved wavelength array and declared Gaussian preconvolution."
)
