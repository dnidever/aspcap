"""Leave-out check of the hole filling: hide 600 random real models in Teff 3000-3500 / logg 0-1.5,
refill, and compare with the real model (T and log Pe-proxy log Ne at lgTauR in the line-forming layers)."""
import sys
import numpy as np
import pandas as pd
import marcs_interp as m

root, bad_csv = sys.argv[1:3]
X, status = m.load(root, pd.read_csv(bad_csv))
rng = np.random.default_rng(3)
inner = np.zeros(status.shape, bool); inner[1:7, 1:5] = True
cand = np.argwhere(inner & (status == 1))
hide = cand[rng.choice(len(cand), 600, replace=False)]
st2 = status.copy(); st2[tuple(hide.T)] = 2
Xf, lvl = m.fill(X, st2)
core = slice(8, 44)   # depth points ~ lgTauR -3 .. +0.5 of the 56-point MARCS grid
for L in (1, 2, 3):
    s = lvl[tuple(hide.T)] == L
    if not s.any():
        continue
    d = Xf[tuple(hide[s].T)] - X[tuple(hide[s].T)]
    dT = np.abs(10 ** (Xf[tuple(hide[s].T)][:, core, 1]) - 10 ** (X[tuple(hide[s].T)][:, core, 1])).max(1)
    dNe = np.abs(d[:, core, 4]).max(1); dRho = np.abs(d[:, core, 2]).max(1)
    print(f'level {L}: n={s.sum()}  max|dT| core median {np.median(dT):.0f} K p90 {np.percentile(dT,90):.0f} K;'
          f' |dlogNe| median {np.median(dNe):.3f} p90 {np.percentile(dNe,90):.3f}; |dlogrho| median {np.median(dRho):.3f} p90 {np.percentile(dRho,90):.3f}')
