"""Test the fallback (one-sided) fill as it is really used: for 400 random real models per case, hide every
model at logg <= its own (or Teff <=, or [M/H] >=/<=) and predict it with local_linear. Report max |dT| etc."""
import sys
import numpy as np, pandas as pd
import marcs_interp_v2 as m
X, st = m.load(sys.argv[1], pd.read_csv(sys.argv[2])); known = st == 1
print('cube real', known.sum(), 'holes', (~known).sum(), 'of', known.size)
ind = np.indices(known.shape); rng = np.random.default_rng(3); core = slice(8, 44)
inner = np.zeros(known.shape, bool); inner[1:7, 1:5] = True
for name, ax, s in (('logg<=', 1, 1), ('Teff<=', 0, 1), ('[M/H]<=', 2, 1), ('[M/H]>=', 2, -1)):
    c = np.argwhere(inner & known); c = c[rng.choice(len(c), min(400, len(c)), replace=False)]
    T = []; N = []
    for h in c:
        k2 = known & ((ind[ax] * s) > h[ax] * s)
        if k2.sum() < 200: continue
        hole = np.zeros(known.shape, bool); hole[tuple(h)] = True
        # restrict to the neighbourhood for speed
        Y = m.local_linear(X, k2, hole)[tuple(h)]
        o = X[tuple(h)]
        T.append(np.abs(10**Y[core, 1] - 10**o[core, 1]).max()); N.append(np.abs(Y[core, 4] - o[core, 4]).max())
    print(name, 'n', len(T), 'max|dT| median/p90 %.0f/%.0f K' % tuple(np.percentile(T, [50, 90])), ' |dlogNe| %.3f/%.3f' % tuple(np.percentile(N, [50, 90])), flush=True)
