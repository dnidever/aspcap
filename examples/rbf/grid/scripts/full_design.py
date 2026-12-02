"""Stage 1 of the full HGE grid: 20,000 core nodes + 2,000 held-out, uniform (Sobol / random) over the Teff-logg
footprint of the DR17 cool-giant grid (cells with all four corners covered), full chemistry ranges with [C/M] <= [a/M]
(C/O <= 0.54; David 2026-11-30).
usage: full_design.py <out dir> <node-density-map/axes.json>"""
import json, sys, itertools
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import qmc
O = Path(sys.argv[1]); (O / 'design').mkdir(parents=True, exist_ok=True)
A = json.load(open(sys.argv[2])); cov = np.array(A['teff_logg_coverage']); ax = {a['label']: np.array(a['values']) for a in A['axes']}
T, G = ax['TEFF'], ax['LOGG']
LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']; LO = np.array([-1.5, -.5, -.75, -2.5, G[0], T[0]]); HI = np.array([1., 2., 1., 1., G[-1], T[-1]])
cells = [(T[j], T[j + 1], G[i], G[i + 1]) for i in range(len(G) - 1) for j in range(len(T) - 1) if cov[i:i + 2, j:j + 2].min() == 1]
def infoot(x):
    t, g = x[:, 5], x[:, 4]; ok = np.zeros(len(x), bool)
    for a, b, c, d in cells: ok |= (t >= a) & (t <= b) & (g >= c) & (g <= d)
    return ok
def take(gen, n):
    out = np.zeros((0, 6))
    while len(out) < n: x = LO + gen(65536) * (HI - LO); out = np.vstack([out, x[infoot(x) & (x[:, 0] <= x[:, 2])]])
    return out[:n]
sob = qmc.Sobol(6, scramble=True, seed=20261201); core = take(sob.random, 20000); r = np.random.default_rng(99); test = take(lambda n: r.random((n, 6)), 2000)
N = pd.DataFrame(np.vstack([core, test]), columns=LAB); N['set'] = ['core'] * 20000 + ['test'] * 2000; N['node'] = np.arange(len(N))
N.to_csv(O / 'design/nodes.csv', index=False, float_format='%.5f')
J = pd.DataFrame(dict(job=np.arange(len(N)), node=np.arange(len(N)), kind=N['set'], offsets='')); J.to_csv(O / 'design/jobs.csv', index=False)
d = N.C - N.alpha; print('cells', len(cells), 'nodes', len(N), 'd<=0 %.2f  0<d<0.5 %.2f  d>=0.5 %.2f' % ((d <= 0).mean(), ((d > 0) & (d < .5)).mean(), (d >= .5).mean())); print(N[LAB].describe().loc[['min', 'max']])
