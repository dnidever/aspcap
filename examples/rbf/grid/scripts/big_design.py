"""Stage 3a nodes for the 300k grid: d = [C/M]-[a/M] > 0 (C/O > 0.54). 15,000 core (10k uniform in d>0, 5k with d in (0,0.6)) + 2,000 random test.
usage: big_design.py <out dir> <axes.json>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import qmc
src = Path(__file__).with_name('full_design.py').read_text(); src = src[:src.index('sob = ')]
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]; exec(src)
def take(gen, n, dmin, dmax):
    out = np.zeros((0, 6))
    while len(out) < n:
        x = LO + gen(65536) * (HI - LO); d = x[:, 0] - x[:, 2]; out = np.vstack([out, x[infoot(x) & (d > dmin) & (d <= dmax)]])
    return out[:n]
a = take(qmc.Sobol(6, scramble=True, seed=31).random, 10000, 0, 9); b = take(qmc.Sobol(6, scramble=True, seed=32).random, 5000, 0, .6); r = np.random.default_rng(33); t = take(lambda n: r.random((n, 6)), 2000, 0, 9)
N = pd.DataFrame(np.vstack([a, b, t]), columns=LAB); N['set'] = ['core'] * 15000 + ['test'] * 2000; N['node'] = np.arange(len(N)); N.to_csv(O / 'design/nodes.csv', index=False, float_format='%.5f')
pd.DataFrame(dict(job=np.arange(len(N)), node=np.arange(len(N)), kind=N['set'], offsets='')).to_csv(O / 'design/jobs.csv', index=False)
print(len(N), 'd range', (N.C - N.alpha).min(), (N.C - N.alpha).max())
