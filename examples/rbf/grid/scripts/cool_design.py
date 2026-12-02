"""Cool extension (runs40/full4a): Teff 2800-3050 K (overlaps the old edge), logg -0.5..1.0, full chemistry. 16,000 core with d<=0, 4,000 with d>0, plus
1,500 random test points (1,200 / 300). Labels normalized later with the old LO/HI, so these nodes have normalized Teff < 0. usage: cool_design.py <out>"""
import sys; from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import qmc
O = Path(sys.argv[1]); (O / 'design').mkdir(parents=True, exist_ok=True); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']; LO = np.array([-1.5, -.5, -.75, -2.5, -.5, 2800.]); HI = np.array([1., 2., 1., 1., 1., 3050.])
def take(gen, n, pos):
    out = np.zeros((0, 6))
    while len(out) < n: x = LO + gen(16384) * (HI - LO); d = x[:, 0] - x[:, 2]; out = np.vstack([out, x[(d > 0) if pos else (d <= 0)]])
    return out[:n]
r = np.random.default_rng(41); a = take(qmc.Sobol(6, scramble=True, seed=41).random, 16000, False); b = take(qmc.Sobol(6, scramble=True, seed=42).random, 4000, True); t = np.vstack([take(lambda n: r.random((n, 6)), 1200, False), take(lambda n: r.random((n, 6)), 300, True)])
N = pd.DataFrame(np.vstack([a, b, t]), columns=LAB); N['set'] = ['core'] * 20000 + ['test'] * 1500; N['node'] = np.arange(len(N)); N.to_csv(O / 'design/nodes.csv', index=False, float_format='%.5f'); pd.DataFrame(dict(job=np.arange(len(N)), node=np.arange(len(N)), kind=N['set'], offsets='')).to_csv(O / 'design/jobs.csv', index=False); print(len(N))
