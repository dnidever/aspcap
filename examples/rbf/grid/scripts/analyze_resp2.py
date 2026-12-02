"""Response error at the 50 all-element test points vs number/placement of response nodes (true core spectrum).
usage: python analyze_resp2.py <merged pilot dir> <resp2 merged dir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.interpolate import RBFInterpolator
P, Q = Path(sys.argv[1]), Path(sys.argv[2])
D = json.loads((Q / 'design/design.json').read_text()); E, LAB, h = D['elements'], D['labels'], D['h']
LO, HI = np.array(D['lo']), np.array(D['hi'])
J = pd.read_csv(P / 'design/jobs.csv', keep_default_na=False); K = pd.read_csv(Q / 'design/jobs.csv', keep_default_na=False)
N = pd.read_csv(P / 'design/nodes.csv').set_index('node')
S = lambda d, j: np.load(d / 'spectra' / f'{j:05d}.npy')[0].astype(np.float32)
X = lambda n: (N.loc[n, LAB].values.astype(float) - LO) / (HI - LO)
kj = {(r.node, r.kind, r.offsets): r.job for r in J.itertuples()}; kk = {(r.node, r.kind, r.offsets): r.job for r in K.itertuples()}
base = lambda n: S(P, kj[(n, N.loc[n, 'set'], '')])
def rq(n, d, key):
    f0 = base(n); a = np.array([S(d, key[(n, 'resp', json.dumps({e: s * h}))]) for e in E for s in (-1, 1)]).reshape(len(E), 2, -1)
    return np.concatenate([(a[:, 1] - a[:, 0]) / (2 * h), (a[:, 1] + a[:, 0] - 2 * f0) / h ** 2])
old, new = D['resp_nodes'], D['resp2_nodes']
Z = {n: rq(n, P, kj) for n in old}; Z.update({n: rq(n, Q, kk) for n in new})
sets = {'old150': old, 'new150': new, 'old75+new75': old[:75] + new[:75], 'all300': old + new}
T = J[J.kind == 'rtest']; out = []
edge = {n: np.minimum(X(n), 1 - X(n)).min() for n in T.node}
for name, ns in sets.items():
  Xa = np.array([X(n) for n in ns]); Y = np.array([Z[n] for n in ns]).reshape(len(ns), -1)
  for kern, deg in (('thin_plate_spline', 1), ('cubic', 2)):
    if len(ns) <= 28: continue
    rb = RBFInterpolator(Xa, Y, kernel=kern, degree=deg)
    for t in T.itertuples():
        off = json.loads(t.offsets); o = np.array([off[e] for e in E]); f0 = base(t.node)
        p = rb(X(t.node)[None])[0].reshape(2 * len(E), -1)
        e = f0 + o @ p[:len(E)] + 0.5 * o ** 2 @ p[len(E):] - S(P, t.job)
        out.append(dict(nodes=name, kern=kern, node=t.node, edge=edge[t.node], max=np.abs(e).max(), rms=np.sqrt((e ** 2).mean())))
d = pd.DataFrame(out); d.to_csv(P / 'results/resp2_errors.csv', index=False, float_format='%.5g')
for (a, k), g in d.groupby(['nodes', 'kern'], sort=False):
    i = g[g.edge >= .05]
    print(f'{a:13s} {k:18s} max med {np.median(g["max"]):.4f} p90 {g["max"].quantile(.9):.4f} <1% {(g["max"]<.01).mean():.2f} | rms med {g.rms.median():.5f} p90 {g.rms.quantile(.9):.5f} | edge>=5%: n={len(i)} max med {i["max"].median():.4f} <1% {(i["max"]<.01).mean():.2f}')
