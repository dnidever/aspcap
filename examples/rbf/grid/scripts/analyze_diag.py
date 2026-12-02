"""Split the all-element response error at 10 test nodes, and test RBF core + responses end to end at all 50.
Exact split: total = (interp - true R,Q) [node sparsity] + (true R,Q - sum of exact singles) [truncation]
                     + (sum of exact singles - truth) [cross-talk]
usage: python analyze_diag.py <merged pilot dir> <diag merged dir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.interpolate import RBFInterpolator
P, Q = Path(sys.argv[1]), Path(sys.argv[2])
D = json.loads((P / 'design/design.json').read_text()); E, LAB, h = D['elements'], D['labels'], D['h']
LO, HI = np.array(D['lo']), np.array(D['hi'])
J = pd.read_csv(P / 'design/jobs.csv', keep_default_na=False); N = pd.read_csv(P / 'design/nodes.csv').set_index('node')
K = pd.read_csv(Q / 'design/jobs.csv', keep_default_na=False)
S = lambda d, j: np.load(d / 'spectra' / f'{j:05d}.npy')[0].astype(float)
X = lambda n: (N.loc[n, LAB].values.astype(float) - LO) / (HI - LO)
key = {(r.node, r.kind, r.offsets): r.job for r in J.itertuples()}
base = lambda n: S(P, key[(n, N.loc[n, 'set'], '')])
R, Qd = [], []
for n in D['resp_nodes']:
    f0 = base(n); p = [S(P, key[(n, 'resp', json.dumps({e: s * h}))]) for e in E for s in (-1, 1)]
    p = np.array(p).reshape(len(E), 2, -1)
    R.append((p[:, 1] - p[:, 0]) / (2 * h)); Qd.append((p[:, 1] + p[:, 0] - 2 * f0) / h ** 2)
R, Qd = np.array(R), np.array(Qd); Xr = np.array([X(n) for n in D['resp_nodes']])
resp = RBFInterpolator(Xr, np.concatenate([R, Qd], 1).reshape(len(R), -1), kernel='thin_plate_spline', degree=1)
core = J[J.kind.isin(['coreA', 'coreB'])]
core = core[[(P / 'spectra' / f'{j:05d}.npy').exists() for j in core.job]]
rbf = RBFInterpolator(np.array([X(n) for n in core.node]), np.array([S(P, j) for j in core.job]), kernel='cubic', degree=2)
m = lambda e: np.abs(e).max()
r = lambda e: np.sqrt((e ** 2).mean())
rows, e2e = [], []
for t in J[J.kind == 'rtest'].itertuples():
    n, off = t.node, json.loads(t.offsets); tr = S(P, t.job); f0 = base(n)
    o = np.array([off[e] for e in E]); pr = resp(X(n)[None])[0].reshape(2 * len(E), -1)
    dm = o @ pr[:len(E)] + 0.5 * o ** 2 @ pr[len(E):]
    fc = rbf(X(n)[None])[0]
    e2e.append(dict(node=n, full_max=m(fc + dm - tr), full_rms=r(fc + dm - tr), corr_max=m(fc - f0), corr_rms=r(fc - f0),
                    resp_max=m(f0 + dm - tr), resp_rms=r(f0 + dm - tr)))
    k = K[K.node == n]
    if not len(k):
        continue
    js = {(r_.kind, r_.offsets): r_.job for r_ in k.itertuples()}
    sg = lambda kind, d: S(Q, js[(kind, json.dumps(d))])
    M2, M3 = f0.copy(), f0.copy()
    for i, e in enumerate(E):
        p, q = sg('diag_h', {e: h}), sg('diag_h', {e: -h})
        M2 += o[i] * (p - q) / (2 * h) + 0.5 * o[i] ** 2 * (p + q - 2 * f0) / h ** 2
        M3 += sg('diag_off', {e: off[e]}) - f0
    M1 = f0 + dm
    sp = dict(node=n, total=M1 - tr, nodes=M1 - M2, trunc=M2 - M3, cross=M3 - tr, node_plus_trunc=M1 - M3)
    row = dict(node=n, signal_max=m(tr - f0), signal_rms=r(tr - f0))
    ip = np.argmax(np.abs(sp['total']))
    for c in ('total', 'nodes', 'trunc', 'cross'):
        row.update({c + '_max': m(sp[c]), c + '_rms': r(sp[c]), c + '_at_worst_px': abs(sp[c][ip])})
    rows.append(row)
d, e = pd.DataFrame(rows), pd.DataFrame(e2e)
d.to_csv(P / 'results/diag_split.csv', index=False, float_format='%.5g'); e.to_csv(P / 'results/end_to_end.csv', index=False, float_format='%.5g')
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print('n nodes', len(d)); print(d.drop(columns='node').describe().loc[['mean', '50%', 'max']].T.round(5).to_string())
print('end to end n', len(e)); print(e.drop(columns='node').describe(percentiles=[.5, .9]).loc[['50%', '90%', 'max']].T.round(5).to_string())
print('frac full_max<1%%: %.2f' % (e.full_max < .01).mean(), 'rms<0.5%%: %.2f' % (e.full_rms < .005).mean())
