"""Tune axis scales (responses: 5-fold CV on the 300 response nodes; core: 5-fold CV on core nodes), then score ONCE on
100 fresh all-element points (and the older 50 for reference). Combination is flux*exp(sum u) for log responses."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.interpolate import RBFInterpolator
R = Path('/data0/dnidever/hge-synspec'); P, Q, FR = R / 'pilot-8k-lowco-merged', R / 'pilot-8k-lowco-resp2-merged', R / 'pilot-8k-lowco-fresh'
D = json.loads((Q / 'design/design.json').read_text()); E, LAB, h = D['elements'], D['labels'], D['h']
LO, HI = np.array(D['lo']), np.array(D['hi']); N = pd.read_csv(P / 'design/nodes.csv').set_index('node')
J = pd.read_csv(P / 'design/jobs.csv', keep_default_na=False); kj = {(r.node, r.kind, r.offsets): r.job for r in J.itertuples()}
S = lambda d, j: np.load(d / 'spectra' / f'{j:05d}.npy')[0].astype(np.float32)
X_ = lambda n: (N.loc[n, LAB].values.astype(float) - LO) / (HI - LO)
z = np.load(P / 'results/resp300.npz'); Xr, F0r, A = z['X'], z['F0'], z['A']; ne, npx = len(E), F0r.shape[1]
lg = np.log(np.maximum(A, 1e-3)); l0 = np.log(np.maximum(F0r, 1e-3))
Yl = np.concatenate([(lg[:, :, 1] - lg[:, :, 0]) / (2 * h), (lg[:, :, 1] + lg[:, :, 0] - 2 * l0[:, None]) / h ** 2], 1)
Yf = np.concatenate([(A[:, :, 1] - A[:, :, 0]) / (2 * h), (A[:, :, 1] + A[:, :, 0] - 2 * F0r[:, None]) / h ** 2], 1)
fold = np.random.default_rng(0).permutation(len(Xr)) % 5
sub = slice(0, None, 4)          # every 4th pixel while tuning (pixels are oversampled ~ 2-3x)
def rcv(s, kern, deg):
    Y = Yl[:, :, sub].reshape(len(Xr), -1); ms = []
    for f in range(5):
        tr, te = fold != f, np.flatnonzero(fold == f); p = RBFInterpolator(Xr[tr] * s, Y[tr], kernel=kern, degree=deg)(Xr[te] * s).reshape(len(te), 2 * ne, -1)
        for k, i in enumerate(te):
            u, v = p[k], Yl[i][:, sub]; e = l0[i, sub] + (u[:ne] - v[:ne]) * .4 + .5 * (u[ne:] - v[ne:]) * .16 - l0[i, sub]
            ms.append(np.abs(e).max(1))
    return np.median(ms)
def descend(fn, s, mult=(.6, .8, 1.25, 1.6), it=3):
    b = fn(s)
    for _ in range(it):
        b0 = b
        for ax in range(6):
            for m in mult:
                t = s.copy(); t[ax] *= m; v = fn(t)
                if v < b * .998: b, s = v, t
        if b > b0 * .995: break
    return s, b
sr = {}
for kern, deg in (('thin_plate_spline', 1), ('cubic', 2)):
    s, b = descend(lambda q: rcv(q, kern, deg), np.array([.7, .24, .7, 2., .5, .35])); sr[kern] = s; print('resp', kern, dict(zip(LAB, s.round(2))), 'CV log-flux max at 0.4 dex: iso %.5f tuned %.5f' % (rcv(np.ones(6), kern, deg), b), flush=True)
core = J[J.kind.isin(['coreA', 'coreB'])]; core = core[[(P / 'spectra' / f'{j:05d}.npy').exists() for j in core.job]]
Xc = np.array([X_(n) for n in core.node]); Fc = np.log(np.maximum(np.array([S(P, j) for j in core.job]), 1e-3))
cf = np.random.default_rng(1).permutation(len(Xc)) % 5
def ccv(s, kern='cubic', deg=2, ks=(0,)):
    e = []
    for f in ks:
        tr, te = cf != f, cf == f
        p = RBFInterpolator(Xc[tr] * s, Fc[tr][:, ::8], kernel=kern, degree=deg)(Xc[te] * s); d = np.abs(np.exp(p) - np.exp(Fc[te][:, ::8]))
        e.append(d.max(1))
    return np.median(np.concatenate(e))
sc, b = descend(ccv, np.ones(6), mult=(.5, .7, 1.4, 2.), it=2)
print('core scales', dict(zip(LAB, sc.round(2))), 'CV median max: iso %.5f tuned %.5f' % (ccv(np.ones(6)), b), flush=True)
json.dump(dict(resp_scales={k: v.tolist() for k, v in sr.items()}, core_scales=sc.tolist(), labels=LAB), open(P / 'results/tuned_scales.json', 'w'), indent=1)
rbc = {'iso': RBFInterpolator(Xc, Fc, kernel='cubic', degree=2), 'tuned': RBFInterpolator(Xc * sc, Fc, kernel='cubic', degree=2)}
fits = {'flux iso cubic': (RBFInterpolator(Xr, Yf.reshape(len(Xr), -1), kernel='cubic', degree=2), 'f', np.ones(6)),
        'log tuned tps': (RBFInterpolator(Xr * sr['thin_plate_spline'], Yl.reshape(len(Xr), -1), kernel='thin_plate_spline', degree=1), 'l', sr['thin_plate_spline']),
        'log tuned cubic': (RBFInterpolator(Xr * sr['cubic'], Yl.reshape(len(Xr), -1), kernel='cubic', degree=2), 'l', sr['cubic'])}
K = pd.read_csv(FR / 'design/jobs.csv', keep_default_na=False)
def score(T, root, truth):
    out = []
    for t in T.itertuples():
        x = X_(t.node); off = json.loads(t.offsets); o = np.array([off[e] for e in E]); tr = S(root, t.job).astype(float)
        c = {'true core': np.log(np.maximum(S(P, kj[(t.node, 'testU', '')]), 1e-3)), 'RBF core iso': rbc['iso'](x[None])[0], 'RBF core tuned': rbc['tuned'](x[None] * sc)[0]}
        for fn, (rb, v, s) in fits.items():
            p = rb(x[None] * s)[0].reshape(2 * ne, npx); u = o @ p[:ne] + .5 * o ** 2 @ p[ne:]
            for cn, lc in c.items():
                m = np.exp(lc + u) if v == 'l' else np.exp(lc) + u
                e = m - tr; out.append(dict(node=t.node, model=fn, core=cn, max=np.abs(e).max(), rms=np.sqrt((e ** 2).mean())))
        for cn, lc in list(c.items())[1:]:
            e = np.exp(lc) - np.exp(c['true core']); out.append(dict(node=t.node, model='core only', core=cn, max=np.abs(e).max(), rms=np.sqrt((e ** 2).mean())))
    d = pd.DataFrame(out); d['set'] = truth; return d
d = pd.concat([score(K, FR, 'fresh100'), score(J[J.kind == 'rtest'], P, 'old50')]); d.to_csv(P / 'results/final_scores.csv', index=False, float_format='%.5g')
for (st, m, c), g in d.groupby(['set', 'model', 'core']):
    print(f'{st:9s} {m:16s} {c:15s} n={len(g)} max med {g["max"].median():.5f} p90 {g["max"].quantile(.9):.5f} worst {g["max"].max():.4f} <1% {(g["max"]<.01).mean():.2f} <0.5% {(g["max"]<.005).mean():.2f} | rms med {g.rms.median():.6f} p90 {g.rms.quantile(.9):.6f}')
