"""5-fold CV over the 300 response nodes. Score = flux error of one element at dX=0.4 from interpolated R,Q versus the
node's own R,Q (rms over pixels and max, all folds/elements). Test points are not touched."""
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
kj = {(r.node, r.kind, r.offsets): r.job for r in J.itertuples()}; kk = {(r.node, r.kind, r.offsets): r.job for r in K.itertuples()}
base = lambda n: S(P, kj[(n, N.loc[n, 'set'], '')])
def rq(n):
    d, k = (P, kj) if n in OLD else (Q, kk); f0 = base(n)
    a = np.array([S(d, k[(n, 'resp', json.dumps({e: s * h}))]) for e in E for s in (-1, 1)]).reshape(len(E), 2, -1)
    return f0, a
OLD = set(D['resp_nodes']); ids = D['resp_nodes'] + D['resp2_nodes']
F0, A = map(np.array, zip(*[rq(n) for n in ids]))
X = (N.loc[ids, LAB].values.astype(float) - LO) / (HI - LO); ne, npx = len(E), F0.shape[1]
np.savez('/data0/dnidever/hge-synspec/pilot-8k-lowco-merged/results/resp300.npz', ids=ids, X=X, F0=F0, A=A)
lg = np.log(np.maximum(A, 1e-3)); l0 = np.log(np.maximum(F0, 1e-3))
R = {'flux': np.concatenate([(A[:, :, 1] - A[:, :, 0]) / (2 * h), (A[:, :, 1] + A[:, :, 0] - 2 * F0[:, None]) / h ** 2], 1),
     'log': np.concatenate([(lg[:, :, 1] - lg[:, :, 0]) / (2 * h), (lg[:, :, 1] + lg[:, :, 0] - 2 * l0[:, None]) / h ** 2], 1)}
def err(var, pred, i, dx=.4):
    def mod(v):
        u = v[:ne] * dx + .5 * v[ne:] * dx ** 2
        return F0[i] + u if var == 'flux' else F0[i] * np.exp(u)
    return mod(pred) - mod(R[var][i].reshape(2 * ne, npx))
rng = np.random.default_rng(0); fold = rng.permutation(len(ids)) % 5
def cv(var, scale, kern, deg, feat=None, npc=None):
    ms, mr = [], []
    for f in range(5):
        tr, te = fold != f, np.flatnonzero(fold == f)
        Z = X * scale
        if feat is not None: Z = np.hstack([Z, feat(tr)])
        Y = R[var][tr].reshape(tr.sum(), -1); mu = 0
        rb = RBFInterpolator(Z[tr], Y, kernel=kern, degree=deg, smoothing=0)
        p = rb(Z[te]).reshape(len(te), 2 * ne, npx)
        for j, i in enumerate(te):
            e = err(var, p[j], i); ms.append(np.abs(e).max(1)); mr.append(np.sqrt((e ** 2).mean(1)))
    return np.array(ms), np.array(mr)
def feat_pca(var_w, k):
    def f(tr):
        Y = l0 - l0[tr].mean(0); U, s, V = np.linalg.svd(Y[tr], full_matrices=False)
        c = Y @ V[:k].T; return var_w * c / c[tr].std(0)
    return f
def feat_w(w, k):
    return feat_pca(w, k)
# per-element sensitivities as alternative axis scales: rms of dR/dx from a linear fit on all nodes
out = []
def run(name, *a, **k):
    m, r = cv(*a, **k); out.append((name, np.median(m), np.percentile(m, 90), np.median(r), np.percentile(r, 90)))
    print(f'{name:42s} max med {out[-1][1]:.5f} p90 {out[-1][2]:.5f} | rms med {out[-1][3]:.6f} p90 {out[-1][4]:.6f}', flush=True)
one = np.ones(6)
for v in ('flux', 'log'):
    for k, d in (('thin_plate_spline', 1), ('cubic', 2), ('linear', 1)): run(f'{v} {k} deg{d} iso', v, one, k, d)
s = one.copy()
for v in ('log',):
    # coordinate descent on axis scales (TPS deg1)
    best = np.median(cv(v, s, 'thin_plate_spline', 1)[0])
    for it in range(2):
        for ax in range(6):
            for m in (0.5, 0.7, 1.4, 2.0):
                t = s.copy(); t[ax] *= m; b = np.median(cv(v, t, 'thin_plate_spline', 1)[0])
                if b < best - 1e-6: best, s = b, t
        print('scales', dict(zip(LAB, s.round(2))), best, flush=True)
    run('log tps1 tuned scales', v, s, 'thin_plate_spline', 1); run('log cubic2 tuned scales', v, s, 'cubic', 2)
    for k in (3, 6, 12):
        for w in (0.5, 1.0): run(f'log tps1 tuned + {k} core PCs w{w}', v, s, 'thin_plate_spline', 1, feat=feat_pca(w, k))
