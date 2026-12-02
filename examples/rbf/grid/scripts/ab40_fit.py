"""Bounded LM fit (6 labels + 14 offsets) of the all-element spectra, model and data convolved to R=22,500 and sampled on the DR17 pixels
(every 2nd pixel), APOGEE chips, S/N 100 per pixel. usage: ab40_fit.py <runs40> <region> <bin> <part> <nparts>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d as gf
R = Path(sys.argv[1]); g, tb, part, npart = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); O = R / 'abund'; M = json.load(open(O / 'meta.json')); E, pairs = M['E'], M['pairs']; ne = len(E); USEP = g == 'A'
LO = np.array([-1.5, -.5, -.75, -2.5, -.5, 3000.]); HI = np.array([1., 2., 1., 1., 3., 5500.]); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']; EDG = [3000., 3400., 3700., 4100., 4600., 5501.]
wave = np.load(R / 'full1/spectra/wave.npy'); npx = len(wave); sg = np.sqrt((1 / (22500 * 2.35482)) ** 2 - (1 / (40000 * 2.35482)) ** 2) / np.log(wave[1] / wave[0]); k0 = int(round((np.log10(wave[0]) - 4.180476) / 3e-6)); off0 = (-k0) % 2
grid = np.arange(off0, npx, 2); w2 = wave[grid]; keep = ((w2 > 15153) & (w2 < 15806)) | ((w2 > 15862) & (w2 < 16430)) | ((w2 > 16476) & (w2 < 16952)); pix = grid[keep]
def obs(f): return gf(f, sg, axis=-1)[..., pix]
def poly(X): return np.hstack([np.ones((len(X), 1)), X] + [X[:, [i]] * X[:, [j]] for i in range(6) for j in range(i, 6)])
def phi(Z, m): d2 = np.maximum((Z ** 2).sum(1)[:, None] + (m['X'] ** 2).sum(1)[None] - 2 * Z @ m['X'].T, 0); return np.hstack([d2 * np.sqrt(d2), poly((Z - m['c']) / m['h'])])
mc, mr = [dict(np.load(O / f)) for f in (f'core_{g}{tb}_meta.npz', f'resp_{g}_meta.npz')]; Wc = np.load(O / f'core_{g}{tb}_W.npy'); Wr = np.load(O / f'resp_{g}_W.npy'); mp = dict(np.load(O / 'pair_A_meta.npz')) if USEP else None; Wp = np.load(O / 'pair_A_W.npy') if USEP else None; pa = [(E.index(p.split('-')[0]), E.index(p.split('-')[1])) for p in pairs]
def parts(T):
    c = phi(T * mc['s'], mc) @ Wc; r = (phi(T * mr['s'], mr).astype(np.float32) @ Wr).reshape(len(T), 2 * ne, npx); p = (phi(T * mp['s'], mp).astype(np.float32) @ Wp).reshape(len(T), len(pairs), npx) if USEP else None; return c, r, p
def mod(c, r, p, o):
    u = o @ r[:ne] + .5 * o ** 2 @ r[ne:]
    if p is not None: u = u + np.array([o[a] * o[b] for a, b in pa]) @ p
    return np.exp(c + u)
H6 = np.array([.004, .004, .004, .003, .004, .002])
def jac(T, o):
    Z = np.vstack([T] + [T + np.eye(6)[k] * H6[k] * (1 if T[k] + H6[k] <= 1 else -1) for k in range(6)]); c, r, p = parts(Z); P = p if p is not None else [None] * 7; f = mod(c[0], r[0], P[0], o); J = np.zeros((6 + ne, npx))
    for k in range(6): J[k] = (mod(c[k + 1], r[k + 1], P[k + 1], o) - f) / (Z[k + 1, k] - T[k])
    G = r[0][:ne] + o[:, None] * r[0][ne:]
    if p is not None:
        G = G.copy()
        for q, (a, b) in enumerate(pa): G[a] += o[b] * p[0][q]; G[b] += o[a] * p[0][q]
    J[6:] = G * f; return obs(f), obs(J)
SN = 100.
def fit(y, T, o, nit=14):
    lam = 1e-3; f, J = jac(T, o); c2 = ((y - f) ** 2).sum() * SN ** 2
    for it in range(nit):
        A = J @ J.T * SN ** 2; gr = J @ (y - f) * SN ** 2; ok = False
        for _ in range(6):
            st = np.linalg.solve(A + lam * np.diag(np.diag(A)) + 1e-9 * np.eye(len(A)), gr); T2 = np.clip(T + st[:6], 0, 1); o2 = np.clip(o + st[6:], -.6, .6); c, r, p = parts(T2[None]); f2 = obs(mod(c[0], r[0], p[0] if p is not None else None, o2)); n2 = ((y - f2) ** 2).sum() * SN ** 2
            if n2 < c2: ok = True; break
            lam *= 5
        if not ok: break
        dc = c2 - n2; T, o, c2 = T2, o2, n2; lam = max(lam / 5, 1e-6); f, J = jac(T, o)
        if dc < 1e-3 * max(c2, 1) and dc < .05: break
    return T, o, c2, np.linalg.pinv(J @ J.T * SN ** 2), it + 1
dirn = 'fresp' if g == 'A' else 'fresp3'; J0 = pd.read_csv(R / dirn / 'design/jobs.csv', keep_default_na=False); N = pd.read_csv(R / dirn / 'design/nodes.csv').set_index('node'); J0 = J0[J0.kind == 'fresh']; dv = (N.C - N.alpha).loc[J0.node].values; Tv = N.Teff.loc[J0.node].values; sel = {'A': dv <= 0, 'B': (dv > 0) & (dv < .268), 'C': dv >= .268}[g] & (Tv >= EDG[tb]) & (Tv < EDG[tb + 1]); todo = J0[sel].iloc[part::npart]
out = O / f'fit_{g}{tb}_{part:02d}.csv'; rows = pd.read_csv(out).to_dict('records') if out.exists() else []; done = {r['job'] for r in rows}
for r in todo.itertuples():
    if r.job in done: continue
    rng = np.random.default_rng(1000 + r.job); t = (N.loc[r.node, LAB].values.astype(float) - LO) / (HI - LO); ot = np.array([json.loads(r.offsets)[e] for e in E]); y0 = obs(np.load(R / dirn / f'spectra/{r.job:05d}.npy')[0].astype(float)); kick = np.array([.15, .25, .12, .12, .2, 60.]) / (HI - LO) * rng.normal(size=6)
    for mode in ('clean', 'noise'):
        y = y0 if mode == 'clean' else y0 + rng.normal(size=len(y0)) / SN
        T, o, c2, cov, it = fit(y, np.clip(t + kick, 0, 1), np.zeros(ne)); d = (T - t) * (HI - LO); sc = np.r_[HI - LO, np.ones(ne)]; cv = cov * np.outer(sc, sc); e = {}
        for k, l in enumerate(LAB): e['d' + l] = d[k]; e['s' + l] = np.sqrt(max(cv[k, k], 0))
        for k, l in enumerate(E):
            v = np.zeros(6 + ne); v[3] = 1; v[6 + k] = 1
            if l in ('Mg', 'Si', 'S', 'Ca', 'Ti'): v[2] = 1
            e['d' + l] = v @ np.r_[d, o - ot]; e['s' + l] = np.sqrt(max(v @ cv @ v, 0))
        rows.append(dict(job=r.job, node=r.node, reg=g, tb=tb, mode=mode, chi2=c2 / len(y0), iters=it, hit=int((T <= 0).any() or (T >= 1).any() or (np.abs(o) >= .599).any()), edge=float(np.minimum(t, 1 - t).min()), **{'t' + l: N.loc[r.node, l] for l in LAB}, **e))
    pd.DataFrame(rows).to_csv(out, index=False, float_format='%.6g'); print(r.job, flush=True)
