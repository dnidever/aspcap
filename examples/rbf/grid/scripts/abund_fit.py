"""Fit all-element spectra with the full model by bounded Levenberg-Marquardt (20 parameters: 6 labels, 14 offsets), S/N 100 per pixel.
Modes: 'clean' (noiseless: model bias), 'noise' (one noise draw); pairs on/off. Start = truth + random kick on labels, offsets 0.
usage: abund_fit.py <runs> <task> <ntasks>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path(sys.argv[1]); task, nt = int(sys.argv[2]), int(sys.argv[3]); O = R / 'abund'; M = json.load(open(O / 'meta.json')); E, pairs = M['E'], M['pairs']; ne = len(E); px = np.load(O / 'px.npy'); npx = len(px)
LO = np.array([-1.5, -.5, -.75, -2.5, -.5, 3000.]); HI = np.array([1., 2., 1., 1., 3., 5500.]); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']
def poly(X): return np.hstack([np.ones((len(X), 1)), X] + [X[:, [i]] * X[:, [j]] for i in range(6) for j in range(i, 6)])
def phi(Z, m):
    d2 = np.maximum((Z ** 2).sum(1)[:, None] + (m['X'] ** 2).sum(1)[None] - 2 * Z @ m['X'].T, 0); return np.hstack([d2 * np.sqrt(d2), poly((Z - m['c']) / m['h'])])
mt = {k: dict(np.load(O / f'{k}_meta.npz')) for k in ('core', 'resp', 'pair')}; s = mt['core'].pop('s'); sr = np.array(json.load(open(R / 'final_scales.json'))['resp_scales']); Wc = np.load(O / 'core_W.npy'); Wr = np.load(O / 'resp_W.npy'); Wp = np.load(O / 'pair_W.npy')
pa = [(E.index(p.split('-')[0]), E.index(p.split('-')[1])) for p in pairs]
def parts(T):   # T: (k,6) normalized labels -> core log flux, R/Q (k,2ne,npx), pair coeffs
    c = phi(T * s, mt['core']) @ Wc; r = (phi(T * sr, mt['resp']).astype(np.float32) @ Wr).reshape(len(T), 2 * ne, npx); p = (phi(T * sr, mt['pair']).astype(np.float32) @ Wp).reshape(len(T), len(pairs), npx); return c, r, p
def mod(c, r, p, o, use):
    u = o @ r[:ne] + .5 * o ** 2 @ r[ne:]
    if use: u = u + sum(o[a] * o[b] * p[q] for q, (a, b) in enumerate(pa))
    return np.exp(c + u)
def jac(T, o, use):
    h = np.array([.004, .004, .004, .003, .004, .002]); Z = np.vstack([T] + [np.clip(T + np.eye(6)[k] * h[k], 0, 1) for k in range(6)]); c, r, p = parts(Z); f = mod(c[0], r[0], p[0], o, use); Jm = np.zeros((6 + ne, npx))
    for k in range(6):
        d = Z[k + 1, k] - T[k]; Jm[k] = ((mod(c[k + 1], r[k + 1], p[k + 1], o, use) - f) / d) if d > 0 else 0
    g = r[0][:ne] + o[:, None] * r[0][ne:]
    if use:
        for q, (a, b) in enumerate(pa): g[a] = g[a] + o[b] * p[0][q]; g[b] = g[b] + o[a] * p[0][q]
    Jm[6:] = g * f; return f, Jm
SN = 100.
def fit(y, T, o, use, nit=14):
    lam = 1e-3; f, Jm = jac(T, o, use); c2 = ((y - f) ** 2).sum() * SN ** 2
    for it in range(nit):
        A = Jm @ Jm.T * SN ** 2; g = Jm @ (y - f) * SN ** 2; ok = False
        for _ in range(6):
            # active labels at bounds: drop steps pushing outside
            st = np.linalg.solve(A + lam * np.diag(np.diag(A)) + 1e-9 * np.eye(len(A)), g); T2 = np.clip(T + st[:6], 0, 1); o2 = np.clip(o + st[6:], -.6, .6); c, r, p = parts(T2[None]); f2 = mod(c[0], r[0], p[0], o2, use); n2 = ((y - f2) ** 2).sum() * SN ** 2
            if n2 < c2: ok = True; break
            lam *= 5
        if not ok: break
        dc = c2 - n2; T, o, c2 = T2, o2, n2; lam = max(lam / 5, 1e-6); f, Jm = jac(T, o, use)
        if dc < 1e-3 * max(c2, 1) and dc < .05: break
    A = Jm @ Jm.T * SN ** 2; cov = np.linalg.pinv(A); return T, o, c2, cov, it + 1
J = pd.read_csv(O / 'fresh_jobs.csv', keep_default_na=False); S = np.load(O / 'fresh_S.npy', mmap_mode='r'); N = pd.read_csv(O / 'nodes.csv'); rows = []
out = O / f'fit_{task:03d}.csv'; done = set(pd.read_csv(out).job) if out.exists() else set(); rows = pd.read_csv(out).to_dict('records') if done else []
for i in range(task, len(J), nt):
    if J.job[i] in done: continue
    rng = np.random.default_rng(1000 + i); t = (N.loc[J.node[i], LAB].values.astype(float) - LO) / (HI - LO); ot = np.array([json.loads(J.offsets[i])[e] for e in E]); y0 = np.exp(S[i].astype(float)); kick = np.array([.15, .25, .12, .12, .2, 60.]) / (HI - LO) * rng.normal(size=6); T0 = np.clip(t + kick, 0, 1); ym = {'clean': y0, 'noise': y0 + rng.normal(size=npx) / SN * 1.0}
    for mode, use in (('clean', 0), ('clean', 1), ('noise', 1)):
        T, o, c2, cov, it = fit(ym[mode], T0, np.zeros(ne), bool(use)); d = (T - t) * (HI - LO); sg = np.sqrt(np.maximum(np.diag(cov), 0)); e = {f'd{l}': d[k] for k, l in enumerate(LAB)}; e.update({f's{l}': sg[k] * (HI - LO)[k] for k, l in enumerate(LAB)})
        al = {'Mg', 'Si', 'S', 'Ca', 'Ti'}; P = np.zeros(6 + ne); cv = cov * np.outer(np.r_[HI - LO, np.ones(ne)], np.r_[HI - LO, np.ones(ne)])
        for k, l in enumerate(E):   # absolute [X/H] = M + (alpha) + offset
            v = np.zeros(6 + ne); v[3] = 1; v[6 + k] = 1
            if l in al: v[2] = 1
            e[f'd{l}'] = o[k] - ot[k] + d[3] + (d[2] if l in al else 0); e[f's{l}'] = np.sqrt(max(v @ cv @ v, 0)); e[f'o{l}'] = o[k] - ot[k]
        rows.append(dict(job=int(J.job[i]), node=int(J.node[i]), mode=mode, pairs=use, chi2=c2 / npx, iters=it, hit=int((T <= 0).any() or (T >= 1).any() or (np.abs(o) >= .599).any()), edge=float(np.minimum(t, 1 - t).min()), **{f't{l}': N.loc[J.node[i], l] for l in LAB}, **e))
    pd.DataFrame(rows).to_csv(out, index=False, float_format='%.6g'); print(i, flush=True)
