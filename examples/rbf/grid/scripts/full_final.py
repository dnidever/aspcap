"""Final analysis of the ~110k grid: (1) core RBF, 20k vs 40k nodes, on the 2,000 held-out points; (2) response model (log-flux R,Q,
1000 vs 2000 nodes; tuned scales by CV) with and without pair terms, true core and RBF core, on 2,000 all-element points.
usage: full_final.py <runs dir>"""
import json, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.linalg import lu_factor, lu_solve
from concurrent.futures import ThreadPoolExecutor
R = Path(sys.argv[1]); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']; LO = np.array([-1.5, -.5, -.75, -2.5, -.5, 3000.]); HI = np.array([1., 2., 1., 1., 3., 5500.])
t0 = time.time(); say = lambda *a: print(f'[{(time.time() - t0) / 60:5.1f} min]', *a, flush=True)
def rd(p): return np.log(np.maximum(np.load(p)[0], 1e-3)).astype(np.float32)
def many(ps):
    with ThreadPoolExecutor(24) as ex: return np.array(list(ex.map(rd, ps)), np.float32)
def poly(X): return np.hstack([np.ones((len(X), 1)), X] + [X[:, [i]] * X[:, [j]] for i in range(6) for j in range(i, 6)])
def dist3(A, B):
    d2 = np.maximum((A ** 2).sum(1)[:, None] + (B ** 2).sum(1)[None] - 2 * A @ B.T, 0); return d2 * np.sqrt(d2)
class Cubic:   # cubic RBF + quadratic polynomial, many right-hand sides (as scipy RBFInterpolator cubic degree 2)
    def __init__(s, X, Y):
        s.X = X; s.c = X.mean(0); s.h = np.ptp(X, 0); Pm = poly((X - s.c) / s.h); n, m = Pm.shape; K = np.zeros((n + m, n + m)); K[:n, :n] = dist3(X, X); K[:n, n:] = Pm; K[n:, :n] = Pm.T
        s.lu = lu_factor(K, overwrite_a=True, check_finite=False); s.n, s.m = n, m; s.W = lu_solve(s.lu, np.vstack([Y, np.zeros((m, Y.shape[1]), Y.dtype)]).astype(np.float64), check_finite=False) if Y.shape[1] < 40000 else None   # keep float64: float32 weights lose precision at 40k nodes
    def __call__(s, Z): return (np.hstack([dist3(Z, s.X), poly((Z - s.c) / s.h)]).astype(np.float64) @ s.W)
def tab(nm, e, sel=None):
    e = e if sel is None else e[sel]; m, r = np.abs(e).max(1), np.sqrt((e ** 2).mean(1)); say(f'{nm:40s} n={len(m):5d} max med {np.median(m):.5f} p90 {np.percentile(m, 90):.5f} p99 {np.percentile(m, 99):.4f} <1% {(m < .01).mean():.3f} <0.5% {(m < .005).mean():.3f} | rms med {np.median(r):.6f} p90 {np.percentile(r, 90):.6f}'); return m, r
N1 = pd.read_csv(R / 'full1/design/nodes.csv'); z1 = np.load(R / 'full1/design/atm_nodes.npz'); N2 = pd.read_csv(R / 'full2/design/nodes.csv'); z2 = np.load(R / 'full2/design/atm_nodes.npz')
h1 = np.array([(R / f'full1/spectra/{j:05d}.npy').exists() for j in range(len(N1))]); h2 = np.array([(R / f'full2/spectra/{j:05d}.npy').exists() for j in range(len(N2))])
c1 = np.flatnonzero(h1 & (N1['set'].values == 'core')); t1 = np.flatnonzero(h1 & (N1['set'].values == 'test')); c2 = np.flatnonzero(h2)
Xn = lambda N, i: (N[LAB].values[i] - LO) / (HI - LO); Xc = np.vstack([Xn(N1, c1), Xn(N2, c2)]); Xt = Xn(N1, t1); wt = z1['w3'][t1]
Fc = np.vstack([many([R / f'full1/spectra/{j:05d}.npy' for j in c1]), many([R / f'full2/spectra/{j:05d}.npy' for j in c2])]); Ft = many([R / f'full1/spectra/{j:05d}.npy' for j in t1]); wave = np.load(R / 'full1/spectra/wave.npy'); say('loaded core', Fc.shape, 'test', Ft.shape)
s = np.array(json.load(open(R / 'full1/scales.json'))['scales']); px = slice(0, None, 8)
def cvs(sc, tr, te): return np.median(np.abs(np.exp(Cubic(Xc[tr] * sc, Fc[tr][:, px])(Xc[te] * sc)) - np.exp(Fc[te][:, px])).max(1))
rng = np.random.default_rng(2); sub = rng.choice(len(Xc), 6000, replace=False); tr, te = sub[:5000], sub[5000:]; b = cvs(s, tr, te); say('scale tuning start', s.round(2), b)
for it in range(2):
    for ax in range(6):
        for m in (.7, .85, 1.2, 1.45):
            t = s.copy(); t[ax] *= m; v = cvs(t, tr, te)
            if v < b * .998: b, s = v, t
say('core scales', dict(zip(LAB, s.round(2))), 'CV median max %.5f' % b)
ET = {}
for nm, idx in (('core 20k', np.arange(len(c1))), ('core 40k', np.arange(len(Xc)))):
    C = Cubic(Xc[idx] * s, Fc[idx]); p = np.concatenate([C(Xt[i:i + 250] * s) for i in range(0, len(Xt), 250)]); ET[nm] = p; e = np.exp(p) - np.exp(Ft); tab(nm, e); tab('   clean atm (w3<0.1)', e, wt < .1); tab('   fallback>50%', e, wt > .5)
    T = N1.iloc[t1]
    for rn, a, b2 in (('Teff 3000-3500', 3000, 3500), ('Teff 3500-4000', 3500, 4000), ('Teff 4000-4500', 4000, 4500), ('Teff 4500-5500', 4500, 5501)): tab('   ' + rn, e, ((T.Teff >= a) & (T.Teff < b2)).values)
    tab('   logg<0', e, (T.logg < 0).values); del C
# ---- responses
G = json.load(open(R / 'fresp/design/design.json')); E, h, HP, pairs = G['elements'], G['h'], G['hp'], G['pairs']; NF = pd.read_csv(R / 'fresp/design/nodes.csv'); J = pd.read_csv(R / 'fresp/design/jobs.csv', keep_default_na=False)
f = lambda j: R / f'fresp/spectra/{j:05d}.npy'
J['ok'] = [f(j).exists() for j in J.job]; say('fresp jobs present', J.ok.sum(), 'of', len(J)); ne = len(E); npx = Fc.shape[1]
src = [(R / 'full1/spectra' if a == 'full1' else R / 'full2/spectra') / f'{n:05d}.npy' for a, n in zip(NF.src, NF.srcnode)]; l0 = {}
for k in range(2000): l0[k] = None
Jr = J[(J.kind == 'resp') & J.ok]; base = many(src[:2000]); say('base')
key = {(r.node, r.offsets): r.job for r in Jr.itertuples()}; Y = np.zeros((2000, 2 * ne, npx), np.float32); good = np.ones(2000, bool)
def node(k):
    p = [key.get((k, json.dumps({e: s_ * h}))) for e in E for s_ in (-1, 1)]
    if any(q is None for q in p): return k, None
    a = np.array([rd(f(q)) for q in p], np.float32).reshape(ne, 2, npx); b_ = base[k]; return k, np.concatenate([(a[:, 1] - a[:, 0]) / (2 * h), (a[:, 1] + a[:, 0] - 2 * b_[None]) / h ** 2])
with ThreadPoolExecutor(24) as ex:
    for k, y in ex.map(node, range(2000)):
        if y is None: good[k] = False
        else: Y[k] = y
say('responses built, incomplete nodes', (~good).sum()); Xr = (NF[LAB].values[:2000] - LO) / (HI - LO); Ypx = None
sr = np.array([.7, .2, .9, 2., .4, .4]); fold = np.random.default_rng(0).permutation(2000) % 5; pp = slice(0, None, 12)
def rcv(sc, n=2000, ks=(0,)):
    e = []
    for k in ks:
        tr = np.flatnonzero((fold[:n] != k) & good[:n]); te = np.flatnonzero((fold[:n] == k) & good[:n]); Yt = Y[tr][:, :, pp].reshape(len(tr), -1); p = Cubic(Xr[tr] * sc, Yt)(Xr[te] * sc).reshape(len(te), 2 * ne, -1); d = p - Y[te][:, :, pp]; e.append(np.abs(d[:, :ne] * .4 + .5 * d[:, ne:] * .16).max(2).reshape(-1))
    return np.median(np.concatenate(e))
b = rcv(sr); say('response scale tuning start', b)
for it in range(2):
    for ax in range(6):
        for m in (.6, .8, 1.25, 1.6):
            t = sr.copy(); t[ax] *= m; v = rcv(t)
            if v < b * .998: b, sr = v, t
say('response scales', dict(zip(LAB, sr.round(2))), 'CV median max log-flux err @0.4 dex %.5f' % b)
for n in (500, 1000, 2000): say('response CV vs number of nodes', n, rcv(sr, n, ks=range(3)))
json.dump(dict(core_scales=s.tolist(), resp_scales=sr.tolist(), labels=LAB, pairs=pairs), open(R / 'final_scales.json', 'w'), indent=1)
def resp_pred(Z, n=2000):  # chunked over pixels to limit memory
    g = good.copy(); g[n:] = False; c = Cubic.__new__(Cubic); X = Xr[g] * sr; Pm = None
    out = np.zeros((len(Z), 2 * ne, npx), np.float32); C0 = Cubic(X, np.zeros((g.sum(), 1)))
    B = np.hstack([dist3(Z * sr, X), poly((Z * sr - C0.c) / C0.h)]); 
    for i in range(0, 2 * ne, 2):
        y = Y[g][:, i:i + 2].reshape(g.sum(), -1); w = lu_solve(C0.lu, np.vstack([y, np.zeros((C0.m, y.shape[1]))]), check_finite=False); out[:, i:i + 2] = (B @ w).reshape(len(Z), 2, npx)
    return out
# pair terms: cross = ln F(a,b) - ln F(a) - ln F(b) + ln F0 at +0.3/+0.3, using R,Q for the singles at +0.3
Jp = J[(J.kind == 'pair') & J.ok]; pk = {(r.node, r.offsets): r.job for r in Jp.itertuples()}; pn = [k for k in G['pair_nodes'] if good[k]]
PT = np.zeros((len(pn), len(pairs), npx), np.float32); pok = np.ones(len(pn), bool)
for i, k in enumerate(pn):
    for q, p in enumerate(pairs):
        a, b_ = p.split('-'); jj = pk.get((k, json.dumps({a: HP, b_: HP})))
        if jj is None: pok[i] = False; break
        A_, B_ = E.index(a), E.index(b_); y = Y[k]; u = sum(y[x] * HP + .5 * y[ne + x] * HP ** 2 for x in (A_, B_)); PT[i, q] = (rd(f(jj)) - base[k] - u) / HP ** 2
say('pair terms', pok.sum(), 'of', len(pn)); XP = Xr[np.array(pn)[pok]] * sr
def pair_pred(Z):
    C0 = Cubic(XP, np.zeros((len(XP), 1))); w = lu_solve(C0.lu, np.vstack([PT[pok].reshape(len(XP), -1), np.zeros((C0.m, len(pairs) * npx))]), check_finite=False); B = np.hstack([dist3(Z * sr, XP), poly((Z * sr - C0.c) / C0.h)]); return (B @ w).reshape(len(Z), len(pairs), npx).astype(np.float32)
Jf = J[(J.kind == 'fresh') & J.ok].reset_index(drop=True); off = np.array([[json.loads(o)[e] for e in E] for o in Jf.offsets], np.float64); Z = (NF[LAB].values[Jf.node.values] - LO) / (HI - LO); tr_ = many([f(j) for j in Jf.job]); tsrc = {n: i for i, n in enumerate(t1)}; ti = np.array([tsrc[n] for n in NF.srcnode.values[Jf.node.values]])
say('fresh all-element points', len(Jf)); RP = resp_pred(Z); say('response prediction done'); RP1 = resp_pred(Z, 1000); PP = pair_pred(Z); say('pair prediction done')
def u(rp, i): return off[i] @ rp[i, :ne] + .5 * off[i] ** 2 @ rp[i, ne:]
pa = [(E.index(p.split('-')[0]), E.index(p.split('-')[1])) for p in pairs]
v = lambda i: np.sum([off[i, a] * off[i, b_] * PP[i, q] for q, (a, b_) in enumerate(pa)], 0)
lt = Ft[ti]; lc40 = ET['core 40k'][ti]; wF = wt[ti]; M0 = []
res = {'resp 1000 + pairs, true core': (lambda i: lt[i] + u(RP1, i) + v(i)), 'resp 2000, true core': (lambda i: lt[i] + u(RP, i)), 'resp 2000 + pairs, true core': (lambda i: lt[i] + u(RP, i) + v(i)), 'resp 2000, RBF core': (lambda i: lc40[i] + u(RP, i)), 'resp 2000 + pairs, RBF core': (lambda i: lc40[i] + u(RP, i) + v(i))}
T = N1.iloc[t1].iloc[ti]; out = {}
for nm, fn in res.items():
    e = np.array([np.exp(fn(i)) - np.exp(tr_[i]) for i in range(len(Jf))]); m, r = tab(nm, e); out[nm] = (m, r)
    if 'pairs, true' in nm or nm == 'resp 2000 + pairs, RBF core':
        for rn, a, b2 in (('Teff 3000-3500', 3000, 3500), ('Teff 3500-4000', 3500, 4000), ('Teff 4000-4500', 4000, 4500), ('Teff 4500-5500', 4500, 5501)): tab('   ' + rn, e, ((T.Teff >= a) & (T.Teff < b2)).values)
        tab('   clean atm', e, wF < .1)
pd.DataFrame({k + '_max': v_[0] for k, v_ in out.items()}).assign(node=Jf.node).to_csv(R / 'final_all_element.csv', index=False, float_format='%.5g'); say('signal rms', np.sqrt(((np.exp(tr_) - np.exp(lt)) ** 2).mean()), 'max med', np.median(np.abs(np.exp(tr_) - np.exp(lt)).max(1)))

# exploratory: what is left in the residual? ridge fit of 91 pair products + 14 cubes (times 1 and 6 labels) on 1,500 points, scored on the other 500
import itertools
res_ = np.array([tr_[i] - (lt[i] + u(RP, i)) for i in range(len(Jf))], np.float32); perm = np.random.default_rng(8).permutation(len(Jf)); a, c = perm[:1500], perm[1500:]
pr = list(itertools.combinations(range(ne), 2)); Zc = (Z - Z.mean(0)) / Z.std(0)
def feats(which):
    P_ = [off[:, i] * off[:, j] for i, j in pr] if 'p' in which else []
    P_ += [off[:, i] ** 3 for i in range(ne)] if 'c' in which else []
    P_ = np.array(P_).T; return np.hstack([P_] + [P_ * Zc[:, [k]] for k in range(6)])
for which in ('p', 'c', 'pc'):
    Fq = feats(which); sc = Fq[a].std(0); Fq = Fq / sc; best = None
    for lam in (3., 30., 300.):
        tr1, va = a[:1200], a[1200:]; G_ = Fq[tr1].T @ Fq[tr1] + lam * np.eye(Fq.shape[1]); co = np.linalg.solve(G_, Fq[tr1].T @ res_[tr1]); e = np.median(np.abs(res_[va] - Fq[va] @ co).max(1))
        if best is None or e < best[0]: best = (e, lam)
    G_ = Fq[a].T @ Fq[a] + best[1] * np.eye(Fq.shape[1]); co = np.linalg.solve(G_, Fq[a].T @ res_[a])
    e = np.array([np.exp(lt[i] + u(RP, i) + Fq[i] @ co) - np.exp(tr_[i]) for i in c]); tab(f'regress {which} lam {best[1]:g} true core (held-out 500)', e); e0 = np.array([np.exp(lt[i] + u(RP, i)) - np.exp(tr_[i]) for i in c]); tab('   same 500, no regression', e0)
    del Fq
