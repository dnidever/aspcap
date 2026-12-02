"""Stage 1 analysis: tune axis scales on a subset, 5-fold CV error for every core node, held-out error, error maps, and
choose 20,000 new nodes with density proportional to the local CV error. usage: full_analyze1.py <full1> <out dir full2>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.interpolate import RBFInterpolator
from scipy.spatial import cKDTree
from scipy.stats import qmc
from concurrent.futures import ThreadPoolExecutor
P, Q = Path(sys.argv[1]), Path(sys.argv[2]); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']
LO = np.array([-1.5, -.5, -.75, -2.5, -.5, 3000.]); HI = np.array([1., 2., 1., 1., 3., 5500.])
N = pd.read_csv(P / 'design/nodes.csv'); z = np.load(P / 'design/atm_nodes.npz'); w3 = z['w3']
have = np.array([(P / 'spectra' / f'{j:05d}.npy').exists() for j in range(len(N))])
def rd(j): return np.log(np.maximum(np.load(P / 'spectra' / f'{j:05d}.npy')[0], 1e-3))
with ThreadPoolExecutor(16) as ex: F = np.array(list(ex.map(rd, np.flatnonzero(have))), np.float32)
N = N[have].reset_index(drop=True); w3 = w3[have]; X = (N[LAB].values - LO) / (HI - LO); core = (N['set'] == 'core').values; Xc, Fc, wc = X[core], F[core], w3[core]; Xt, Ft, wt = X[~core], F[~core], w3[~core]
# only core nodes whose atmosphere is not mostly fallback-filled train the RBF (they are still counted as test/flag)
print('core', len(Xc), 'test', len(Xt), 'fallback>50%% core %.3f test %.3f' % ((wc > .5).mean(), (wt > .5).mean()), flush=True)
px = slice(0, None, 8); rng = np.random.default_rng(0); sub = rng.choice(len(Xc), 5000, replace=False)
def cv(s, tr=sub[:4000], te=sub[4000:]):
    p = RBFInterpolator(Xc[tr] * s, Fc[tr][:, px], kernel='cubic', degree=2)(Xc[te] * s); return np.median(np.abs(np.exp(p) - np.exp(Fc[te][:, px])).max(1))
s = np.array([1.4, .5, 1., 1.4, .5, .7]); s = s / s.max() * 1.4; b = cv(s)
for it in range(2):
    for ax in range(6):
        for m in (.6, .8, 1.25, 1.6):
            t = s.copy(); t[ax] *= m; v = cv(t)
            if v < b * .998: b, s = v, t
    print('scales', dict(zip(LAB, s.round(2))), 'CV max median %.5f' % b, flush=True)
fold = rng.permutation(len(Xc)) % 5; errm = np.zeros(len(Xc)); errr = np.zeros(len(Xc))
for f in range(5):
    tr, te = fold != f, np.flatnonzero(fold == f); p = RBFInterpolator(Xc[tr] * s, Fc[tr][:, px], kernel='cubic', degree=2)(Xc[te] * s); e = np.abs(np.exp(p) - np.exp(Fc[te][:, px])); errm[te] = e.max(1); errr[te] = np.sqrt((e ** 2).mean(1))
    print('fold', f, np.median(errm[te]), flush=True)
rb = RBFInterpolator(Xc * s, Fc, kernel='cubic', degree=2); pt = np.zeros_like(Ft, dtype=np.float32)
for i in range(0, len(Xt), 200): pt[i:i + 200] = rb(Xt[i:i + 200] * s)
e = np.abs(np.exp(pt) - np.exp(Ft)); tm, tr_ = e.max(1), np.sqrt((e ** 2).mean(1)); edge = np.minimum(Xt, 1 - Xt).min(1)
def rep(nm, m):
    if m.sum() > 9: print(f'{nm:26s} n={m.sum():5d} max med {np.median(tm[m]):.4f} p90 {np.percentile(tm[m], 90):.4f} <1% {(tm[m] < .01).mean():.2f} <0.5% {(tm[m] < .005).mean():.2f} | rms med {np.median(tr_[m]):.5f} p90 {np.percentile(tr_[m], 90):.5f}', flush=True)
T = N[~core].reset_index(drop=True); d = (T.C - T.alpha).values
rep('all', np.ones(len(T), bool)); rep('fallback<10%', wt < .1); rep('fallback>50%', wt > .5); rep('edge>=5%', edge >= .05)
for nm, a, b_ in (('Teff 3000-3500', 3000, 3500), ('3500-4000', 3500, 4000), ('4000-4500', 4000, 4500), ('4500-5500', 4500, 5501)): rep('Teff ' + nm, ((T.Teff >= a) & (T.Teff < b_)).values); rep('   and edge>=5%', (((T.Teff >= a) & (T.Teff < b_)).values) & (edge >= .05))
for nm, a, b_ in (('logg<0', -1, 0), ('0-1', 0, 1), ('1-2', 1, 2), ('2-3', 2, 3.1)): rep('logg ' + nm, ((T.logg >= a) & (T.logg < b_)).values)
for nm, a, b_ in (('[M/H]<-1.5', -3, -1.5), ('-1.5..-0.5', -1.5, -.5), ('>-0.5', -.5, 2)): rep('[M/H] ' + nm, ((T.M >= a) & (T.M < b_)).values)
rep('d -0.25..0', (d > -.25)); rep('d<-0.5', d < -.5)
pd.DataFrame(dict(T, max=tm, rms=tr_, w3=wt, edge=edge)).to_csv(P / 'test_errors.csv', index=False, float_format='%.5g')
np.savez(P / 'cv_errors.npz', X=Xc, max=errm, rms=errr, w3=wc, scales=s); json.dump(dict(scales=s.tolist(), labels=LAB), open(P / 'scales.json', 'w'))
# stage 2: 20,000 nodes, density ~ local CV error (rms over the 24 nearest core nodes in scaled space), w3-heavy nodes ignored
ok = wc < .5; tr = cKDTree(Xc[ok] * s); le = np.log(np.maximum(errr[ok], 1e-6))
def local(x): d_, i = tr.query(x * s, k=24); w = 1 / (d_ ** 2 + 1e-4); return np.exp((w * le[i]).sum(1) / w.sum(1))
sys.argv = ['x', str(Q), str(Path(__file__).with_name('axes.json'))]; (Q / 'design').mkdir(parents=True, exist_ok=True)
A = json.load(open(sys.argv[2])); cov = np.array(A['teff_logg_coverage']); ax = {a['label']: np.array(a['values']) for a in A['axes']}; Tg, Gg = ax['TEFF'], ax['LOGG']
cells = [(Tg[j], Tg[j + 1], Gg[i], Gg[i + 1]) for i in range(len(Gg) - 1) for j in range(len(Tg) - 1) if cov[i:i + 2, j:j + 2].min() == 1]
def infoot(x): return np.any([(x[:, 5] >= a) & (x[:, 5] <= b) & (x[:, 4] >= c) & (x[:, 4] <= dd) for a, b, c, dd in cells], axis=0)
g = qmc.Sobol(6, scramble=True, seed=20261202); cand = np.zeros((0, 6))
while len(cand) < 300000:
    x = LO + g.random(65536) * (HI - LO); x = x[infoot(x) & (x[:, 0] <= x[:, 2])]; cand = np.vstack([cand, x])
cand = cand[:300000]; Z = (cand - LO) / (HI - LO); L = local(Z); w = np.clip(L, np.percentile(L, 20), np.percentile(L, 99.5)); p_ = w / w.sum()
# weighted sample without replacement, Sobol candidates keep the space filling
new = cand[np.sort(np.random.default_rng(5).choice(len(cand), 20000, replace=False, p=p_))]
M = pd.DataFrame(new, columns=LAB); M['set'] = 'core2'; M['node'] = np.arange(len(M)); M.to_csv(Q / 'design/nodes.csv', index=False, float_format='%.5f')
pd.DataFrame(dict(job=np.arange(len(M)), node=np.arange(len(M)), kind='core2', offsets='')).to_csv(Q / 'design/jobs.csv', index=False)
print('stage 2 nodes: Teff', M.Teff.quantile([.1, .5, .9]).round(0).tolist(), 'logg', M.logg.quantile([.1, .5, .9]).round(2).tolist(), 'M', M.M.quantile([.1, .5, .9]).round(2).tolist()); print('error ratio hi/lo of candidates p95/p20 %.1f' % (np.percentile(L, 95) / np.percentile(L, 20)))
