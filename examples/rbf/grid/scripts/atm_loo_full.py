"""Leave-one-out interpolation of real MARCS_v3_2016 models over the HGE footprint, from the grid-check depth table.
For each axis, predict a real model linearly from its two real neighbours along that axis; d = [C/M]-[a/M] at fixed [a/M]
is the C/O axis. Error = max over -3<=lgTauR<=0.5 of |dT| (K) and |dlogPe|, |dlogPg|."""
import json, numpy as np, pandas as pd
R = 'marcs_check/results/'
G = {k: np.array(v) for k, v in json.load(open(R + 'grid_axes.json')).items()}; ax = ['teff', 'logg', 'mh', 'am', 'cm']
df = pd.read_parquet(R + 'marcs_v3_2016_summary.parquet'); z = np.load(R + 'marcs_v3_2016_depth.npz'); dep, tau, q = z['depth'], z['tau'], list(z['quantities'])
ok = df[df.status == 'ok']; t = (tau >= -3) & (tau <= .5)
ok = ok[(ok.teff <= 5500) & (ok.teff >= 2800) & (ok.logg <= 3.5) & (ok.cm >= -1)]
i = tuple(np.searchsorted(G[a], ok[a].values) for a in ax); C = np.full(tuple(len(G[a]) for a in ax) + (3, t.sum()), np.nan, np.float32)
for k, n in enumerate(('T', 'lgPe', 'lgPg')): C[i + (k,)] = dep[ok.grow.values][:, q.index(n)][:, t]
cov = np.array(json.load(open('node-density-map/axes.json'))['teff_logg_coverage'])
TF = [3000,3100,3200,3300,3400,3500,3600,3700,3800,3900,4000,4250,4500,4750,5000,5250,5500]; GF = [-.5,0,.5,1,1.5,2,2.5,3]
foot = {(T, g) for a, g in enumerate(GF) for b, T in enumerate(TF) if cov[a, b]}
I = np.indices(C.shape[:5]); Tg, gg, dd = G['teff'][I[0]], G['logg'][I[1]], np.round(G['cm'][I[4]] - G['am'][I[3]], 2)
fmask = np.zeros(C.shape[:5], bool)
for T, g in foot: fmask[np.searchsorted(G['teff'], T), np.searchsorted(G['logg'], g)] = True
real = np.isfinite(C[..., 0, 0])
def loo(a):
    x = G[ax[a]].astype(float); M = np.moveaxis(C, a, 0); P = np.full(M.shape, np.nan, np.float32)
    w = ((x[1:-1] - x[:-2]) / (x[2:] - x[:-2])).reshape((-1,) + (1,) * (M.ndim - 1)); P[1:-1] = M[:-2] + w * (M[2:] - M[:-2])
    return np.abs(np.moveaxis(P - M, 0, a)).max(-1)
E = {a: loo(k) for k, a in enumerate(ax)}
fr = fmask & (G['cm'][I[4]] >= -1)
print('footprint grid points', fr.sum(), 'real', (fr & real).sum(), 'missing frac %.2f' % (1 - (fr & real).sum() / fr.sum()))
for nm, lo, hi in (('Teff<=3500', 0, 3500), ('3600-4000', 3600, 4000), ('>=4250', 4250, 9999)):
    s = fr & (Tg >= lo) & (Tg <= hi); print(nm, 'missing %.2f' % (1 - (s & real).sum() / s.sum()))
print('missing by logg', {float(g): round(1 - (fr & real & (gg == g)).sum() / max(1, (fr & (gg == g)).sum()), 2) for g in GF})
print('missing by d', {float(d): round(1 - (fr & real & (dd == d)).sum() / (fr & (dd == d)).sum(), 2) for d in np.unique(dd) if -1 <= d <= 1.5})
for nm, lo, hi in (('Teff<=3500', 0, 3500), ('3600-4000', 3600, 4000), ('>=4250', 4250, 9999)):
    print('---', nm)
    for d in (-1., -.5, -.25, 0., .25, .5, .75, 1., 1.25):
        o = []
        for a in ax:
            s = fr & (Tg >= lo) & (Tg <= hi) & (dd == d) & np.isfinite(E[a][..., 0])
            v = E[a][s]; o.append(f'{a}: n={len(v)} T {np.median(v[:,0]):.0f}/{np.percentile(v[:,0],90):.0f}K Pe {np.median(v[:,1]):.2f}/{np.percentile(v[:,1],90):.2f}' if len(v) > 10 else f'{a}: n={len(v)}')
        print(f'd={d:+.2f} C/O={.54*10**d:.2f} |', ' | '.join(o))
print('== Teff-axis error of C-rich models by Teff and logg (median |dT| K, signed median at logtau -1)')
k = np.argmin(np.abs(tau[t] + 1)); x = G['teff'].astype(float); M = C[..., 0, :][..., k]
S = np.full(M.shape, np.nan); S[1:-1] = M[1:-1] - (M[:-2] + ((x[1:-1] - x[:-2]) / (x[2:] - x[:-2])).reshape(-1, 1, 1, 1, 1) * (M[2:] - M[:-2]))
for T in (3000, 3100, 3200, 3300, 3400, 3500, 3600, 3700, 3800):
    r = []
    for g in (0., .5, 1., 1.5):
        for dlo in (.5,):
            s = fr & (Tg == T) & (gg == g) & (dd >= dlo) & np.isfinite(S); r.append(f'g{g}: n={s.sum()} {np.median(S[s]):+.0f}' if s.sum() > 5 else f'g{g}: n={s.sum()}')
    print(T, ' | '.join(r))
