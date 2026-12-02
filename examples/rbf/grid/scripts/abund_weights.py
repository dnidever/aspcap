"""Save RBF weights of the full-grid model (core 40k, responses 2000, pairs 400) on the APOGEE chip pixels. usage: abund_weights.py <runs>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
src = Path(__file__).with_name('full_final.py').read_text(); R = Path(sys.argv[1]); O = R / 'abund'; O.mkdir(exist_ok=True)
pre = src[:src.index('N1 = pd.read_csv')]; exec(pre)                      # helpers: rd, many, poly, dist3, Cubic
fs = json.load(open(R / 'final_scales.json')); s, sr = np.array(fs['core_scales']), np.array(fs['resp_scales'])
wave = np.load(R / 'full1/spectra/wave.npy'); chip = ((wave > 15150) & (wave < 15800)) | ((wave > 15860) & (wave < 16430)) | ((wave > 16480) & (wave < 16950)); px = np.flatnonzero(chip); np.save(O / 'px.npy', px); say('pixels', len(px))
N1 = pd.read_csv(R / 'full1/design/nodes.csv'); N2 = pd.read_csv(R / 'full2/design/nodes.csv'); Xn = lambda N, i: (N[LAB].values[i] - LO) / (HI - LO)
h1 = np.array([(R / f'full1/spectra/{j:05d}.npy').exists() for j in range(len(N1))]); h2 = np.array([(R / f'full2/spectra/{j:05d}.npy').exists() for j in range(len(N2))]); c1 = np.flatnonzero(h1 & (N1['set'].values == 'core')); c2 = np.flatnonzero(h2)
Fc = np.vstack([many([R / f'full1/spectra/{j:05d}.npy' for j in c1])[:, px], many([R / f'full2/spectra/{j:05d}.npy' for j in c2])[:, px]]); Xc = np.vstack([Xn(N1, c1), Xn(N2, c2)]) * s
C = Cubic(Xc, Fc); np.savez(O / 'core_meta.npz', X=Xc, c=C.c, h=C.h, s=s); np.save(O / 'core_W.npy', C.W); del C, Fc; say('core saved')
G = json.load(open(R / 'fresp/design/design.json')); E, h, HP, pairs = G['elements'], G['h'], G['hp'], G['pairs']; NF = pd.read_csv(R / 'fresp/design/nodes.csv'); J = pd.read_csv(R / 'fresp/design/jobs.csv', keep_default_na=False); ne = len(E); npx = len(px); f = lambda j: R / f'fresp/spectra/{j:05d}.npy'
base = many([R / a / 'spectra' / f'{n:05d}.npy' for a, n in zip(NF.src[:2000], NF.srcnode[:2000])])[:, px]; key = {(r.node, r.offsets): r.job for r in J[J.kind.isin(['resp', 'pair'])].itertuples()}; Y = np.zeros((2000, 2 * ne, npx), np.float32)
def node(k):
    a = np.array([rd(f(key[(k, json.dumps({e: q * h}))]))[px] for e in E for q in (-1, 1)], np.float32).reshape(ne, 2, npx); return k, np.concatenate([(a[:, 1] - a[:, 0]) / (2 * h), (a[:, 1] + a[:, 0] - 2 * base[k][None]) / h ** 2])
with ThreadPoolExecutor(24) as ex:
    for k, y in ex.map(node, range(2000)): Y[k] = y
Xr = (NF[LAB].values[:2000] - LO) / (HI - LO) * sr; pn = G['pair_nodes']; PT = np.zeros((len(pn), len(pairs), npx), np.float32)
for i, k in enumerate(pn):
    for q, p in enumerate(pairs):
        a, b = p.split('-'); A, B = E.index(a), E.index(b); PT[i, q] = (rd(f(key[(k, json.dumps({a: HP, b: HP}))]))[px] - base[k] - sum(Y[k][x] * HP + .5 * Y[k][ne + x] * HP ** 2 for x in (A, B))) / HP ** 2
def save(nm, X, Yv):
    C0 = Cubic(X, np.zeros((len(X), 1))); np.savez(O / f'{nm}_meta.npz', X=X, c=C0.c, h=C0.h); W = np.zeros((len(X) + C0.m, Yv.shape[1]), np.float32)
    for i in range(0, Yv.shape[1], 20000): W[:, i:i + 20000] = lu_solve(C0.lu, np.vstack([Yv[:, i:i + 20000], np.zeros((C0.m, min(20000, Yv.shape[1] - i)))]), check_finite=False)
    np.save(O / f'{nm}_W.npy', W); say(nm, W.shape)
save('resp', Xr, Y.reshape(2000, -1)); save('pair', Xr[np.array(pn)], PT.reshape(len(pn), -1)); json.dump(dict(E=E, pairs=pairs), open(O / 'meta.json', 'w'))
Jf = J[J.kind == 'fresh']; S = many([f(j) for j in Jf.job])[:, px]; np.save(O / 'fresh_S.npy', S); Jf.to_csv(O / 'fresh_jobs.csv', index=False); NF.to_csv(O / 'nodes.csv', index=False); say('done')
