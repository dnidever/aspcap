"""Core RBF error of the cool extension on its held-out points, with warmer neighbours (<3400 K) added. usage: cool_core.py <runs40>"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
from scipy.ndimage import gaussian_filter1d as gf
X, F, d, T, w = load_cores(R, ['full1', 'full2', 'full3a', 'full3b', 'full4a']) if False else (None,) * 5
Xs, Fs, ds, ws = [], [], [], []
for nm in ('full1', 'full2', 'full3a', 'full3b', 'full4a'):
    N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); j = np.flatnonzero((N['set'].values != 'test') & z['ok'] & (N.Teff.values < 3250) & (N.logg.values < 1.5)); j = j[[(R / nm / f'spectra/{k:05d}.npy').exists() for k in j]]
    if len(j): Xs.append((N[LAB].values[j] - LO) / (HI - LO)); Fs.append(many([R / nm / f'spectra/{k:05d}.npy' for k in j])); ds.append((N.C - N.alpha).values[j]); ws.append(z['w3'][j]); say(nm, len(j))
X, F, d, w = np.vstack(Xs), np.vstack(Fs), np.concatenate(ds), np.concatenate(ws); N = pd.read_csv(R / 'full4a/design/nodes.csv'); z = np.load(R / 'full4a/design/atm_nodes.npz'); j = np.flatnonzero((N['set'] == 'test').values & z['ok']); tX = (N[LAB].values[j] - LO) / (HI - LO); tF = many([R / f'full4a/spectra/{k:05d}.npy' for k in j]); td = (N.C - N.alpha).values[j]; tw = z['w3'][j]; tT = N.Teff.values[j]; tg = N.logg.values[j]; P = np.zeros_like(tF); sg = np.sqrt((1 / (22500 * 2.35482)) ** 2 - (1 / (40000 * 2.35482)) ** 2) / np.log(10 ** 3e-6)
for nm, tr, ev in (('d<=0', d < .05, td <= 0), ('0<d<.268', (d > -.2) & (d < DC), (td > 0) & (td < DC)), ('d>=.268', d >= DC, td >= DC)):
    it = np.flatnonzero(tr); it = it if len(it) <= CAP else np.random.default_rng(1).choice(it, CAP, replace=False); s, b = tune_region(X, F, it); P[ev] = Cubic(X[it] * s, F[it])(tX[ev] * s); say(nm, 'train', len(it), 'test', ev.sum(), s.round(2), b)
e = gf(np.exp(P), sg, axis=1) - gf(np.exp(tF), sg, axis=1); edge = np.minimum.reduce([tX[:, :4].min(1), 1 - tX[:, :4].max(1)])
for nm, m in (('d<=0', td <= 0), ('0<d<.268', (td > 0) & (td < DC)), ('d>=.268', td >= DC), ('d<=0 fallback<10%', (td <= 0) & (tw < .1)), ('d<=0 fallback>50%', (td <= 0) & (tw > .5)), ('d<=0 logg<0', (td <= 0) & (tg < 0)), ('d<=0 logg 0-.5', (td <= 0) & (tg >= 0) & (tg < .5)), ('d<=0 logg>=.5', (td <= 0) & (tg >= .5)), ('d<=0 T<2900', (td <= 0) & (tT < 2900)), ('d<=0 T 2900-3050', (td <= 0) & (tT >= 2900)), ('d<=0, >=5% from chem edges', (td <= 0) & (edge > .05)), ('   and fallback<10%', (td <= 0) & (edge > .05) & (tw < .1))):
    if m.sum() > 9: tab(nm + ' (22.5k)', e[m])
