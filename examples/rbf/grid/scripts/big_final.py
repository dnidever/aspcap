"""Final analysis of the 300k grid. usage: big_final.py <runs>"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
sc = json.load(open(R / 'region_scales.json')); X, F, d, T, w = load_cores(R, ['full1', 'full2', 'full3a', 'full3b']); say('total core', len(X)); rng = np.random.default_rng(4)
# held-out tests: full1 (d<=0) and full3a (d>0)
tX, tF, td, tT, tw, tn = [], [], [], [], [], []
for nm in ('full1', 'full3a'):
    N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); j = np.flatnonzero((N['set'] == 'test').values & z['ok']); j = j[[(R / nm / f'spectra/{k:05d}.npy').exists() for k in j]]; tX.append((N[LAB].values[j] - LO) / (HI - LO)); tF.append(many([R / nm / f'spectra/{k:05d}.npy' for k in j])); td.append((N.C - N.alpha).values[j]); tT.append(N.Teff.values[j]); tw.append(z['w3'][j]); tn += [(nm, k) for k in j]
tX, tF, td, tT, tw = np.vstack(tX), np.vstack(tF), np.concatenate(td), np.concatenate(tT), np.concatenate(tw); P = np.zeros_like(tF); out = np.zeros(len(tX), bool)
for r in REG:
    it = np.flatnonzero(region_train(d, T, r)); ev = np.flatnonzero(region_eval(td, tT, r)); tr = it if len(it) <= CAP else rng.choice(it, CAP, replace=False); s = np.array(sc[f'{r[0]}{r[1]}']); C = Cubic(X[tr] * s, F[tr])
    for i in range(0, len(ev), 200): P[ev[i:i + 200]] = C(tX[ev[i:i + 200]] * s)
    say('region', r, 'train', len(tr), 'of', len(it), 'test', len(ev)); del C
e = np.exp(P) - np.exp(tF); dd = td
def lab(nm, m):
    if m.sum() > 9: tab(nm, e, m)
lab('all', np.ones(len(td), bool)); lab('clean atm', tw < .1); lab('fallback>50%', tw > .5)
for nm, a, b in (('d<=0 (C/O<=0.54)', -9, 0), ('0<d<0.268', 0, .268), ('0.268<=d<0.6 (C/O 1-2.1)', .268, .6), ('d>=0.6', .6, 9)):
    m = (dd > a) & (dd <= b) if a == -9 else (dd >= a) & (dd < b); lab(nm, m); lab('    and clean', m & (tw < .1))
for nm, a, b in (('Teff 3000-3500', 3000, 3500), ('3500-4000', 3500, 4000), ('4000-4500', 4000, 4500), ('4500-5500', 4500, 5501)): lab(nm, (tT >= a) & (tT < b)); lab('    d<=0', (tT >= a) & (tT < b) & (dd <= 0)); lab('    d>=0.268', (tT >= a) & (tT < b) & (dd >= .268))
pd.DataFrame(dict(nm=[t[0] for t in tn], node=[t[1] for t in tn], d=dd, Teff=tT, w3=tw, max=np.abs(e).max(1), rms=np.sqrt((e ** 2).mean(1)))).to_csv(R / 'big_core_errors.csv', index=False, float_format='%.5g')
np.save(R / 'core_pred_P.npy', P); pd.DataFrame(dict(nm=[t[0] for t in tn], node=[t[1] for t in tn])).to_csv(R / 'core_pred_nodes.csv', index=False)
# the same errors after smoothing to R = 22,500 (LSF-convolved model and truth; normalized flux)
from scipy.ndimage import gaussian_filter1d as gf
sg = np.sqrt((1 / (22500 * 2.35482)) ** 2 - (1 / (40000 * 2.35482)) ** 2) / np.log(10 ** 3e-6); e = np.exp(P) - np.exp(tF); e = gf(np.exp(P), sg, axis=1) - gf(np.exp(tF), sg, axis=1); say('--- after smoothing to R=22,500')
lab('all', np.ones(len(td), bool)); lab('clean atm', tw < .1)
for nm, a, b in (('d<=0', -9, 0), ('0<d<0.268', 0, .268), ('0.268<=d<0.6', .268, .6), ('d>=0.6', .6, 9)): m = (dd > a) & (dd <= b) if a == -9 else (dd >= a) & (dd < b); lab(nm, m)
for nm, a, b in (('Teff 3000-3500', 3000, 3500), ('3500-4000', 3500, 4000), ('4000-4500', 4000, 4500), ('4500-5500', 4500, 5501)): lab(nm, (tT >= a) & (tT < b))
