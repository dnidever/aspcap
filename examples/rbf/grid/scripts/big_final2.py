"""Core models for the 300k grid, refit without crossing the C/O = 1 kink. Regions in d = [C/M]-[a/M] with no shared training across d = DK;
each region split in overlapping Teff bins so that every node is used (<= 45k per fit). usage: big_final2.py <runs>"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
X, F, d, T, w = load_cores(R, ['full1', 'full2', 'full3a', 'full3b']); say('total core', len(X), 'fallback>50%%: %.3f' % (w > .5).mean()); sc = json.load(open(R / 'region_scales.json')); rng = np.random.default_rng(4); DK = .268
tX, tF, td, tT, tw = [], [], [], [], []
for nm in ('full1', 'full3a'):
    N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); j = np.flatnonzero((N['set'] == 'test').values & z['ok']); j = j[[(R / nm / f'spectra/{k:05d}.npy').exists() for k in j]]; tX.append((N[LAB].values[j] - LO) / (HI - LO)); tF.append(many([R / nm / f'spectra/{k:05d}.npy' for k in j])); td.append((N.C - N.alpha).values[j]); tT.append(N.Teff.values[j]); tw.append(z['w3'][j])
tX, tF, td, tT, tw = np.vstack(tX), np.vstack(tF), np.concatenate(td), np.concatenate(tT), np.concatenate(tw); P = np.full_like(tF, np.nan)
EDG = [3000., 3400., 3700., 4100., 4600., 5501.]
def run(name, train, ev, mar, nodes_filter=None):
    for k in range(len(EDG) - 1):
        lo, hi = EDG[k], EDG[k + 1]; e = np.flatnonzero(ev & (tT >= lo) & (tT < hi)); it = np.flatnonzero(train & (T > lo - mar) & (T < hi + mar))
        if not len(e) or len(it) < 500: continue
        if len(it) > CAP: it = rng.choice(it, CAP, replace=False)
        s, b = tune_region(X, F, it, np.array([.75, .3, .5, .6, .3, 1.2])); C = Cubic(X[it] * s, F[it])
        for i in range(0, len(e), 200): P[e[i:i + 200]] = C(tX[e[i:i + 200]] * s)
        say(name, f'Teff {lo:.0f}-{hi:.0f}', 'train', len(it), 'test', len(e), 'scales', s.round(2), 'CV %.5f' % b); del C
run('d<=0 fit (train d<0.05)', d < .05, td <= 0, 150); run('0<d<.268 (train -.2<d<.268)', (d > -.2) & (d < DK), (td > 0) & (td < DK), 250); run('d>=.268 (train d>=.268)', d >= DK, td >= DK, 250)
print('missing', np.isnan(P).any(1).sum())
def report(tag, smooth):
    from scipy.ndimage import gaussian_filter1d as gf
    sg = np.sqrt((1 / (22500 * 2.35482)) ** 2 - (1 / (40000 * 2.35482)) ** 2) / np.log(10 ** 3e-6); ok = ~np.isnan(P).any(1); e = np.exp(P[ok]) - np.exp(tF[ok]) if not smooth else gf(np.exp(P[ok]), sg, axis=1) - gf(np.exp(tF[ok]), sg, axis=1); dd, TT, ww = td[ok], tT[ok], tw[ok]; say('---', tag)
    for nm, m in (('d<=0', dd <= 0), ('d<=0 clean', (dd <= 0) & (ww < .1)), ('0<d<.268', (dd > 0) & (dd < DK)), ('.268<=d<.6', (dd >= DK) & (dd < .6)), ('d>=.6', dd >= .6), ('Teff<3500 d<=0', (TT < 3500) & (dd <= 0)), ('Teff<3500 d>0', (TT < 3500) & (dd > 0)), ('Teff>=4000 d>0', (TT >= 4000) & (dd > 0))):
        if m.sum() > 9: tab(nm, e[m])
report('R = 40,000', False); report('smoothed to 22,500', True)
np.save(R / 'core_pred_P2.npy', P)
