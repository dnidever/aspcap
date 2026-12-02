"""PCA bases for the R=40,000 grid: (1) core log flux, (2) element responses R,Q. Reports truncation error on held-out/test spectra.
usage: pca40.py <runs40>"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
from scipy.linalg import eigh; from scipy.ndimage import gaussian_filter1d as gf
O = R / 'pca'; O.mkdir(exist_ok=True); sg = np.sqrt((1 / (22500 * 2.35482)) ** 2 - (1 / (40000 * 2.35482)) ** 2) / np.log(10 ** 3e-6)
X, F, d, T, w = load_cores(R, ['full1', 'full2', 'full3a', 'full3b']); say('core', F.shape)
mu = F.mean(0, dtype=np.float64); C = np.zeros((F.shape[1],) * 2)
for i in range(0, len(F), 8192): Z = F[i:i + 8192] - mu; C += Z.T @ Z
ev, V = eigh(C, subset_by_index=[F.shape[1] - 1500, F.shape[1] - 1]); V = V[:, ::-1].T; say('core eig done; variance fractions beyond K', {k: float(1 - ev[::-1][:k].sum() / np.trace(C)) for k in (50, 100, 200, 400, 800)}); np.savez(O / 'core_pca.npz', mean=mu, basis=V[:1000].astype(np.float32), ev=ev[::-1][:1000])
tF, td, tT = [], [], []
for nm in ('full1', 'full3a'):
    N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); j = np.flatnonzero((N['set'] == 'test').values & z['ok']); tF.append(many([R / nm / f'spectra/{k:05d}.npy' for k in j])); td.append((N.C - N.alpha).values[j]); tT.append(N.Teff.values[j])
tF, td, tT = np.vstack(tF), np.concatenate(td), np.concatenate(tT); f0 = np.exp(tF)
for K in (100, 200, 300, 500, 800):
    c = (tF - mu) @ V[:K].T; e = np.exp(c @ V[:K] + mu) - f0; tab(f'core K={K} d<=0', e, td <= 0); tab(f'core K={K} d>0', e, td > 0); tab(f'core K={K} Teff<3500', e, tT < 3500); es = gf(e, sg, axis=1); tab(f'core K={K} d<=0 smoothed', es, td <= 0); tab(f'core K={K} d>0 smoothed', es, td > 0)
del F, C
src = Path(__file__).with_name('big_resp_final.py').read_text(); a = src.index('D3 = json.load'); b = src.index("scales = {}\nfor side"); exec(src[a:b]); good = np.flatnonzero(gO); Yr = YO[good].reshape(-1, npx)[::1]; m = np.abs(Yr).max(1) > 0; mu_r = np.zeros(npx); Cr = np.zeros((npx, npx))
for i in range(0, len(Yr), 8192): Z = Yr[i:i + 8192].astype(np.float64); Cr += Z.T @ Z
ev, V = eigh(Cr, subset_by_index=[npx - 1200, npx - 1]); V = V[:, ::-1].T; say('resp eig done'); np.savez(O / 'resp_pca.npz', basis=V[:1000].astype(np.float32), ev=ev[::-1][:1000])
for K in (100, 200, 400, 800):
    e = []
    for k in good[::40]:
        y = YO[k]; o = np.array([.3, -.4, .25, -.3, .4, -.2, .3, -.3, .35, -.35, .3, .3, -.3, .3]); yy = (y @ V[:K].T) @ V[:K]; e.append(np.abs(np.exp(o @ y[:ne] + .5 * o ** 2 @ y[ne:]) - np.exp(o @ yy[:ne] + .5 * o ** 2 @ yy[ne:])).max())
    say('resp K', K, 'all-element max error, nodes sample: median %.5f p90 %.5f' % (np.median(e), np.percentile(e, 90)))
