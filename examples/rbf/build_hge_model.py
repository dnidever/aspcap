"""Compress the R=40,000 grid weights into an aspcap.rbf SpectralModel and validate it on held-out and all-element spectra.
usage: build_spectral_model.py <runs40> <core K> <resp K> <pair K> <out dir>"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); KC, KR, KP = map(int, sys.argv[2:5]); OUT = Path(sys.argv[5]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
sys.path.insert(0, str(Path(__file__).parent)); from aspcap_rbf.model import PCABlock, SpectralModel
from scipy.linalg import eigh; from scipy.ndimage import gaussian_filter1d as gf
A = R / 'abund'; EDG = [3000., 3400., 3700., 4100., 4600., 5501.]; TRN = {'A': lambda d: d < .05, 'B': lambda d: (d > -.2) & (d < DC), 'C': lambda d: d >= DC}; MAR = {'A': 150, 'B': 250, 'C': 250}; DR = {'A': (-np.inf, 0.), 'B': (0., DC), 'C': (DC, np.inf)}
src = Path(__file__).with_name('big_resp_final.py').read_text(); a = src.index('D3 = json.load'); b = src.index("scales = {}\nfor side"); exec(src[a:b]); m3 = src.index('def lu_for'); m4 = src.index('cpn = pd.read_csv'); exec(src[m3:m4])
def top(Y, k, its=4):   # leading right singular vectors of Y (n, npx) by randomized subspace iteration (float32 products, float64 QR)
    if min(Y.shape) <= k + 60: return np.linalg.svd(Y.astype(np.float64), full_matrices=False)[2][:k]
    Q = np.random.default_rng(0).standard_normal((Y.shape[1], k + 50)).astype(np.float32)
    for _ in range(its + 1): Q = np.linalg.qr((Y @ Q).astype(np.float64))[0].astype(np.float32); Q = np.linalg.qr((Y.T @ Q).astype(np.float64))[0].astype(np.float32)
    B = (Y @ Q).astype(np.float64); V = np.linalg.eigh(B.T @ B)[1][:, ::-1][:, :k].T; return np.linalg.qr((V @ Q.T.astype(np.float64)).T)[0].T
def full(v, k): return v if len(v) == k else np.vstack([v, np.zeros((k - len(v), v.shape[1]))])
good = np.flatnonzero(gO); rb = np.array([full(top(YO[good, i], KR), KR) for i in range(2 * ne)]); pb = np.array([full(top(P_['A'][1][:, q], KP), KP) for q in range(len(pairs))]); say('response and pair bases', rb.shape, pb.shape); del YO
regions = []
for g in 'ABC':
    bins = []
    for k in range(5):
        F = []
        for nm in ('full1', 'full2', 'full3a', 'full3b'):
            N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); j = np.flatnonzero((N['set'].values != 'test') & z['ok'] & TRN[g]((N.C - N.alpha).values) & (N.Teff.values > EDG[k] - MAR[g]) & (N.Teff.values < EDG[k + 1] + MAR[g]))
            if len(j): F.append(many([R / nm / f'spectra/{q:05d}.npy' for q in j]))
        F = np.vstack(F); mu = F.mean(0, dtype=np.float64); F -= mu.astype(np.float32); V = top(F, KC); del F
        m = np.load(A / f'core_{g}{k}_meta.npz'); bins.append((EDG[k], EDG[k + 1], PCABlock.from_weights(m['X'], np.load(A / f'core_{g}{k}_W.npy'), m['s'], m['c'], m['h'], V[None], mu[None]))); say('core', g, k)
    m = np.load(A / f'resp_{g}_meta.npz'); r = PCABlock.from_weights(m['X'], np.load(A / f'resp_{g}_W.npy', mmap_mode='r'), m['s'], m['c'], m['h'], rb); p = None
    if g == 'A': m = np.load(A / 'pair_A_meta.npz'); p = PCABlock.from_weights(m['X'], np.load(A / 'pair_A_W.npy', mmap_mode='r'), m['s'], m['c'], m['h'], pb)
    for q in bins: q[2].basis = q[2].basis.astype(np.float32)
    r.basis = r.basis.astype(np.float32)
    if p is not None: p.basis = p.basis.astype(np.float32)
    regions.append(dict(name=g, d_range=DR[g], bins=bins, resp=r, pair=p)); say('region', g)
M = SpectralModel(np.load(R / 'full1/spectra/wave.npy'), LAB, LO, HI, E, regions, [p.split('-') for p in pairs], dict(frame='vacuum', resolution=40000, core_k=KC, resp_k=KR, pair_k=KP, response_bases='per element, shared by regions')); M.save(OUT); say('saved', sum(f.stat().st_size for f in OUT.iterdir()) / 1e9, 'GB')
M = SpectralModel.load(OUT); sg = np.sqrt((1 / (22500 * 2.35482)) ** 2 - (1 / (40000 * 2.35482)) ** 2) / np.log(10 ** 3e-6); rng = np.random.default_rng(3)
for nm, kind, reg in (('fresp', 'fresh', 'A'), ('fresp3', 'fresh', 'BC')):
    N = pd.read_csv(R / nm / 'design/nodes.csv').set_index('node'); J = pd.read_csv(R / nm / 'design/jobs.csv', keep_default_na=False); J = J[J.kind == kind].sample(300, random_state=1); t0_ = time.time(); X = N.loc[J.node, LAB].values; off = [[json.loads(o)[e] for e in E] for o in J.offsets]; pred = np.array([M.evaluate(x, o) for x, o in zip(X, off)]); p0 = np.array([M.evaluate(x) for x in X]); say('ms per evaluation', 1000 * (time.time() - t0_) / 600)
    tr = np.exp(many([R / nm / f'spectra/{j:05d}.npy' for j in J.job])); ct = np.exp(many([src_path(nm, k) for k in J.node])); tt = time.time(); [M.evaluate(x, o, derivative=True) for x, o in zip(X[:20], off[:20])]; say('ms with derivatives', 50 * (time.time() - tt)); d_ = X[:, 0] - X[:, 2]
    for lab_, f_, t_ in (('core', p0, ct), ('core+responses', pred, tr)):
        for tag, m in (('all', d_ < 9), ('d<.268', d_ < DC), ('d>=.268', d_ >= DC)):
            if m.sum() > 9: tab(f'{nm} {lab_} {tag} R=40k', (f_ - t_)[m]); tab(f'{nm} {lab_} {tag} 22.5k', (gf(f_, sg, axis=1) - gf(t_, sg, axis=1))[m])
