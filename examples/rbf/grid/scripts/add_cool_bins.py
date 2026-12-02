"""Add a 2800-3000 K core bin to every region of a saved SpectralModel, trained on runs40/full4a plus the warmer nodes below 3200 K.
Label normalization is unchanged (Teff 2800 maps to a negative coordinate); attrs['label_min'] extends the fit bounds.
usage: add_cool_bins.py <runs40> <model in> <model out> <K>"""
import sys; from pathlib import Path
R, MIN, MOUT, K = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4])
exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
sys.path.insert(0, str(Path(__file__).parent)); from aspcap_rbf.model import PCABlock, SpectralModel
src = Path(__file__).with_name('build_spectral_model.py').read_text(); a = src.index('def top('); b = src.index('def full('); exec(src[a:b])
M = SpectralModel.load(MIN); TRN = {'A': lambda d: d < .05, 'B': lambda d: (d > -.2) & (d < DC), 'C': lambda d: d >= DC}
for reg in M.regions:
    X, F = [], []
    for nm in ('full1', 'full2', 'full3a', 'full3b', 'full4a'):
        N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); j = np.flatnonzero((N['set'].values != 'test') & z['ok'] & TRN[reg['name']]((N.C - N.alpha).values) & (N.Teff.values < 3200))
        j = j[[(R / nm / f'spectra/{k:05d}.npy').exists() for k in j]]
        if len(j): X.append((N[list(M.labels)].values[j] - M.lower) / (M.upper - M.lower)); F.append(many([R / nm / f'spectra/{k:05d}.npy' for k in j]))
    X, F = np.vstack(X), np.vstack(F); idx = np.arange(len(X))
    if len(idx) > CAP: idx = np.random.default_rng(5).choice(idx, CAP, replace=False)
    X, F = X[idx], F[idx]; s, cv = tune_region(X, F, np.arange(len(X)), np.array([.6, .2, .4, .5, .4, 1.2])); C = Cubic(X * s, F); mu = F.mean(0, dtype=np.float64); V = top(F - mu.astype(np.float32), K).astype(np.float32)
    blk = PCABlock.from_weights(X * s, C.W, s, C.c, C.h, V[None], mu[None]); reg['bins'] = [(2800., 3000., blk)] + [tuple(b) for b in reg['bins']]; say('region', reg['name'], 'cool nodes', len(X), 'scales', s.round(2), 'cv median max %.4f' % cv)
M.attrs['label_min'] = [float(v) for v in np.r_[M.lower[:5], 2800.]]; M.save(MOUT); say('saved', MOUT)
