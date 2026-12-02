"""Save model weights for the R=40,000 grid. usage: ab40_prep.py <runs40> core <region A|B|C> <teff bin 0-4>   |   ab40_prep.py <runs40> resp"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
O = R / 'abund'; O.mkdir(exist_ok=True); EDG = [3000., 3400., 3700., 4100., 4600., 5501.]; TRN = {'A': lambda d: d < .05, 'B': lambda d: (d > -.2) & (d < DC), 'C': lambda d: d >= DC}; MAR = {'A': 150, 'B': 250, 'C': 250}
if sys.argv[2] == 'core':
    g, k = sys.argv[3], int(sys.argv[4]); X, F = [], []
    for nm in ('full1', 'full2', 'full3a', 'full3b'):
        N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); dd = (N.C - N.alpha).values; m = (N['set'].values != 'test') & z['ok'] & TRN[g](dd) & (N.Teff.values > EDG[k] - MAR[g]) & (N.Teff.values < EDG[k + 1] + MAR[g]); j = np.flatnonzero(m); j = j[[(R / nm / f'spectra/{q:05d}.npy').exists() for q in j]] if len(j) else j
        if len(j): X.append((N[LAB].values[j] - LO) / (HI - LO)); F.append(many([R / nm / f'spectra/{q:05d}.npy' for q in j]))
    X, F = np.vstack(X), np.vstack(F); idx = np.arange(len(X))
    if len(idx) > CAP: idx = np.random.default_rng(4).choice(idx, CAP, replace=False)
    X, F = X[idx], F[idx]; s, b = tune_region(X, F, np.arange(len(X)), np.array([.75, .3, .5, .6, .3, 1.2])); C = Cubic(X * s, F); np.save(O / f'core_{g}{k}_W.npy', C.W); np.savez(O / f'core_{g}{k}_meta.npz', X=X * s, c=C.c, h=C.h, s=s); say('core', g, k, 'nodes', len(X), 'scales', s.round(2), 'cv', b)
else:
    src = Path(__file__).with_name('big_resp_final.py').read_text(); a = src.index('D3 = json.load'); b = src.index("scales = {}\nfor side"); exec(src[a:b]); scales = json.load(open(R / 'resp_scales.json')); m3 = src.index('def lu_for'); m4 = src.index('cpn = pd.read_csv'); exec(src[m3:m4])
    for sd in 'ABC':
        idx = np.flatnonzero(region_resp(sd)); s = np.array(scales[sd]); Xs = XO[idx] * s; C0 = Cubic(Xs, np.zeros((len(Xs), 1))); W = np.zeros((len(Xs) + C0.m, 2 * ne * npx), np.float32)
        for i in range(2 * ne): W[:, i * npx:(i + 1) * npx] = lu_solve(C0.lu, np.vstack([YO[idx, i], np.zeros((C0.m, npx))]), check_finite=False)
        np.save(O / f'resp_{sd}_W.npy', W); np.savez(O / f'resp_{sd}_meta.npz', X=Xs, c=C0.c, h=C0.h, s=s); say('resp', sd, W.shape); del W
    X, PT = P_['A']; s = np.array(scales['A']); C0 = Cubic(X * s, np.zeros((len(X), 1))); W = np.zeros((len(X) + C0.m, len(pairs) * npx), np.float32)
    for q in range(len(pairs)): W[:, q * npx:(q + 1) * npx] = lu_solve(C0.lu, np.vstack([PT[:, q], np.zeros((C0.m, npx))]), check_finite=False)
    np.save(O / 'pair_A_W.npy', W); np.savez(O / 'pair_A_meta.npz', X=X * s, c=C0.c, h=C0.h, s=s); json.dump(dict(E=E, pairs=pairs), open(O / 'meta.json', 'w')); say('pairs', W.shape)
