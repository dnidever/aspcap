"""Add cubic and quartic element-response terms (from the +-0.5 dex runs) to a saved SpectralModel.
usage: extend_model_hi.py <runs40> <model dir in> <model dir out> <K per term>"""
import json, sys; from pathlib import Path
R, MIN, MOUT, K = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4])
exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
sys.path.insert(0, str(Path(__file__).parent)); from aspcap_rbf.model import PCABlock, RBFInterpolator, SpectralModel
src = Path(__file__).with_name('build_spectral_model.py').read_text(); a = src.index('def top('); b = src.index('def full('); exec(src[a:b])
M = SpectralModel.load(MIN); E = list(M.elements); ne = len(E); h = .25; npx = len(M.wavelength); sc = json.load(open(R / 'resp_scales.json'))
Zs, Ys, ds = [], [], []
for d in ('fresp', 'fresp4', 'fresp3'):
    N = pd.read_csv(R / d / 'design/nodes.csv'); J = pd.read_csv(R / d / 'design/jobs.csv', keep_default_na=False); J5 = pd.read_csv(R / (d + '_05') / 'design/jobs.csv', keep_default_na=False)
    k1 = {(r.node, r.offsets): R / d / f'spectra/{r.job:05d}.npy' for r in J[J.kind == 'resp'].itertuples()}; k2 = {(r.node, r.offsets): R / (d + '_05') / f'spectra/{r.job:05d}.npy' for r in J5.itertuples()}
    for n in sorted(set(J5.node)):
        p = [k1.get((n, json.dumps({e: s * h}))) for e in E for s in (-1, 1)] + [k2.get((n, json.dumps({e: s * 2 * h}))) for e in E for s in (-1, 1)]
        if any(q is None or not q.exists() for q in p): continue
        f = many(p).astype(np.float64).reshape(2, ne, 2, npx); f0 = rd(R / N.src[n] / f'spectra/{int(N.srcnode[n]):05d}.npy').astype(np.float64)
        Rh = (f[0, :, 1] - f[0, :, 0]) / (2 * h); Qh = (f[0, :, 1] + f[0, :, 0] - 2 * f0) / h ** 2
        dp = f[1, :, 1] - f0 - Rh * 2 * h - Qh * 2 * h * h; dm = f[1, :, 0] - f0 + Rh * 2 * h - Qh * 2 * h * h
        Ys.append(np.concatenate([(dp - dm) / (2 * h ** 3), (dp + dm) / h ** 4]).astype(np.float32)); Zs.append((N.loc[n, list(M.labels)].values.astype(float) - M.lower) / (M.upper - M.lower)); ds.append(N.C[n] - N.alpha[n])
    say(d, len(Ys))
Y, Z, dd = np.array(Ys), np.array(Zs), np.array(ds); say('nodes with +-0.5 runs', len(Y)); basis = np.array([top(Y[:, i], K) for i in range(2 * ne)]).astype(np.float32); say('bases', basis.shape)
coef = np.einsum('nip,ikp->nik', Y, basis).reshape(len(Y), -1); recon = np.einsum('nik,ikp->nip', coef.reshape(len(Y), 2 * ne, K), basis); say('PCA truncation of T,U (relative rms)', float(np.sqrt(((recon - Y) ** 2).mean() / (Y ** 2).mean())))
TRN = {'A': lambda d: d < .05, 'B': lambda d: (d > -.2) & (d < DC), 'C': lambda d: d >= DC}
for reg in M.regions:
    m = TRN[reg['name']](dd); s = np.array(sc[reg['name']]); reg['resp_hi'] = PCABlock(RBFInterpolator.fit(Z[m], coef[m], s), basis); say('region', reg['name'], 'nodes', int(m.sum()))
    # leave-one-out style check on 10% of the nodes: effect of the new terms at +-0.5 dex
M.attrs['response_step'] = h; M.attrs['resp_hi_k'] = K; M.save(MOUT); say('saved', MOUT)
