"""Add element responses computed separately (resp_new_design.py runs) to a saved SpectralModel, as a new response group.
R, Q from the +-0.25 dex runs at every response node; T, U (cubic/quartic, vanishing at +-0.25) from the +-0.5 dex runs.
usage: add_elements_model.py <runs40> <tag> <model in> <model out> <K quadratic> <K hi> <El> [<El> ...]"""
import json, sys; from pathlib import Path
R, TAG, MIN, MOUT, K, KH, NEW = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7:]
exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
sys.path.insert(0, str(Path(__file__).parent)); from aspcap_rbf.model import PCABlock, RBFInterpolator, SpectralModel
src = Path(__file__).with_name('build_spectral_model.py').read_text(); a = src.index('def top('); b = src.index('def full('); exec(src[a:b])
M = SpectralModel.load(MIN); ne = len(NEW); h = .25; npx = len(M.wavelength); sc = json.load(open(R / 'resp_scales.json'))
YQ, ZQ, dQ, YH, ZH, dH = [], [], [], [], [], []
for d in ('fresp', 'fresp4', 'fresp3'):
    D = R / f'{d}_{TAG}'; N = pd.read_csv(D / 'design/nodes.csv'); J = pd.read_csv(D / 'design/jobs.csv', keep_default_na=False)
    key = {(r.node, r.offsets): D / f'spectra/{r.job:05d}.npy' for r in J.itertuples()}
    for n in sorted(set(J.node)):
        p1 = [key.get((n, json.dumps({e: s * h}))) for e in NEW for s in (-1, 1)]
        if any(q is None or not q.exists() for q in p1): continue
        f1 = many(p1).astype(np.float64).reshape(ne, 2, npx); f0 = rd(R / N.src[n] / f'spectra/{int(N.srcnode[n]):05d}.npy').astype(np.float64)
        Rh = (f1[:, 1] - f1[:, 0]) / (2 * h); Qh = (f1[:, 1] + f1[:, 0] - 2 * f0) / h ** 2; z = (N.loc[n, list(M.labels)].values.astype(float) - M.lower) / (M.upper - M.lower)
        YQ.append(np.concatenate([Rh, Qh]).astype(np.float32)); ZQ.append(z); dQ.append(N.C[n] - N.alpha[n])
        p2 = [key.get((n, json.dumps({e: s * 2 * h}))) for e in NEW for s in (-1, 1)]
        if all(q is not None and q.exists() for q in p2):
            f2 = many(p2).astype(np.float64).reshape(ne, 2, npx); dp = f2[:, 1] - f0 - Rh * 2 * h - Qh * 2 * h * h; dm = f2[:, 0] - f0 + Rh * 2 * h - Qh * 2 * h * h
            YH.append(np.concatenate([(dp - dm) / (2 * h ** 3), (dp + dm) / h ** 4]).astype(np.float32)); ZH.append(z); dH.append(dQ[-1])
    say(d, len(YQ), len(YH))
TRN = {'A': lambda d: d < .05, 'B': lambda d: (d > -.2) & (d < DC), 'C': lambda d: d >= DC}
def group(Y, Z, dd, k):
    Y, Z, dd = np.array(Y), np.array(Z), np.array(dd); basis = np.array([top(Y[:, i], k) for i in range(Y.shape[1])]).astype(np.float32)
    coef = np.einsum('nip,ikp->nik', Y, basis); recon = np.einsum('nik,ikp->nip', coef, basis); say('PCA truncation (relative rms)', float(np.sqrt(((recon - Y) ** 2).mean() / (Y ** 2).mean())))
    for i, e in enumerate(NEW): say(e, 'R signal: median max |R*0.25| %.4f' % np.median(np.abs(Y[:, i] * h).max(1)))
    return basis, coef.reshape(len(Y), -1), Z, dd
bq, cq, zq, ddq = group(YQ, ZQ, dQ, K); bh, ch, zh, ddh = group(YH, ZH, dH, KH); blocks = []
for reg in M.regions:
    s = np.array(sc[reg['name']]); m, mh = TRN[reg['name']](ddq), TRN[reg['name']](ddh)
    blocks.append(dict(resp=PCABlock(RBFInterpolator.fit(zq[m], cq[m], s), bq), resp_hi=PCABlock(RBFInterpolator.fit(zh[mh], ch[mh], s), bh))); say('region', reg['name'], int(m.sum()), int(mh.sum()))
M.add_elements(NEW, blocks); M.save(MOUT); say('saved', MOUT, M.elements)
