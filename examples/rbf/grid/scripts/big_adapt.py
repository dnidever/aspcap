"""Choose 75,000 more core nodes (quotas 60k d<=0, 8k 0<d<.268, 7k above), density proportional to the CV error of the regional RBFs. usage: big_adapt.py <runs> <out full3b>"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
from scipy.spatial import cKDTree; from scipy.stats import qmc
O = Path(sys.argv[2]); (O / 'design').mkdir(parents=True, exist_ok=True); X, F, d, T, w = load_cores(R, (sys.argv[3].split(',') if len(sys.argv) > 3 else ['full1', 'full2', 'full3a'])); say('cores', len(X)); rng = np.random.default_rng(0); err = np.full(len(X), np.nan); sc = {}
for r in REG:
    it = np.flatnonzero(region_train(d, T, r))
    if len(it) < 500: continue
    s, b = tune_region(X, F, it); sc[r] = s; say(r, 'n', len(it), 'scales', s.round(2), 'cv median max %.5f' % b); ev = np.flatnonzero(region_eval(d, T, r)); p = rng.permutation(ev)
    for k in range(5):
        te = p[k::10]; m = np.ones(len(X), bool); m[te] = False; tr = it[m[it]]
        if len(tr) > CAP: tr = rng.choice(tr, CAP, replace=False)
        e = np.abs(np.exp(Cubic(X[tr] * s, F[tr][:, ::8])(X[te] * s)) - np.exp(F[te][:, ::8])); err[te] = np.sqrt((e ** 2).mean(1))
    say(r, 'CV rms median', np.nanmedian(err[ev]))
np.savez(O / 'cv.npz', X=X, d=d, T=T, err=err, scales=json.dumps({f'{a}{b}': list(v) for (a, b), v in sc.items()})); json.dump({f'{a}{b}': list(v) for (a, b), v in sc.items()}, open(R / 'region_scales.json', 'w'))
T_core = T.copy(); src = Path(__file__).with_name('full_design.py').read_text(); sys.argv = ['x', str(O), str(Path(__file__).with_name('axes.json'))]; i0 = src.index('A = json.load'); i1 = src.index('def take'); exec(src[i0:i1]); T = T_core; g = qmc.Sobol(6, scramble=True, seed=34); cand = np.zeros((0, 6))
while len(cand) < 400000: x = LO + g.random(65536) * (HI - LO); cand = np.vstack([cand, x[infoot(x)]])
cand = cand[:400000]; ok = np.isfinite(err) & (w < .5); Z = (cand - LO) / (HI - LO); L = np.zeros(len(cand)); dc = cand[:, 0] - cand[:, 2]; Tc = cand[:, 5]
for r in REG:
    if r not in sc: continue
    m = ok & region_eval(d, T, r); q = region_eval(dc, Tc, r); tr = cKDTree(X[m] * sc[r]); dd, i = tr.query(Z[q] * sc[r], k=16); wt = 1 / (dd ** 2 + 1e-4); L[q] = np.exp((wt * np.log(np.maximum(err[m][i], 1e-7))).sum(1) / wt.sum(1))
ww = np.clip(L, np.percentile(L, 20), np.percentile(L, 99.5)); new = []
for lo_, hi_, n_ in ((-9, 0, 60000), (0, .268, 8000), (.268, 9, 7000)):
    q_ = (dc > lo_) & (dc <= hi_) if lo_ > -5 else dc <= 0; idx = np.flatnonzero(q_); p_ = np.where(np.isfinite(ww[idx]) & (ww[idx] > 0), ww[idx], 1e-12); p_ /= p_.sum(); new.append(cand[np.random.default_rng(6).choice(idx, min(n_, len(idx)), replace=False, p=p_)])
new = np.vstack(new); new = new[np.random.default_rng(7).permutation(len(new))]; M = pd.DataFrame(new, columns=LAB); M['set'] = 'core3b'; M['node'] = np.arange(len(M)); M.to_csv(O / 'design/nodes.csv', index=False, float_format='%.5f'); pd.DataFrame(dict(job=np.arange(len(M)), node=np.arange(len(M)), kind='core3b', offsets='')).to_csv(O / 'design/jobs.csv', index=False); dd = M.C - M.alpha; say('3b nodes d<=0 %.2f, 0-.268 %.2f, .268-.6 %.2f, >.6 %.2f' % ((dd <= 0).mean(), ((dd > 0) & (dd < .268)).mean(), ((dd >= .268) & (dd < .6)).mean(), (dd >= .6).mean()), 'Teff q', M.Teff.quantile([.1, .5, .9]).round(0).tolist())
