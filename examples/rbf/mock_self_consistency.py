import sys, os, json, glob, time; sys.path[:0] = ['.']
import numpy as np, pandas as pd; from astropy.io import fits; from scipy import sparse
from aspcap import lsf as alsf; from aspcap._apstar_lsf import evaluate_lsf_table; from aspcap.airvac import airtovac; from aspcap.rbf import *
H = os.path.expanduser('~/hge-models/'); R = H + os.environ.get('MOCK', 'mock'); M = SpectralModel.load(H + os.environ.get('MODEL', 'model_200')); OUT = R + '/mock_results_%s%s.csv' % (os.environ.get('MODEL', 'model_200'), os.environ.get('OUT_TAG', '')); ap = os.environ.get('APSTAR_LSF', H + 'mock/apStar-one-visit.fits')
k, w = alsf.from_apstar(ap, resolving_power=40000); tab = fits.getdata(ap, 'LSF TABLE'); x0, st = np.log10(w[0]), np.log10(w[1] / w[0]); lf = np.arange(np.log10(15120.), np.log10(17000.), 2e-7); fine = 10 ** lf; px = (lf - x0) / st
# brute-force LSF matrix on the fine grid: rows = apStar pixels; line at fine[j] seen in pixel i (independent of the matching kernels and of R = 40,000)
fn = H + 'mock/lsfmat.npz'
if os.path.exists(fn): B = sparse.load_npz(fn)
else:
    rows, cols, vals = [], [], []; half = 18.; per = st / 2e-7
    for a in range(0, len(fine), 4000):
        c = px[a:a + 4000]; i0 = np.rint(c).astype(int); off = np.arange(-18, 19)[None] + (i0 - c)[:, None]; v = np.nan_to_num(evaluate_lsf_table(tab, 0, c, off)).reshape(len(c), 37); ii = i0[:, None] + np.arange(-18, 19); g = (ii >= 0) & (ii < len(w)) & (v != 0); rows.append(ii[g]); cols.append(np.broadcast_to(np.arange(a, a + len(c))[:, None], ii.shape)[g]); vals.append(v[g])
    B = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(w), len(fine))); s = np.asarray(B.sum(1)).ravel(); B = sparse.diags(np.where(s > .5 * np.median(s[s > 0]), 1 / np.where(s > 0, s, 1), 0)) @ B; sparse.save_npz(fn, B)
Mk = kernel_matrix(k, w, M.wavelength); SEG = [(15152, 15806), (15860, 16430), (16476, 16952)]; good = (np.diff(Mk.indptr) > 0) & (np.diff(B.tocsr().indptr) > 50) & np.any([(w > a) & (w < b) for a, b in SEG], 0); N = pd.read_csv(R + '/design/nodes.csv'); D = json.load(open(R + '/design/offsets.json')); E = D['E']; assert tuple(E) == M.elements; rng = np.random.default_rng(5); al = {'Mg', 'Si', 'S', 'Ca', 'Ti'}; LAB = list(M.labels); print('usable pixels', good.sum())
lib = np.loadtxt(os.environ.get('LIB', H + 'mock/lib.csv'), delimiter=','); L = StartLibrary(M, Mk, lib); rows = []
for q in sorted(glob.glob(R + '/raw/*.npz')):
    j = int(os.path.basename(q)[:3]); z = np.load(q); wv = airtovac(z['wair']); f = np.interp(fine, wv, z['flux']); c = np.interp(fine, airtovac(z['wc']), z['cont']); obs, cont = B @ f, B @ c; t = N.loc[j, LAB].values.astype(float); ot = np.array(D['offsets'][j]); tr = M.evaluate(t, ot); ed = np.abs((Mk @ tr - obs / np.where(cont > 0, cont, 1)))[good]
    shape = 1 + sum(a * np.sin(b * (w - 16000) / 900 + p) for a, b, p in zip([.12, .05, .02], [1.5, 4, 9], rng.uniform(0, 6, 3))); y0 = (obs / np.where(cont > 0, cont, 1) * 3000 if os.environ.get('MOCK_NORM') else obs / np.median(obs[good]) * shape * 3000)
    for mode in os.environ.get('MOCK_MODES', 'clean,SN100,SN300').replace('+', ',').split(','):
        sn = 1e2 if mode != 'SN300' else 3e2; err = np.abs(y0) / sn; y = y0 + (0 if mode == 'clean' else rng.normal(size=len(w)) * err); tt = time.time(); r = fit_blind(M, w, y, err, Mk, L, segments=SEG, mask=good, max_iterations=40, order=int(os.environ.get('ORDER', 6)), continuum=os.environ.get('CONT', 'polynomial'), width=float(os.environ.get('WIDTH', 50))); tt = time.time() - tt; ab = absolute_abundances(M, r); e = dict(star=j, mode=mode, amp=D['amp'][j] if 'amp' in D else np.nan, chi2=r.reduced_chi2, sec=tt, bound='|'.join(r.at_bound), conv=r.converged, model_max=ed.max(), model_rms=np.sqrt((ed ** 2).mean()), **{'t' + l: v for l, v in zip(LAB, t)})
        for l, v, s, tv in zip(LAB, r.labels, r.label_errors, t): e['d' + l], e['s' + l] = v - tv, s
        for n, el in enumerate(E): tv = t[LAB.index('M')] + ot[n] + (t[LAB.index('alpha')] if el in al else 0); e['d' + el], e['s' + el] = ab[el][0] - tv, ab[el][1]
        rows.append(e)
    pd.DataFrame(rows).to_csv(OUT, index=False, float_format='%.5g'); x = rows[-len(os.environ.get('MOCK_MODES', 'clean,SN100,SN300').replace('+', ',').split(','))]; print(j, 'T %.0f g %.2f M %.2f' % (t[5], t[4], t[3]),  '| model max err %.3f' % ed.max(), '| clean dTeff %.1f dlogg %.3f dFe %.3f dMg %.3f chi2 %.3f %s %.0fs' % (x['dTeff'], x['dlogg'], x['dFe'], x['dMg'], x['chi2'], x['bound'], x['sec']), flush=True)
