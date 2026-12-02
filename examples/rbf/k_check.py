"""Is the K error a K-response error? For each clean mock star, scan the K offset with every other label and offset at the truth
(continuum solved linearly), and compare the best K with the truth. Also scan each element the same way for comparison."""
import os
src = open(os.path.join(os.path.dirname(__file__), 'mock_self_consistency.py')).read()
exec(src[:src.index('for q in sorted(')])
from aspcap.rbf.continuum import chebyshev_basis
design = chebyshev_basis(w, SEG, 4)[good]; grid = np.linspace(-.15, .15, 61); rows = []
for q in sorted(glob.glob(R + '/raw/*.npz')):
    j = int(os.path.basename(q)[:3]); z = np.load(q); f = np.interp(fine, airtovac(z['wair']), z['flux']); obs = (B @ f)[good]; t = N.loc[j, LAB].values.astype(float); ot = np.array(D['offsets'][j]); r = {'star': j, 'Teff': t[5], 'logg': t[4], 'M': t[3]}
    for k, el in enumerate(E):
        chi = []
        for dk in grid:
            o = ot.copy(); o[k] += dk; m = (Mk @ M.evaluate(t, o))[good]; a = design * m[:, None]; c, *_ = np.linalg.lstsq(a, obs, rcond=None); chi.append(((obs - a @ c) ** 2).sum())
        r[el] = grid[int(np.argmin(chi))]
    rows.append(r); print(j, ' '.join('%s %+.3f' % (e, r[e]) for e in E), flush=True)
pd.DataFrame(rows).to_csv(R + '/kcheck_%s.csv' % os.environ.get('MODEL'), index=False)
