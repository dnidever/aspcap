"""Where does K act in the spectrum, and are those pixels used? Prints the K-sensitive observed pixels for a few mock stars."""
import os
src = open(os.path.join(os.path.dirname(__file__), 'mock_self_consistency.py')).read()
exec(src[:src.index('lib = np.loadtxt(')])
ik = list(M.elements).index('K')
for j in range(0, 60, 6):
    t = N.loc[j, LAB].values.astype(float); o = np.zeros(len(E)); f, dl, do = M.evaluate(t, o, derivative=True); g = Mk @ do[ik]
    sel = np.flatnonzero(np.abs(g) > 0.2 * np.abs(g).max())
    print(j, 'T %.0f g %.2f M %.2f' % (t[5], t[4], t[3]), 'max |dF/dK| %.3f' % np.abs(g).max(), 'pixels', len(sel), 'used', int(good[sel].sum()), 'wave', np.round(w[sel][[0, -1]], 1) if len(sel) else '', 'groups', np.round(np.unique(np.round(w[sel])), 0)[:12], flush=True)
