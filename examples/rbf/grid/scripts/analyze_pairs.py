"""Pairwise cross-talk at 10 nodes, both elements +0.3 dex: flux(pair) - flux(a) - flux(b) + flux(base), and the log version."""
import itertools, json, sys
from pathlib import Path
import numpy as np, pandas as pd
P, Q = map(Path, sys.argv[1:3]); D = json.loads((P / 'design/design.json').read_text()); E = D['elements']; H = .3
S = lambda d, j: np.load(d / 'spectra' / f'{j:05d}.npy')[0].astype(float)
J = pd.read_csv(Q / 'design/jobs.csv', keep_default_na=False); K = pd.read_csv(P / 'design/jobs.csv', keep_default_na=False); N = pd.read_csv(P / 'design/nodes.csv').set_index('node')
bj = {r.node: r.job for r in K[K.kind.isin(['coreA', 'coreB', 'testU', 'testW'])].itertuples()}
o = []
for n in sorted(set(J.node)):
    js = {r.offsets: r.job for r in J[J.node == n].itertuples()}; f0 = S(P, bj[n]); f = {e: S(Q, js[json.dumps({e: H})]) for e in E}
    for a, b in itertools.combinations(E, 2):
        p = S(Q, js[json.dumps({a: H, b: H})]); x = p - f[a] - f[b] + f0; l = p - f[a] * f[b] / f0
        o.append(dict(node=n, pair=a + '-' + b, add=np.abs(x).max(), log=np.abs(l).max(), rms=np.sqrt((x ** 2).mean()), px=int(np.argmax(np.abs(x)))))
d = pd.DataFrame(o); d.to_csv(Q / 'pairs.csv', index=False, float_format='%.5g')
g = d.groupby('pair').agg(add=('add', 'median'), add_max=('add', 'max'), log=('log', 'median'), rms=('rms', 'median')).sort_values('add', ascending=False)
print(g.head(25).round(5).to_string()); print('pairs with median>0.1%:', (g['add'] > .001).sum(), '>0.05%:', (g['add'] > .0005).sum(), 'of', len(g))
e = pd.Series({x: g[[x in q.split('-') for q in g.index]]['add'].sum() for x in E}).sort_values(ascending=False); print('sum over pairs by element', e.round(4).to_dict())
