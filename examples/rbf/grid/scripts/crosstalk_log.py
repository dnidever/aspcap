"""Cross-talk at the 10 diagnostic nodes: additive flux vs multiplicative (log) combination of exact single-element spectra;
and the pure-truncation and node terms for the log model."""
import json
from pathlib import Path
import numpy as np, pandas as pd
R = Path('/data0/dnidever/hge-synspec'); P, Q = R / 'pilot-8k-lowco-merged', R / 'pilot-8k-lowco-diag-merged'
D = json.loads((P / 'design/design.json').read_text()); E, h = D['elements'], D['h']
J = pd.read_csv(P / 'design/jobs.csv', keep_default_na=False); K = pd.read_csv(Q / 'design/jobs.csv', keep_default_na=False)
S = lambda d, j: np.load(d / 'spectra' / f'{j:05d}.npy')[0].astype(float)
N = pd.read_csv(P / 'design/nodes.csv').set_index('node'); kj = {(r.node, r.kind, r.offsets): r.job for r in J.itertuples()}
out = []
for t in J[(J.kind == 'rtest') & J.node.isin(K.node)].itertuples():
    off = json.loads(t.offsets); tr = S(P, t.job); f0 = S(P, kj[(t.node, 'testU', '')]); js = {(r.kind, r.offsets): r.job for r in K[K.node == t.node].itertuples()}
    sg = {e: S(Q, js[('diag_off', json.dumps({e: off[e]}))]) for e in E}
    add = f0 + sum(sg[e] - f0 for e in E); mul = np.exp(np.log(f0) + sum(np.log(sg[e]) - np.log(f0) for e in E))
    out.append(dict(node=t.node, add_max=np.abs(add - tr).max(), mul_max=np.abs(mul - tr).max(), add_rms=np.sqrt(((add - tr) ** 2).mean()), mul_rms=np.sqrt(((mul - tr) ** 2).mean())))
d = pd.DataFrame(out); print(d.round(5).to_string()); print(d.median().round(5))
