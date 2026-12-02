"""150 more response nodes: the first core-A (Sobol order) nodes >=5% inside every box face, <10% fallback-fill weight,
not already response nodes. 14 elements x +-0.25 dex = 4,200 spectra (core spectra already exist).
usage: python design_resp2.py <pilot-8k-lowco> <out dir>"""
import json, sys, shutil
from pathlib import Path
import numpy as np, pandas as pd
P, Q = Path(sys.argv[1]), Path(sys.argv[2])
(Q / 'design').mkdir(parents=True, exist_ok=True)
D = json.loads((P / 'design/design.json').read_text())
N = pd.read_csv(P / 'design/nodes.csv'); at = np.load(P / 'design/atm_nodes.npz')
x = (N[D['labels']].values - np.array(D['lo'])) / (np.array(D['hi']) - np.array(D['lo']))
edge = np.minimum(x, 1 - x).min(1)
d = (N.alpha - N.C).values          # distance from the C/O face, in dex
g = (N['set'] == 'coreA').values & (edge >= 0.05) & (d >= 0.05) & (at['w3'] < 0.1) & at['ok'] & ~N.node.isin(D['resp_nodes']).values
new = [int(n) for n in N.node[g]][:150]
rows = [dict(node=n, kind='resp', offsets=json.dumps({e: s * D['h']})) for n in new for e in D['elements'] for s in (-1, 1)]
J = pd.DataFrame(rows); J.insert(0, 'job', np.arange(len(J))); J.to_csv(Q / 'design/jobs.csv', index=False)
for f in ('nodes.csv', 'atm_nodes.npz'):
    shutil.copyfile(P / 'design' / f, Q / 'design' / f)
D['resp2_nodes'] = new
(Q / 'design/design.json').write_text(json.dumps(D, indent=1))
print('eligible', g.sum(), 'chosen', len(new), 'jobs', len(J), 'edge median', np.median(edge[N.node.isin(new)]))
