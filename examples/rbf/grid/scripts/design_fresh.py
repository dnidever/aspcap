"""100 fresh all-element test spectra at testU nodes never used for response tests. usage: design_fresh.py <pilot> <out>"""
import json, sys, shutil
from pathlib import Path
import numpy as np, pandas as pd
P, Q = Path(sys.argv[1]), Path(sys.argv[2]); (Q / 'design').mkdir(parents=True, exist_ok=True)
D = json.loads((P / 'design/design.json').read_text()); N = pd.read_csv(P / 'design/nodes.csv'); at = np.load(P / 'design/atm_nodes.npz')
g = (N['set'] == 'testU').values & ~N.node.isin(D['rtest_nodes']).values & (at['w3'] < 0.1) & at['ok']
n = N.node[g].values[:100]; o = np.random.default_rng(20261130).uniform(-D['dmax'], D['dmax'], (len(n), len(D['elements'])))
J = pd.DataFrame([dict(job=i, node=int(m), kind='fresh', offsets=json.dumps(dict(zip(D['elements'], np.round(o[i], 4).tolist())))) for i, m in enumerate(n)])
J.to_csv(Q / 'design/jobs.csv', index=False)
for f in ('nodes.csv', 'atm_nodes.npz', 'design.json'): shutil.copyfile(P / 'design' / f, Q / 'design' / f)
print(len(J))
