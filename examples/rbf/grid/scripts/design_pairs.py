"""All 91 element pairs, both at +0.3 dex, at the 10 diagnostic nodes, plus the 14 singles at +0.3: 1,050 spectra.
usage: design_pairs.py <lowco> <diag> <out>"""
import itertools, json, sys, shutil
from pathlib import Path
import numpy as np, pandas as pd
P, G, Q = map(Path, sys.argv[1:4]); (Q / 'design').mkdir(parents=True, exist_ok=True)
D = json.loads((P / 'design/design.json').read_text()); E = D['elements']; H = 0.3
nodes = sorted(set(pd.read_csv(G / 'design/jobs.csv').node)); rows = []
for n in nodes:
    rows += [dict(node=n, kind='single', offsets=json.dumps({e: H})) for e in E]
    rows += [dict(node=n, kind='pair', offsets=json.dumps({a: H, b: H})) for a, b in itertools.combinations(E, 2)]
J = pd.DataFrame(rows); J.insert(0, 'job', np.arange(len(J))); J.to_csv(Q / 'design/jobs.csv', index=False)
for f in ('nodes.csv', 'atm_nodes.npz', 'design.json'): shutil.copyfile(P / 'design' / f, Q / 'design' / f)
print(len(nodes), len(J))
