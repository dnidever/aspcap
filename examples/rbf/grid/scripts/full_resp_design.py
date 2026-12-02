"""Response/all-element/pair jobs for the full grid. nodes.csv here renumbers: 0..999 from full1 core, 1000..1999 from full2, 2000.. all full1 test nodes.
usage: full_resp_design.py <full1> <full2> <pairs.csv> <out>"""
import json, sys, itertools
from pathlib import Path
import numpy as np, pandas as pd
A, B, PC, O = map(Path, sys.argv[1:5]); (O / 'design').mkdir(parents=True, exist_ok=True); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']
E = ['Na', 'Mg', 'Al', 'Si', 'S', 'K', 'Ca', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Ni', 'Ce']; H, HP, DM = .25, .3, .4
nodes, atm, kind = [], [], []
for R, want in ((A, 1000), (B, 1000)):
    n = pd.read_csv(R / 'design/nodes.csv'); z = np.load(R / 'design/atm_nodes.npz'); ok = z['ok'] & (z['w3'] < .1) & (n['set'].values != 'test')
    i = np.flatnonzero(ok)[:want]; nodes.append(n.iloc[i][LAB].assign(src=R.name, srcnode=n.node.values[i])); atm.append(z['atm'][i])
n = pd.read_csv(A / 'design/nodes.csv'); z = np.load(A / 'design/atm_nodes.npz'); t = np.flatnonzero((n['set'] == 'test').values & z['ok']); nodes.append(n.iloc[t][LAB].assign(src='full1', srcnode=n.node.values[t])); atm.append(z['atm'][t])
N = pd.concat(nodes, ignore_index=True); N['node'] = np.arange(len(N)); N['set'] = ['resp1'] * 1000 + ['resp2'] * 1000 + ['test'] * (len(N) - 2000); N.to_csv(O / 'design/nodes.csv', index=False, float_format='%.5f')
ok = np.ones(len(N), bool); np.savez(O / 'design/atm_nodes.npz', node=np.arange(len(N)), atm=np.concatenate(atm), ok=ok)
top = pd.read_csv(PC).groupby('pair')['add'].median().sort_values(ascending=False).index[:25].tolist(); pn = sorted(np.random.default_rng(3).choice(2000, 400, replace=False))
rows = [dict(node=k, kind='resp', offsets=json.dumps({e: s * H})) for k in range(2000) for e in E for s in (-1, 1)]
rows += [dict(node=int(k), kind='pair', offsets=json.dumps({a: HP, b: HP})) for k in pn for p in top for a, b in [p.split('-')]]
rng = np.random.default_rng(11)
rows += [dict(node=int(k), kind='fresh', offsets=json.dumps(dict(zip(E, np.round(rng.uniform(-DM, DM, 14), 4).tolist())))) for k in N.index[2000:]]
J = pd.DataFrame(rows); J.insert(0, 'job', np.arange(len(J))); J.to_csv(O / 'design/jobs.csv', index=False)
json.dump(dict(labels=LAB, elements=E, h=H, hp=HP, dmax=DM, pairs=top, pair_nodes=[int(x) for x in pn]), open(O / 'design/design.json', 'w'), indent=1); print(len(N), 'nodes', J.kind.value_counts().to_dict())
