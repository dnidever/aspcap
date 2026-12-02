"""Responses, all 91 pairs and all-element spectra for the d>0 part of the 300k grid (nodes from full3a core), and the 66 pairs
not yet run at the d<=0 pair nodes. usage: big_resp_design.py <full3a> <fresp> <out fresp3> <out fpair2>"""
import json, sys, itertools, shutil
from pathlib import Path
import numpy as np, pandas as pd
A, F, O, O2 = map(Path, sys.argv[1:5]); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']; E = ['Na', 'Mg', 'Al', 'Si', 'S', 'K', 'Ca', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Ni', 'Ce']; H, HP, DM = .25, .3, .4
for o in (O, O2): (o / 'design').mkdir(parents=True, exist_ok=True)
n = pd.read_csv(A / 'design/nodes.csv'); z = np.load(A / 'design/atm_nodes.npz'); ok = z['ok'] & (z['w3'] < .1) & (n['set'].values == 'core'); i = np.concatenate([np.flatnonzero(ok & (np.arange(len(n)) < 10000))[:500], np.flatnonzero(ok & (np.arange(len(n)) >= 10000))[:500]]); t = np.flatnonzero((n['set'] == 'test').values & z['ok'])
N = pd.concat([n.iloc[i][LAB].assign(srcnode=n.node.values[i]), n.iloc[t][LAB].assign(srcnode=n.node.values[t])], ignore_index=True); N['src'] = 'full3a'; N['node'] = np.arange(len(N)); N['set'] = ['resp'] * 1000 + ['test'] * len(t); N.to_csv(O / 'design/nodes.csv', index=False, float_format='%.5f')
np.savez(O / 'design/atm_nodes.npz', node=np.arange(len(N)), atm=np.concatenate([z['atm'][i], z['atm'][t]]), ok=np.ones(len(N), bool))
pr = list(itertools.combinations(E, 2)); rng = np.random.default_rng(13); pn = sorted(rng.choice(1000, 100, replace=False).tolist())
rows = [dict(node=k, kind='resp', offsets=json.dumps({e: s * H})) for k in range(1000) for e in E for s in (-1, 1)]
rows += [dict(node=k, kind='pair', offsets=json.dumps({a: HP, b: HP})) for k in pn for a, b in pr]
rows += [dict(node=int(k), kind='fresh', offsets=json.dumps(dict(zip(E, np.round(rng.uniform(-DM, DM, 14), 4).tolist())))) for k in N.index[1000:]]
J = pd.DataFrame(rows); J.insert(0, 'job', np.arange(len(J))); J.to_csv(O / 'design/jobs.csv', index=False); json.dump(dict(labels=LAB, elements=E, h=H, hp=HP, dmax=DM, pair_nodes=pn, pairs=['-'.join(p) for p in pr]), open(O / 'design/design.json', 'w'))
G = json.load(open(F / 'design/design.json')); NF = pd.read_csv(F / 'design/nodes.csv'); left = ['-'.join(p) for p in pr if '-'.join(p) not in G['pairs'] and '-'.join(p[::-1]) not in G['pairs']]; rr = [dict(node=k, kind='pair2', offsets=json.dumps({a: HP, b: HP})) for k in G['pair_nodes'] for p in left for a, b in [p.split('-')]]
shutil.copyfile(F / 'design/nodes.csv', O2 / 'design/nodes.csv'); shutil.copyfile(F / 'design/atm_nodes.npz', O2 / 'design/atm_nodes.npz'); P = pd.DataFrame(rr); P.insert(0, 'job', np.arange(len(P))); P.to_csv(O2 / 'design/jobs.csv', index=False); json.dump(dict(left=left), open(O2 / 'design/design.json', 'w')); print(len(N), J.kind.value_counts().to_dict(), 'pair2', len(P), len(left))

# fresp4: 1,000 more response nodes at d<=0 (indices 1000..1500 of the eligible list of each earlier stage)
A1, A2, O4 = Path(sys.argv[5]), Path(sys.argv[6]), Path(sys.argv[7]); (O4 / 'design').mkdir(parents=True, exist_ok=True); nn, aa = [], []
for K in (A1, A2):
    n = pd.read_csv(K / 'design/nodes.csv'); z = np.load(K / 'design/atm_nodes.npz'); e = np.flatnonzero(z['ok'] & (z['w3'] < .1) & (n['set'].values != 'test'))[1000:1500]; nn.append(n.iloc[e][LAB].assign(src=K.name, srcnode=n.node.values[e])); aa.append(z['atm'][e])
N4 = pd.concat(nn, ignore_index=True); N4['node'] = np.arange(len(N4)); N4['set'] = 'resp'; N4.to_csv(O4 / 'design/nodes.csv', index=False, float_format='%.5f'); np.savez(O4 / 'design/atm_nodes.npz', node=np.arange(len(N4)), atm=np.concatenate(aa), ok=np.ones(len(N4), bool))
J4 = pd.DataFrame([dict(node=k, kind='resp', offsets=json.dumps({e: s * H})) for k in range(len(N4)) for e in E for s in (-1, 1)]); J4.insert(0, 'job', np.arange(len(J4))); J4.to_csv(O4 / 'design/jobs.csv', index=False); json.dump(dict(elements=E, h=H), open(O4 / 'design/design.json', 'w')); print('fresp4', len(N4), len(J4))
