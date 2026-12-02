"""Diagnostic jobs at 10 of the all-element test nodes: each of 14 elements at +-0.25 dex (28 spectra, true R, Q)
and at that node's actual random offset (14 spectra, isolates quadratic truncation from cross-talk). 420 total.
usage: python design_diag.py <pilot-8k-lowco> <diag dir>"""
import json, sys, shutil
from pathlib import Path
import numpy as np, pandas as pd
P, Q = Path(sys.argv[1]), Path(sys.argv[2])
(Q / 'design').mkdir(parents=True, exist_ok=True)
D = json.loads((P / 'design/design.json').read_text())
J = pd.read_csv(P / 'design/jobs.csv', keep_default_na=False)
rt = J[J.kind == 'rtest'].reset_index(drop=True)
sel = np.sort(np.random.default_rng(42).choice(len(rt), 10, replace=False))   # random, fixed before any diagnostic result
rows = []
for k in sel:
    n, off = int(rt.node[k]), json.loads(rt.offsets[k])
    for el in D['elements']:
        rows += [dict(node=n, kind='diag_h', offsets=json.dumps({el: s * D['h']})) for s in (-1, 1)]
        rows.append(dict(node=n, kind='diag_off', offsets=json.dumps({el: off[el]})))
d = pd.DataFrame(rows); d.insert(0, 'job', np.arange(len(d)))
d.to_csv(Q / 'design/jobs.csv', index=False)
for f in ('nodes.csv', 'atm_nodes.npz', 'design.json'):
    shutil.copyfile(P / 'design' / f, Q / 'design' / f)
print(len(d), 'jobs; nodes', sorted(set(d.node)))
