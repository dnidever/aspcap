"""Response runs for new elements at the existing response nodes: +-0.25 dex at every node and +-0.5 dex at every second node
(as the 14-element fresp*/fresp*_05 runs). usage: resp_new_design.py <runs40> <tag> <El> [<El> ...]"""
import json, sys, shutil
from pathlib import Path
import numpy as np, pandas as pd
R, TAG, E = Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
for src in ('fresp', 'fresp4', 'fresp3'):
    O = R / f'{src}_{TAG}'; (O / 'design').mkdir(parents=True, exist_ok=True); J = pd.read_csv(R / src / 'design/jobs.csv', keep_default_na=False); nodes = sorted(set(J[J.kind == 'resp'].node))
    rows = [dict(node=n, kind='resp', offsets=json.dumps({e: s * .25})) for n in nodes for e in E for s in (-1, 1)]
    rows += [dict(node=n, kind='resp05', offsets=json.dumps({e: s * .5})) for n in nodes[::2] for e in E for s in (-1, 1)]
    P = pd.DataFrame(rows); P.insert(0, 'job', np.arange(len(P))); P.to_csv(O / 'design/jobs.csv', index=False)
    for f in ('nodes.csv', 'atm_nodes.npz'): shutil.copyfile(R / src / 'design' / f, O / 'design' / f)
    print(src, len(nodes), 'nodes', len(P), 'spectra')
