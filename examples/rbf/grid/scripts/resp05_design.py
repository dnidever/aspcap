"""+-0.5 dex response runs for all 14 elements at every second response node of fresp, fresp4 and fresp3 (about 2,000 nodes, 56,000 spectra).
The +-0.25 runs already exist at these nodes, so each node gets 5 points per element (0, +-0.25, +-0.5). usage: resp05_design.py <runs40>"""
import json, sys, shutil
from pathlib import Path
import numpy as np, pandas as pd
R = Path(sys.argv[1]); E = ['Na', 'Mg', 'Al', 'Si', 'S', 'K', 'Ca', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Ni', 'Ce']
for src in ('fresp', 'fresp4', 'fresp3'):
    O = R / (src + '_05'); (O / 'design').mkdir(parents=True, exist_ok=True); J = pd.read_csv(R / src / 'design/jobs.csv', keep_default_na=False); nodes = sorted(set(J[J.kind == 'resp'].node))[::2]
    rows = [dict(node=n, kind='resp05', offsets=json.dumps({e: s * .5})) for n in nodes for e in E for s in (-1, 1)]; P = pd.DataFrame(rows); P.insert(0, 'job', np.arange(len(P))); P.to_csv(O / 'design/jobs.csv', index=False)
    for f in ('nodes.csv', 'atm_nodes.npz'): shutil.copyfile(R / src / 'design' / f, O / 'design' / f)
    print(src, len(nodes), 'nodes', len(P), 'spectra')
