"""Pilot design: ~8.4k full-APOGEE synspec spectra, Teff 3000-3500 K, logg 0-1.5, 6 core labels.

Labels everywhere: (C, N, alpha, M, logg, Teff) = ([C/M], [N/M], [a/M], [M/H], logg, Teff), as in synth.py.
Box in the chemistry labels = the HGE FERRE grid ranges, restricted to [C/M]-[a/M] <= 0 (C/O <= 0.54, David 2026-11-29).
v2 of design.py. Run 'nodes', then marcs_interp_v2.py, then 'jobs' (response nodes need <10% fallback-fill weight).

Core nodes (3,072):
  A  2,048 scrambled-Sobol points uniform in the box (first valid points of the sequence)
  B  1,024 points from the curvature-warp (Rosenblatt) design restricted to the box (first valid rows)
Held-out test (512): 256 uniform random + 256 random rows of the warp design not used in B.
Element responses: 150 response nodes (greedy max-min over core A, box-normalized), 14 elements x +-0.25 dex.
Quadratic check: 20 of the response nodes x 14 elements x +-0.5 dex.
Response test: 50 uniform test points with all 14 elements offset uniformly in +-0.4 dex.
Writes ../design/nodes.csv (unique atmospheres/labels) and ../design/jobs.csv (one row per spectrum).
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[2]).resolve() / 'design'
WARP = Path(sys.argv[2]).resolve() / 'inputs' / 'design_sobol_rosenblatt.csv'
LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']
LO = np.array([-1.5, -0.5, -0.75, -2.5, 0.0, 3000.0])
HI = np.array([1.0, 2.0, 1.0, 1.0, 1.5, 3500.0])
ELEMENTS = ['Na', 'Mg', 'Al', 'Si', 'S', 'K', 'Ca', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Ni', 'Ce']
N_A, N_B, N_TU, N_TW, N_RESP, N_QUAD, N_RTEST = 2048, 1024, 256, 256, 150, 20, 50
H, H2, DMAX = 0.25, 0.5, 0.4


def valid(x):
    return x[:, 0] - x[:, 2] <= 0.0


def main():
    OUT.mkdir(exist_ok=True)
    u = qmc.Sobol(6, scramble=True, seed=20261129).random(8192)
    xa = LO + u * (HI - LO)
    xa = xa[valid(xa)][:N_A]
    w = pd.read_csv(WARP)[LAB].values
    inb = np.all((w >= LO) & (w <= HI), axis=1) & valid(w)
    w = w[inb]
    xb = w[:N_B]
    rng = np.random.default_rng(7)
    xt = []
    while len(xt) < N_TU:
        p = LO + rng.random(6) * (HI - LO)
        if valid(p[None])[0]:
            xt.append(p)
    xtu = np.array(xt)
    xtw = w[N_B:][rng.choice(len(w) - N_B, N_TW, replace=False)]
    nodes = pd.DataFrame(np.vstack([xa, xb, xtu, xtw]), columns=LAB)
    nodes['set'] = ['coreA'] * N_A + ['coreB'] * N_B + ['testU'] * N_TU + ['testW'] * N_TW
    nodes['node'] = np.arange(len(nodes))
    nodes.to_csv(OUT / 'nodes.csv', index=False, float_format='%.5f')
    if sys.argv[1] == 'nodes':
        print(nodes.groupby('set')[LAB].median(), len(xa), len(xb), len(w)); return
    at = np.load(OUT / 'atm_nodes.npz'); good = (at['w3'][:N_A] < 0.1) & at['ok'][:N_A]
    cand = np.flatnonzero(good)
    # response nodes: greedy max-min over core A, start nearest the box centre
    z = (xa - LO) / (HI - LO)
    resp = [int(cand[np.argmin(np.linalg.norm(z[cand] - 0.5, axis=1))])]
    while len(resp) < N_RESP:
        d = np.min(np.linalg.norm(z[:, None] - z[resp][None], axis=2), axis=1)
        d[~good] = -1
        resp.append(int(np.argmax(d)))
    quad = resp[:N_QUAD]   # the first greedy picks are the most spread
    off = N_A + N_B
    rtest = [int(off + k) for k in np.flatnonzero((at['w3'][off:off + N_TU] < 0.1) & at['ok'][off:off + N_TU])[:N_RTEST]]
    offs = rng.uniform(-DMAX, DMAX, (N_RTEST, len(ELEMENTS)))
    jobs = [dict(node=i, kind=nodes.set[i], offsets='') for i in range(len(nodes))]
    for i in resp:
        jobs += [dict(node=i, kind='resp', offsets=json.dumps({el: d})) for el in ELEMENTS for d in (-H, H)]
    for i in quad:
        jobs += [dict(node=i, kind='quad', offsets=json.dumps({el: d})) for el in ELEMENTS for d in (-H2, H2)]
    for k, i in enumerate(rtest):
        jobs.append(dict(node=i, kind='rtest', offsets=json.dumps(dict(zip(ELEMENTS, np.round(offs[k], 4).tolist())))))
    jobs = pd.DataFrame(jobs)
    jobs.insert(0, 'job', np.arange(len(jobs)))
    nodes.to_csv(OUT / 'nodes.csv', index=False, float_format='%.5f')
    jobs.to_csv(OUT / 'jobs.csv', index=False)
    (OUT / 'design.json').write_text(json.dumps(dict(
        labels=LAB, lo=LO.tolist(), hi=HI.tolist(), elements=ELEMENTS, h=H, h2=H2, dmax=DMAX,
        resp_nodes=resp, quad_nodes=quad, rtest_nodes=rtest, cm_minus_am_max=0.0,
        counts=jobs.kind.value_counts().to_dict(), n_jobs=len(jobs)), indent=1))
    print(jobs.kind.value_counts().to_dict(), 'total', len(jobs))
    print(nodes.groupby('set')[LAB].median())


if __name__ == '__main__':
    main()
