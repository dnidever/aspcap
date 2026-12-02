"""Shared pieces: regional cubic-RBF core models (sides of C/O=1 x two Teff bins) for the 300k grid."""
import json, time
from pathlib import Path
import numpy as np, pandas as pd
_s = Path(__file__).with_name('full_final.py').read_text(); exec(_s[:_s.index('N1 = pd.read_csv')].replace("R = Path(sys.argv[1]); ", ""))
DC = .268; W_ = .1; TC, WT = 3800., 200.; CAP = 45000
def region_train(d, T, r): side, tb = r; s = (d < DC + W_) if side == 'O' else (d > DC - W_); return s & ((T < TC + WT) if tb == 0 else (T > TC - WT))
def region_eval(d, T, r): side, tb = r; return ((d < DC) if side == 'O' else (d >= DC)) & ((T < TC) if tb == 0 else (T >= TC))
REG = [('O', 0), ('O', 1), ('C', 0), ('C', 1)]
def load_cores(R, sets):
    X, F, d, T, w = [], [], [], [], []
    for nm in sets:
        N = pd.read_csv(R / nm / 'design/nodes.csv'); z = np.load(R / nm / 'design/atm_nodes.npz'); m = N['set'].values != 'test'; j = np.flatnonzero(m & z['ok']); j = j[[(R / nm / f'spectra/{k:05d}.npy').exists() for k in j]]
        X.append((N[LAB].values[j] - LO) / (HI - LO)); F.append(many([R / nm / f'spectra/{k:05d}.npy' for k in j])); d.append((N.C - N.alpha).values[j]); T.append(N.Teff.values[j]); w.append(z['w3'][j]); say('loaded', nm, len(j))
    return np.vstack(X), np.vstack(F), np.concatenate(d), np.concatenate(T), np.concatenate(w)
def tune_region(Xc, Fc, idx, start=None):
    rng = np.random.default_rng(len(idx)); sub = rng.choice(idx, min(5500, len(idx)), replace=False); tr, te = sub[:-1000], sub[-1000:]; s = start if start is not None else np.array([.6, .3, .4, .7, .4, 1.2]); s = np.array(s)
    f = lambda q: np.median(np.abs(np.exp(Cubic(Xc[tr] * q, Fc[tr][:, ::8])(Xc[te] * q)) - np.exp(Fc[te][:, ::8])).max(1)); b = f(s)
    for it in range(2):
        for ax in range(6):
            for m in (.65, .8, 1.25, 1.55):
                t = s.copy(); t[ax] *= m; v = f(t)
                if v < b * .998: b, s = v, t
    return s, b
