"""Atmospheres for the full grid. Cube (Teff, logg, [M/H], [a/M], [C/M]) of real MARCS_v3_2016 models. Holes are filled on each side of
C/O = 1 separately (O side: [C/M]-[a/M] <= 0.25, C side >= 0.5), never mixing sides. Node value: trilinear in (Teff, logg, [M/H]) x
barycentric on the (a, c) cell split along the C/O-preserving diagonal, so a node with d in [d0, d0+0.25] only uses models at those two d.
Flags: w3 = weight of locally-fitted (level 3) fills; cusp = node in 0 < d < 0.5. usage: full_atm.py <MARCS> <nodes> <bad> <out> [check]"""
import sys, itertools, os
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, os.environ['HGE_SYNSPEC_PY'])
from synspec import models
TE = np.array([2800, 2900, 3000, 3100, 3200, 3300, 3400, 3500, 3600, 3700, 3800, 3900, 4000, 4250, 4500, 4750, 5000, 5250, 5500, 5750.]); GG = np.arange(-.5, 3.51, .5)[:8]
ZZ = np.arange(-2.5, 1.01, .25); AA = np.arange(-1, 1.01, .25); CC = np.arange(-1, 1.01, .25); AX = [TE, GG, ZZ, AA, CC]; SH = tuple(map(len, AX)); ND = 56
root, nodes_csv, bad_csv, out = sys.argv[1:5]; CHECK = len(sys.argv) > 5
def load_one(idx):
    t, g, z, a, c = (AX[k][i] for k, i in enumerate(idx)); g = round(float(g), 1) + 0.
    p = Path(root) / (f'mod_z{z:+.2f}/s{int(t)}_g{g:+.1f}_m1.0_t02_x3_z{z:+.2f}_a{a:+.2f}_c{c:+.2f}_n+0.00_o{a:+.2f}_r+0.00_s+0.00.mod')
    if p.is_symlink() or not p.is_file(): return None
    *_, nd, L = models.read_model(str(p)); assert nd == ND, p
    return np.stack([np.log10(L['dm']), np.log10(L['t']), np.log10(L['rho']), L['mmw'], np.log10(L['ne'])], -1)
def load_chunk(ids): return [load_one(i) for i in ids]
def _load(bad):
    from concurrent.futures import ProcessPoolExecutor
    ids = list(itertools.product(*map(range, SH))); ch = [ids[i:i + 400] for i in range(0, len(ids), 400)]
    X = np.full(SH + (ND, 5), np.nan, np.float32); B = {tuple(np.round(r, 2)) for r in bad[['teff', 'logg', 'mh', 'am', 'cm']].values}; nb = 0
    with ProcessPoolExecutor(16) as ex:
        for c, rs in zip(ch, ex.map(load_chunk, ch)):
            for i, r in zip(c, rs):
                k = tuple(np.round([AX[j][q] for j, q in enumerate(i)], 2))
                if r is None: continue
                if k in B: nb += 1; continue
                X[i] = r
    return X, nb
def sh(A, o):
    R = np.full_like(A, np.nan); s, d = [], []
    for v, n in zip(o, A.shape[:5]):
        s.append(slice(max(v, 0), n + min(v, 0))); d.append(slice(max(-v, 0), n + min(-v, 0)))
    R[tuple(d)] = A[tuple(s)]; return R
DIRS = [np.eye(5, dtype=int)[k] for k in (0, 1, 2)] + [np.array([0, 0, 0, 1, 1])]
IDX = np.indices(SH); DV = np.round(CC[IDX[4]] - AA[IDX[3]], 2); SIDE = {'O': DV <= .26, 'C': DV >= .49}
def fill_side(X, known, side, only=None):
    """known: bool of usable models on this side. Fills holes on the same side; returns level array."""
    lvl = np.where(known, 0, -1).astype(np.int8); K = known.copy()
    tgt = SIDE[side] & ~K if only is None else only & ~K
    for L, dirs in ((1, DIRS), (2, [np.eye(5, dtype=int)[3], np.eye(5, dtype=int)[4]])):
        while True:
            est = np.zeros(X.shape, np.float32); cnt = np.zeros(SH, np.int8)
            for e in dirs:
                sd = []
                for s in (1, -1):
                    v = np.full(X.shape, np.nan, np.float32); dist = np.full(SH, np.nan, np.float32)
                    for k in (2, 1):
                        kv = sh(np.where(K[..., None, None], X, np.nan), s * k * e); ok = np.isfinite(kv[..., 0, 0]); v[ok] = kv[ok]; dist[ok] = k
                    sd.append((v, dist))
                (vp, dp), (vm, dm) = sd; ok = np.isfinite(dp) & np.isfinite(dm) & tgt & ~K; w = (dm / (dp + dm))[..., None, None]
                est[ok] += (vm + w * (vp - vm))[ok]; cnt[ok] += 1
            new = cnt > 0
            if not new.any(): break
            X[new] = est[new] / cnt[new][:, None, None]; K |= new; lvl[new] = L
    hol = np.argwhere(tgt & ~K); lvl[tuple(hol.T)] = 3
    if len(hol):
        src = np.argwhere(K); val = X[K].reshape(len(src), -1); src_side = SIDE[side][tuple(src.T)]
        src, val = src[src_side], val[src_side]
        from scipy.spatial import cKDTree
        tr = cKDTree(src)
        for h in hol:
            for r in (2, 3, 4, 6):
                q = tr.query_ball_point(h, r, p=np.inf)
                if len(q) >= 24: break
            if not len(q): lvl[tuple(h)] = -1; continue
            d = (src[q] - h).astype(float); w = np.exp(-.5 * (d ** 2).sum(1)); wm = w / w.sum(); m0, d0 = wm @ val[q], wm @ d; B = (d - d0) * np.sqrt(w)[:, None]
            sl = np.linalg.solve(B.T @ B + 1e-2 * w.sum() * np.eye(5), B.T @ ((val[q] - m0) * np.sqrt(w)[:, None])); X[tuple(h)] = (m0 - d0 @ sl).reshape(ND, 5)
    return X, lvl
def build(X, known, only=None):
    Xo, lvl = X.copy(), np.full(SH, -1, np.int8)
    for s in 'OC':
        k = known & SIDE[s]; Xs, l = fill_side(Xo.copy(), k, s, only); m = SIDE[s] if only is None else SIDE[s] & (only | k)
        Xo[m] = Xs[m]; lvl[m] = l[m]
    return Xo, lvl
def interp(X, lvl, pts):
    out = np.zeros((len(pts), ND, 5)); w3 = np.zeros(len(pts)); bad = np.zeros(len(pts), bool); mx = np.zeros(len(pts), int)
    for n, p in enumerate(pts):
        lo, f = [], []
        for k in range(5):
            i = int(np.clip(np.searchsorted(AX[k], p[k], side='right') - 1, 0, len(AX[k]) - 2)); lo.append(i); f.append((p[k] - AX[k][i]) / (AX[k][i + 1] - AX[k][i]))
        fa, fc = f[3], f[4]
        tri = [((0, 0), 1 - max(fa, fc)), ((1, 1), min(fa, fc)), (((1, 0) if fa >= fc else (0, 1)), abs(fa - fc))]
        for c in itertools.product((0, 1), repeat=3):
            wt = np.prod([f[k] if c[k] else 1 - f[k] for k in range(3)])
            for (ca, cc), wq in tri:
                w = wt * wq
                if w <= 1e-12: continue
                ij = (lo[0] + c[0], lo[1] + c[1], lo[2] + c[2], lo[3] + ca, lo[4] + cc)
                if not np.isfinite(X[ij]).all(): bad[n] = True; continue
                out[n] += w * X[ij]; w3[n] += w * (lvl[ij] == 3); mx[n] = max(mx[n], int(lvl[ij]))
    return out, w3, bad, mx
if __name__ == '__main__':
    bad = pd.read_csv(bad_csv); X, nb = _load(bad); known = np.isfinite(X[..., 0, 0]); print('cube', SH, 'real', known.sum(), 'bad excluded', nb, 'of', known.size, flush=True)
    if CHECK:
        rng = np.random.default_rng(1); inner = (IDX[0] > 0) & (IDX[0] < 18) & (IDX[1] < 7); cand = np.argwhere(known & inner); core = slice(8, 44)
        hid = cand[rng.choice(len(cand), 1200, replace=False)]; k2 = known.copy(); k2[tuple(hid.T)] = False
        only = np.zeros(SH, bool); only[tuple(hid.T)] = True; Xb = np.where(k2[..., None, None], X, np.nan).astype(np.float32); Xf, lv = build(Xb, k2, only)
        for nm, lo, hi in (('O d<=0', -9, 0.01), ('d=0.25', .2, .3), ('C d>=0.5', .45, 9)):
            for tn, a, b in (('T<=3500', 0, 3500), ('3600-4000', 3600, 4000), ('>=4250', 4250, 9999)):
                s = [h for h in hid if lo <= DV[tuple(h)] <= hi and a <= TE[h[0]] <= b and np.isfinite(Xf[tuple(h)]).all()]
                if len(s) < 8: continue
                s = np.array(s); e = np.abs(10 ** Xf[tuple(s.T)][:, core, 1] - 10 ** X[tuple(s.T)][:, core, 1]).max(1); n = np.abs(Xf[tuple(s.T)][:, core, 4] - X[tuple(s.T)][:, core, 4]).max(1); l = lv[tuple(s.T)]
                print(f'fill check {nm} {tn}: n={len(s)} level3={(l == 3).sum()} T {np.median(e):.0f}/{np.percentile(e, 90):.0f} K  dlogNe {np.median(n):.2f}/{np.percentile(n, 90):.2f}', flush=True)
    Xf, lvl = build(np.where(known[..., None, None], X, np.nan).astype(np.float32), known); print('filled levels', np.bincount(lvl[lvl >= 0]), 'unfilled', (lvl < 0).sum(), flush=True)
    N = pd.read_csv(nodes_csv); pts = N[['Teff', 'logg', 'M', 'alpha', 'C']].values.copy(); pts[:, 4] = np.maximum(pts[:, 4], -1.0); A, w3, b, mx = interp(Xf, lvl, pts)
    dm = 10 ** A[..., 0]; ok = (np.diff(dm, axis=1) > 0).all(1) & np.isfinite(A).all((1, 2)) & ~b; d = N.C.values.clip(-1) - N.alpha.values
    print('nodes', len(N), 'not ok', (~ok).sum(), 'w3>.5 %.3f' % (w3 > .5).mean(), 'w3>.1 %.3f' % (w3 > .1).mean(), 'cusp 0<d<.5 %.2f' % ((d > 0) & (d < .5)).mean())
    for nm, s in (('T<3500', N.Teff < 3500), ('3500-4000', (N.Teff >= 3500) & (N.Teff < 4000)), ('>4000', N.Teff >= 4000), ('logg<0', N.logg < 0), ('0<logg<.5', (N.logg >= 0) & (N.logg < .5)), ('logg>=.5', N.logg >= .5)): print('  ', nm, 'n', s.sum(), 'not ok', (~ok & s.values).sum(), 'w3>.5 %.2f' % (w3[s.values] > .5).mean())
    np.savez(out, node=N.node.values, atm=np.stack([dm, 10 ** A[..., 1], 10 ** A[..., 2], A[..., 3], 10 ** A[..., 4]], -1), w3=w3, mx=mx, ok=ok, d=d, cusp=(d > 0) & (d < .5))
