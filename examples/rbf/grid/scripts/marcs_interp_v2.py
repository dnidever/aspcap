"""v2: cube in (Teff, logg, [M/H], [a/M], d=[C/M]-[a/M]), d <= 0.  Interpolate APOGEE DR17 MARCS_v3_2016 atmospheres at the pilot nodes.

usage: python marcs_interp.py <MARCS_v3_2016 dir> <nodes.csv> <bad_models.csv> <out.npz>

* Sub-cube Teff 2900-3600 (100 K), logg -0.5..2.0, all [M/H], [a/M], [C/M] (MARCS: [O/M] = [a/M], [N/M] = 0).
* [C/M] < -1.0 uses the [C/M] = -1.0 atmosphere (the grid's -1.5 and -1.25 models are symlinks to it).
* Only real models are used: .mod.filled symlinks (nearest-neighbour copies) and the 209 isolated
  "likely bad" models from the grid check are treated as holes.
* Quantities per depth (56 points, common lgTauR grid): log dm, log T, log rho, mmw, log Ne (as synth.py).
* Holes are filled by linear interpolation between the nearest known models (<= 2 steps each side), averaging
  over directions. Pass order: C/O-preserving directions first (Teff, logg, [M/H], and the [a/M] at fixed d
  i.e. the diagonal, which keeps C/O fixed); then d alone (each pass applied to all holes at once, repeated
  to convergence). Holes still left (no known model on both sides, e.g. grid corners) get a distance-weighted
  local linear fit to the known models within +-2 steps in all 5 axes.
* Node atmospheres: 5-D multilinear interpolation of the filled cube. 'fill_w' = summed weight of the
  corners that were holes, 'fill_lvl' = worst fill level among weighted corners
  (0 real, 1 C/O-preserving interp, 2 C/O-changing interp, 3 local linear fit).
"""
import sys
import itertools
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, __import__('os').environ.get('HGE_SYNSPEC_PY', ''))
from synspec import models  # noqa: E402

TE = np.arange(2900, 3601, 100)
GG = np.arange(-0.5, 2.01, 0.5)
ZZ = np.arange(-2.5, 1.01, 0.25)
AA = np.arange(-1.0, 1.01, 0.25)
DD = np.arange(-2.0, 0.01, 0.25)   # d = [C/M]-[a/M]; only d <= 0, so no C/O >= 0.95 model is used anywhere
AXES = [TE, GG, ZZ, AA, DD]
SHAPE = tuple(len(a) for a in AXES)
ND = 56


def fname(t, g, z, a, c):
    return (f'mod_z{z:+.2f}/s{t:4d}_g{g:+.1f}_m1.0_t02_x3_z{z:+.2f}_a{a:+.2f}_c{c:+.2f}'
            f'_n+0.00_o{a:+.2f}_r+0.00_s+0.00.mod')


def load(root, bad):
    X = np.full(SHAPE + (ND, 5), np.nan)
    status = np.zeros(SHAPE, np.int8)   # 0 missing, 1 real, 2 filled symlink, 3 bad
    badset = {tuple(np.round(r, 2)) for r in bad[['teff', 'logg', 'mh', 'am', 'cm']].values}
    for idx in itertools.product(*[range(n) for n in SHAPE]):
        t, g, z, a, dd = (AXES[k][i] for k, i in enumerate(idx))
        c = max(a + dd, -1.0)
        g = round(float(g), 1) + 0.0
        p = Path(root) / fname(int(t), g, z, a, c)
        if p.is_file() and not p.is_symlink():
            if (float(t), g, round(z, 2), round(a, 2), round(c, 2)) in badset:
                status[idx] = 3
                continue
            *_, nd, L = models.read_model(str(p))
            assert nd == ND, p
            X[idx] = np.stack([np.log10(L['dm']), np.log10(L['t']), np.log10(L['rho']), L['mmw'],
                               np.log10(L['ne'])], -1)
            status[idx] = 1
        elif Path(str(p) + '.filled').exists():
            status[idx] = 2
    return X, status


def shift(arr, off):
    """out[i] = arr[i + off] (NaN outside)."""
    out = np.full_like(arr, np.nan)
    src, dst = [], []
    for o, n in zip(off, arr.shape[:5]):
        if o >= 0:
            src.append(slice(o, n)); dst.append(slice(0, n - o))
        else:
            src.append(slice(0, n + o)); dst.append(slice(-o, n))
    out[tuple(dst)] = arr[tuple(src)]
    return out


def unit(k):
    v = [0] * 5
    for j in (k if isinstance(k, tuple) else (k,)):
        v[j] = 1
    return np.array(v)


def interp_pass(X, known, dirs, maxk=2):
    est = np.zeros_like(X); cnt = np.zeros(SHAPE)
    for d in dirs:
        e = unit(d)
        side = {}
        for s in (1, -1):
            val = np.full_like(X, np.nan); dist = np.full(SHAPE, np.nan)
            for k in range(maxk, 0, -1):     # nearest wins: overwrite from far to near
                kv = shift(np.where(known[..., None, None], X, np.nan), s * k * e)
                ok = np.isfinite(kv[..., 0, 0])
                val[ok] = kv[ok]; dist[ok] = k
            side[s] = (val, dist)
        (vp, dp), (vm, dm) = side[1], side[-1]
        ok = np.isfinite(dp) & np.isfinite(dm) & ~known
        w = (dm / (dp + dm))[..., None, None]
        e_ = vm + w * (vp - vm)
        est[ok] += e_[ok]; cnt[ok] += 1
    new = cnt > 0
    X = X.copy(); X[new] = est[new] / cnt[new][:, None, None]
    return X, new


def extrap_pass(X, known, dirs, maxk=3):
    est = np.zeros_like(X); cnt = np.zeros(SHAPE)
    Xk = np.where(known[..., None, None], X, np.nan)
    for d in dirs:
        e = unit(d)
        for s in (1, -1):
            for k1 in range(1, maxk):
                for k2 in range(k1 + 1, maxk + 1):
                    v1, v2 = shift(Xk, s * k1 * e), shift(Xk, s * k2 * e)
                    ok = np.isfinite(v1[..., 0, 0]) & np.isfinite(v2[..., 0, 0]) & ~known & (cnt == 0)
                    e_ = v1 + (v1 - v2) * k1 / (k2 - k1)
                    est[ok] += e_[ok]; cnt[ok] += 1
    new = cnt > 0
    X = X.copy(); X[new] = est[new] / cnt[new][:, None, None]
    return X, new


def local_linear(X, known, holes, rad=2, minpts=24):
    """Fill each hole by a distance-weighted local linear fit (5 slopes + const, index units,
    weight exp(-r^2/2)) to the known models within +-rad steps; radius grows until >= minpts."""
    X = X.copy()
    kidx = np.argwhere(known)
    kval = X[known].reshape(len(kidx), -1)
    for h in np.argwhere(holes):
        for r in range(rad, rad + 4):
            sel = np.all(np.abs(kidx - h) <= r, axis=1)
            if sel.sum() >= minpts:
                break
        d = (kidx[sel] - h).astype(float)
        w = np.sqrt(np.exp(-0.5 * (d ** 2).sum(1)))
        A = np.hstack([np.ones((len(d), 1)), d]) * w[:, None]
        # fit offsets from the weighted mean, with a small ridge on the slopes (an axis without spread
        # would otherwise be degenerate with the constant and give garbage)
        wm = w ** 2 / (w ** 2).sum()
        m0, d0 = wm @ kval[sel], wm @ d
        B = (d - d0) * w[:, None]
        sl = np.linalg.solve(B.T @ B + 1e-2 * (w ** 2).sum() * np.eye(5), B.T @ ((kval[sel] - m0) * w[:, None]))
        X[tuple(h)] = (m0 - d0 @ sl).reshape(ND, 5)
    return X


def fill(X, status):
    known = status == 1
    lvl = np.where(known, 0, -1).astype(np.int8)
    CO_KEEP = [0, 1, 2, 3]
    for level, dirs in ((1, CO_KEEP), (2, [4])):
        while True:
            X, new = interp_pass(X, known, dirs)
            if not new.any():
                break
            known = known | new; lvl[new] = level
            print(f'  fill level {level}: +{int(new.sum())}, remaining {int((~known).sum())}', flush=True)
    holes = ~known
    X = local_linear(X, known, holes)
    lvl[holes] = 3
    print(f'  fill level 3 (local linear fit): {int(holes.sum())}', flush=True)
    return X, lvl


def interp_nodes(X, lvl, pts):
    out = np.zeros((len(pts), ND, 5)); fw = np.zeros(len(pts)); fl = np.zeros(len(pts), int)
    for n, p in enumerate(pts):
        lo, fr = [], []
        for k, ax in enumerate(AXES):
            i = int(np.clip(np.searchsorted(ax, p[k], side='right') - 1, 0, len(ax) - 2))
            lo.append(i); fr.append((p[k] - ax[i]) / (ax[i + 1] - ax[i]))
        acc = 0.0
        for corner in itertools.product((0, 1), repeat=5):
            w = np.prod([f if c else 1 - f for f, c in zip(fr, corner)])
            if w <= 0:
                continue
            ij = tuple(l + c for l, c in zip(lo, corner))
            acc = acc + w * X[ij]
            if lvl[ij] > 0:
                fw[n] += w; fl[n] = max(fl[n], lvl[ij])
        out[n] = acc
    return out, fw, fl


def interp_w3(lvl, pts):
    f = np.broadcast_to((lvl == 3)[..., None, None].astype(float), lvl.shape + (ND, 5))
    return interp_nodes(f, lvl, pts)[0][:, 0, 0]


def main(root, nodes_csv, bad_csv, out):
    bad = pd.read_csv(bad_csv)
    X, status = load(root, bad)
    print('cube', SHAPE, 'real', int((status == 1).sum()), 'filled-symlink', int((status == 2).sum()),
          'bad', int((status == 3).sum()), 'missing', int((status == 0).sum()), flush=True)
    Xf, lvl = fill(X, status)
    nodes = pd.read_csv(nodes_csv)
    # node label order (C, N, alpha, M, logg, Teff) -> cube order (Teff, logg, M, alpha, C)
    pts = nodes[['Teff', 'logg', 'M', 'alpha', 'C']].values.copy()
    pts[:, 4] = np.maximum(pts[:, 4], -1.0) - pts[:, 3]   # [C/M] clamped at -1.0, then d = [C/M]-[a/M]
    A, fw, fl = interp_nodes(Xf, lvl, pts)
    dm, t, rho, mmw, ne = 10 ** A[..., 0], 10 ** A[..., 1], 10 ** A[..., 2], A[..., 3], 10 ** A[..., 4]
    mono = np.all(np.diff(dm, axis=1) > 0, axis=1) & np.all(np.isfinite(A), axis=(1, 2))
    print('nodes', len(nodes), 'non-monotonic/non-finite', int((~mono).sum()),
          'fill weight median/p90/max', np.percentile(fw, [50, 90, 100]).round(3),
          'fill level counts', np.bincount(fl).tolist())
    np.savez(out, node=nodes.node.values, labels=nodes[['C', 'N', 'alpha', 'M', 'logg', 'Teff']].values,
             atm=np.stack([dm, t, rho, mmw, ne], -1), fill_w=fw, fill_lvl=fl, ok=mono,
             cube_status=status, cube_lvl=lvl, w3=interp_w3(lvl, pts), axes_teff=TE, axes_logg=GG, axes_mh=ZZ, axes_am=AA, axes_d=DD)
    np.savez_compressed(Path(out).with_name('marcs_cube_filled.npz'), X=Xf.astype(np.float32), lvl=lvl,
                        status=status, teff=TE, logg=GG, mh=ZZ, am=AA, d=DD)


if __name__ == '__main__':
    main(*sys.argv[1:5])
