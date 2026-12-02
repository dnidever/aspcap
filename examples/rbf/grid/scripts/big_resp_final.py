"""Responses + pair terms + core at the all-element points of the 300k (R=40,000) grid. usage: big_resp_final.py <runs>"""
import sys; from pathlib import Path
R = Path(sys.argv[1]); exec(Path(__file__).with_name('big_lib.py').read_text().replace('__file__', repr(str(Path(__file__).with_name('big_lib.py')))))
from scipy.ndimage import gaussian_filter1d as gf
D3 = json.load(open(R / 'fresp3/design/design.json')); E, H, HP = D3['elements'], D3['h'], D3['hp']; pairs = D3['pairs']; ne = len(E); pa = [(E.index(p.split('-')[0]), E.index(p.split('-')[1])) for p in pairs]
def spec(d, j): return rd(R / d / f'spectra/{j:05d}.npy')
def block(dirs):   # list of (dir, node filter) -> X (normalized labels), d, Y (n, 2ne, npx)
    Xl, dl, jobs = [], [], []
    for d, kinds in dirs:
        N = pd.read_csv(R / d / 'design/nodes.csv'); J = pd.read_csv(R / d / 'design/jobs.csv', keep_default_na=False); J = J[J.kind == 'resp']; key = {(r.node, r.offsets): r.job for r in J.itertuples()}; src = dict(zip(N.node, zip(N.src if 'src' in N else ['']*len(N), N.srcnode if 'srcnode' in N else N.node)))
        for k in sorted(set(J.node)): jobs.append((d, k, key)); Xl.append((N.loc[k, LAB].values.astype(float) - LO) / (HI - LO)); dl.append(N.C[k] - N.alpha[k])
    return np.array(Xl), np.array(dl), jobs
def base_of(d, k): N = pd.read_csv(R / d / 'design/nodes.csv'); return R / N.src[k] / f'spectra/{N.srcnode[k]:05d}.npy'
Ncache = {d: pd.read_csv(R / d / 'design/nodes.csv') for d in ('fresp', 'fresp3', 'fresp4')}
def src_path(d, k): n = Ncache[d].loc[k]; return R / n.src / f'spectra/{int(n.srcnode):05d}.npy'
def build(jobs):
    npx = len(np.load(R / 'full1/spectra/wave.npy')); Y = np.zeros((len(jobs), 2 * ne, npx), np.float32); good = np.ones(len(jobs), bool); B0 = many([src_path(d, k) for d, k, _ in jobs])
    def one(i):
        d, k, key = jobs[i]; q = [key.get((k, json.dumps({e: s * H}))) for e in E for s in (-1, 1)]
        if any(x is None for x in q) or any(not (R / d / f'spectra/{x:05d}.npy').exists() for x in q): return i, None
        a = np.array([spec(d, x) for x in q], np.float32).reshape(ne, 2, -1); return i, np.concatenate([(a[:, 1] - a[:, 0]) / (2 * H), (a[:, 1] + a[:, 0] - 2 * B0[i][None]) / H ** 2])
    with ThreadPoolExecutor(24) as ex:
        for i, y in ex.map(one, range(len(jobs))):
            if y is None: good[i] = False
            else: Y[i] = y
    return Y, good, npx
def jobs_for(dirs): return block([(d, None) for d in dirs])
XO, dO, jO = jobs_for(['fresp', 'fresp4', 'fresp3']); YO, gO, npx = build(jO); say('response nodes', len(jO), 'incomplete', (~gO).sum())
REGT = {'A': lambda d: d < .05, 'B': lambda d: (d > -.2) & (d < DC), 'C': lambda d: d >= DC}   # training sets stop at the C/O = 1 kink
REGE = {'A': lambda d: d <= 0, 'B': lambda d: (d > 0) & (d < DC), 'C': lambda d: d >= DC}
def region_resp(side): return gO & REGT[side](dO)
fs0 = {k: np.array([.34, .15, .35, .96, .4, .8]) for k in 'ABC'}; rng = np.random.default_rng(0)
def rcv(s, idx, px=slice(0, None, 16)):
    e = []; p = rng_fold[idx]
    for f in (0, 1):
        tr, te = idx[p != f], idx[p == f]; q = Cubic(XO[tr] * s, YO[tr][:, :, px].reshape(len(tr), -1))(XO[te] * s).reshape(len(te), 2 * ne, -1); d = q - YO[te][:, :, px]; e.append(np.abs(d[:, :ne] * .4 + .5 * d[:, ne:] * .16).max(2).ravel())
    return np.median(np.concatenate(e))
scales = {}
for side in 'ABC':
    idx = np.flatnonzero(region_resp(side)); rng_fold = np.random.default_rng(1).permutation(len(dO)) % 3; s = fs0[side].copy(); sub = np.random.default_rng(2).choice(idx, min(1500, len(idx)), replace=False); b = rcv(s, sub)
    for it in range(2):
        for ax in range(6):
            for m in (.6, .8, 1.25, 1.6):
                t = s.copy(); t[ax] *= m; v = rcv(t, sub)
                if v < b * .998: b, s = v, t
    scales[side] = s; say('resp scales', side, 'nodes', len(idx), dict(zip(LAB, s.round(2))), 'CV median max log-flux @0.4 dex %.5f' % b)
json.dump({k: list(v) for k, v in scales.items()}, open(R / 'resp_scales.json', 'w'))
def lu_for(X, Y): C0 = Cubic(X, np.zeros((len(X), 1))); return C0
def rpred(Z, idx, s):
    X = XO[idx] * s; C0 = Cubic(X, np.zeros((len(X), 1))); B = np.hstack([dist3(Z * s, X), poly((Z * s - C0.c) / C0.h)]); out = np.zeros((len(Z), 2 * ne, npx), np.float32)
    for i in range(2 * ne): w = lu_solve(C0.lu, np.vstack([YO[idx, i], np.zeros((C0.m, npx))]), check_finite=False); out[:, i] = B @ w
    return out
def pair_terms(side):   # nodes with pair spectra: fresp (25 pairs + fpair2 66) for O; fresp3 for C
    Xp, P = [], []
    if side == 'O':
        Ja = pd.read_csv(R / 'fresp/design/jobs.csv', keep_default_na=False); Jb = pd.read_csv(R / 'fpair2/design/jobs.csv', keep_default_na=False); ka = {(r.node, r.offsets): ('fresp', r.job) for r in Ja[Ja.kind == 'pair'].itertuples()}; kb = {(r.node, r.offsets): ('fpair2', r.job) for r in Jb.itertuples()}; K = {**ka, **kb}; kn = sorted(set(Ja[Ja.kind == 'pair'].node)); dirn = 'fresp'
    else:
        Ja = pd.read_csv(R / 'fresp3/design/jobs.csv', keep_default_na=False); K = {(r.node, r.offsets): ('fresp3', r.job) for r in Ja[Ja.kind == 'pair'].itertuples()}; kn = sorted(set(Ja[Ja.kind == 'pair'].node)); dirn = 'fresp3'
    pos = {(d, k): i for i, (d, k, _) in enumerate(jO)}; PT = []
    for k in kn:
        i = pos.get((dirn, k)); 
        if i is None or not gO[i]: continue
        row = np.zeros((len(pairs), npx), np.float32); ok = True; y = YO[i]; b0 = None
        for q, p in enumerate(pairs):
            a, b = p.split('-'); dj = K.get((k, json.dumps({a: HP, b: HP})))
            if dj is None or not (R / dj[0] / f'spectra/{dj[1]:05d}.npy').exists(): ok = False; break
            A, B = pa[q]; u = sum(y[x] * HP + .5 * y[ne + x] * HP ** 2 for x in (A, B)); row[q] = (spec(*dj) - rd(src_path(dirn, k)) - u) / HP ** 2
        if ok: Xp.append(XO[i]); PT.append(row)
    return np.array(Xp), np.array(PT, np.float32)
P_ = {'A': pair_terms('O')}; P_['B'] = P_['A']; say('pair nodes (O side)', len(P_['A'][0]))   # C/O > 1: no pair terms (only 100 nodes)
def ppred(Z, side, s):
    X, PT = P_[side]; C0 = Cubic(X * s, np.zeros((len(X), 1))); B = np.hstack([dist3(Z * s, X * s), poly((Z * s - C0.c) / C0.h)]); out = np.zeros((len(Z), len(pairs), npx), np.float32)
    for q in range(len(pairs)): out[:, q] = B @ lu_solve(C0.lu, np.vstack([PT[:, q], np.zeros((C0.m, npx))]), check_finite=False)
    return out

cpn = pd.read_csv(R / 'core_pred_nodes.csv'); cp = np.load(R / 'core_pred_P2.npy', mmap_mode='r'); cpi = {(a, b): i for i, (a, b) in enumerate(zip(cpn.nm, cpn.node))}
res = []
for dirn, side in (('fresp', 'O'), ('fresp3', 'C')):
    J = pd.read_csv(R / dirn / 'design/jobs.csv', keep_default_na=False); J = J[J.kind == 'fresh']; J = J[[(R / dirn / f'spectra/{j:05d}.npy').exists() for j in J.job]]; NN = Ncache[dirn]; k = J.node.values; sn = NN.loc[k]; Z = (sn[LAB].values - LO) / (HI - LO); off = np.array([[json.loads(o)[e] for e in E] for o in J.offsets]); tr = many([R / dirn / f'spectra/{j:05d}.npy' for j in J.job]); tsrc = many([src_path(dirn, i) for i in k]); cr = np.array([cp[cpi[(a, b)]] for a, b in zip(sn.src, sn.srcnode)]) if all((a, b) in cpi for a, b in zip(sn.src, sn.srcnode)) else None; d_ = (sn.C - sn.alpha).values
    say(dirn, 'all-element points', len(J), 'core predictions', cr is not None); sides = ['O', 'C'] if side == 'C' else ['O']; RP = np.zeros((len(Z), 2 * ne, npx), np.float32); PP = np.zeros((len(Z), len(pairs), npx), np.float32)
    for sd in 'ABC':
        m = np.flatnonzero(REGE[sd](d_))
        if not len(m): continue
        idx = np.flatnonzero(region_resp(sd)); RP[m] = rpred(Z[m], idx, scales[sd]); PP[m] = ppred(Z[m], sd, scales[sd]) if sd in P_ and len(P_[sd][0]) > 60 else 0
    u = np.einsum('ij,ijk->ik', off, RP[:, :ne]) + .5 * np.einsum('ij,ijk->ik', off ** 2, RP[:, ne:]); v = np.zeros_like(u)
    for q, (a, b) in enumerate(pa): v += (off[:, a] * off[:, b])[:, None] * PP[:, q]
    lt = tsrc.astype(np.float64); f = {'true core, no pairs': lt + u, 'true core + pairs': lt + u + v}
    if cr is not None: f['RBF core + pairs'] = cr.astype(np.float64) + u + v; f['RBF core, no pairs'] = cr.astype(np.float64) + u
    sg = np.sqrt((1 / (22500 * 2.35482)) ** 2 - (1 / (40000 * 2.35482)) ** 2) / np.log(10 ** 3e-6)
    for nm, lf in f.items():
        e = np.exp(lf) - np.exp(tr); tab(f'{dirn} {nm} R=40k', e); es = gf(np.exp(lf), sg, axis=1) - gf(np.exp(tr), sg, axis=1); tab(f'{dirn} {nm} smoothed to 22.5k', es)
        if 'RBF core + pairs' in nm or 'true core + pairs' in nm:
            for rn, m in (('   d<=0', d_ <= 0), ('   0<d<.268', (d_ > 0) & (d_ < .268)), ('   d>=.268', d_ >= .268), ('   Teff<3500', sn.Teff.values < 3500), ('   Teff>4500', sn.Teff.values > 4500)):
                if m.sum() > 9: tab('      ' + rn, es[m])
    res.append((dirn, {k_: float(np.median(np.abs(np.exp(v_) - np.exp(tr)).max(1))) for k_, v_ in f.items()}))
say(res)
