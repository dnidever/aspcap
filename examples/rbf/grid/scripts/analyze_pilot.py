"""Analyse the 8k pilot: RBF interpolation error of the 6-D core, and accuracy of the element-response model.

usage: python analyze_pilot.py <pilot dir> [core|resp|all]
Writes <pilot dir>/results/{core_results.json, core_errors.csv, resp_results.json, resp_*.csv}.
Normalized flux (synspec flux / continuum, R=22,500) on the 15140-16960 A log-lambda grid.
Labels are box-normalized to [0, 1] for all interpolators.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import RBFInterpolator
from scipy.spatial import cKDTree

P = Path(sys.argv[1]).resolve()
WHAT = sys.argv[2] if len(sys.argv) > 2 else 'all'
OUT = P / 'results'; OUT.mkdir(exist_ok=True)
D = json.loads((P / 'design' / 'design.json').read_text())
LAB = D['labels']; LO = np.array(D['lo']); HI = np.array(D['hi'])
jobs = pd.read_csv(P / 'design' / 'jobs.csv', keep_default_na=False)
nodes = pd.read_csv(P / 'design' / 'nodes.csv').set_index('node')


def spec(j):
    f = P / 'spectra' / f'{j:05d}.npy'
    return np.load(f)[0].astype(np.float64) if f.exists() else None


def norm(x):
    return (np.asarray(x) - LO) / (HI - LO)


def stats(err):
    a = np.abs(err)
    return dict(max=float(a.max()), rms=float(np.sqrt((err ** 2).mean())), p99=float(np.percentile(a, 99)),
                frac_gt_1pct=float((a > 0.01).mean()), frac_gt_05pct=float((a > 0.005).mean()))


def summarize(rows, key):
    v = np.array([r[key] for r in rows])
    return dict(n=len(v), median=float(np.median(v)), p75=float(np.percentile(v, 75)),
                p90=float(np.percentile(v, 90)), max=float(v.max()))


def load_set(kinds):
    sub = jobs[jobs.kind.isin(kinds)]
    F, X, J = [], [], []
    for r in sub.itertuples():
        s = spec(r.job)
        if s is not None:
            F.append(s); X.append(nodes.loc[r.node, LAB].values.astype(float)); J.append(r.job)
    return np.array(F), np.array(X), np.array(J)


def core():
    Fa, Xa, _ = load_set(['coreA']); Fb, Xb, _ = load_set(['coreB'])
    Ft, Xt, Jt = load_set(['testU', 'testW'])
    kind = jobs.set_index('job').loc[Jt, 'kind'].values
    print('core A', len(Fa), 'B', len(Fb), 'test', len(Ft), flush=True)
    co = Xt[:, 0] - Xt[:, 2]      # [C/M]-[a/M]; C/O = 0.54 * 10**co
    _z = np.load(P / 'design' / 'atm_nodes.npz'); _w = dict(zip(_z['node'].tolist(), _z['w3']))
    w3t = np.array([_w[jobs.node[j]] for j in Jt])     # fallback-fill weight of the test atmospheres
    edge = np.min(np.minimum(norm(Xt), 1 - norm(Xt)), axis=1)
    variants = {
        'tps_deg1_all': dict(train='AB', kernel='thin_plate_spline', degree=1),
        'tps_deg1_A_only': dict(train='A', kernel='thin_plate_spline', degree=1),
        'cubic_deg2_all': dict(train='AB', kernel='cubic', degree=2),
        'tps_deg1_local200': dict(train='AB', kernel='thin_plate_spline', degree=1, neighbors=200),
    }
    res, table = {}, []
    for name, v in variants.items():
        F = np.vstack([Fa, Fb]) if v['train'] == 'AB' else Fa
        X = np.vstack([Xa, Xb]) if v['train'] == 'AB' else Xa
        kw = {k: v[k] for k in ('kernel', 'degree', 'neighbors') if k in v}
        rbf = RBFInterpolator(norm(X), F, **kw)
        pred = rbf(norm(Xt))
        rows = [stats(pred[i] - Ft[i]) for i in range(len(Ft))]
        out = {}
        for sel_name, sel in [('all', np.ones(len(Ft), bool)), ('testU (uniform)', kind == 'testU'),
                              ('testW (warp density)', kind == 'testW'), ('clean atm (fallback<10%)', w3t < 0.1),
                              ('fallback>50%', w3t > 0.5), ('[C/M]-[a/M]>-0.25', co > -0.25), ('[C/M]-[a/M]<-0.5', co < -0.5),
                              ('testU clean', (kind == 'testU') & (w3t < 0.1)), ('interior (>=10% from edges)', edge >= 0.1)]:
            rr = [r for r, s in zip(rows, sel) if s]
            if rr:
                out[sel_name] = {k: summarize(rr, k) for k in ('max', 'rms', 'p99', 'frac_gt_1pct')}
        res[name] = out
        for i, r in enumerate(rows):
            table.append(dict(variant=name, job=int(Jt[i]), kind=kind[i], **dict(zip(LAB, Xt[i])), co=co[i], w3=w3t[i],
                              edge=edge[i], **r))
        print(name, json.dumps(out['all']['rms']), json.dumps(out['all']['max']), flush=True)
    # nearest-node baseline (no interpolation)
    X = np.vstack([Xa, Xb]); F = np.vstack([Fa, Fb])
    _, nn = cKDTree(norm(X)).query(norm(Xt))
    rows = [stats(F[nn[i]] - Ft[i]) for i in range(len(Ft))]
    res['nearest_node'] = {'all': {k: summarize(rows, k) for k in ('max', 'rms', 'p99', 'frac_gt_1pct')}}
    # signal scale: spread of the test spectra about their mean
    res['signal_rms_about_mean'] = float(np.sqrt(((Ft - Ft.mean(0)) ** 2).mean()))
    (OUT / 'core_results.json').write_text(json.dumps(res, indent=1))
    pd.DataFrame(table).to_csv(OUT / 'core_errors.csv', index=False, float_format='%.6g')


def resp():
    E = D['elements']; h, h2 = D['h'], D['h2']
    resp_nodes, quad_nodes = D['resp_nodes'], D['quad_nodes']
    jn = {}
    for r in jobs.itertuples():
        key = (r.node, r.kind, r.offsets)
        jn[key] = r.job
    F0 = {n: spec(jn[(n, nodes.loc[n, 'set'], '')]) for n in set(resp_nodes) | set(D['rtest_nodes'])}

    def off(el, d):
        return json.dumps({el: d})
    R, Q, good = {}, {}, []
    for n in resp_nodes:
        sp = {(el, s): spec(jn[(n, 'resp', off(el, s * h))]) for el in E for s in (-1, 1)}
        if F0[n] is None or any(v is None for v in sp.values()):
            continue
        good.append(n)
        R[n] = np.array([(sp[(el, 1)] - sp[(el, -1)]) / (2 * h) for el in E])
        Q[n] = np.array([(sp[(el, 1)] + sp[(el, -1)] - 2 * F0[n]) / h ** 2 for el in E])
    print('response nodes complete', len(good), flush=True)
    Xn = norm(nodes.loc[good, LAB].values.astype(float))
    Rn = np.array([R[n] for n in good]); Qn = np.array([Q[n] for n in good])
    ne, npx = Rn.shape[1:]
    res = {'n_resp_nodes': len(good)}
    # (a) quadratic truncation at +-0.5 dex, same node
    qrows = []
    for n in quad_nodes:
        if n not in R:
            continue
        for k, el in enumerate(E):
            for s in (-1, 1):
                t = spec(jn[(n, 'quad', off(el, s * h2))])
                if t is None:
                    continue
                dx = s * h2
                sig = np.abs(t - F0[n]).max()
                lin = F0[n] + R[n][k] * dx
                quad = lin + 0.5 * Q[n][k] * dx ** 2
                qrows.append(dict(node=n, el=el, dx=dx, signal_max=sig, lin_max=np.abs(lin - t).max(),
                                  quad_max=np.abs(quad - t).max()))
    q = pd.DataFrame(qrows)
    if len(q):
        q.to_csv(OUT / 'resp_quad_check.csv', index=False, float_format='%.5g')
        res['quad_check_by_element'] = q.groupby('el')[['signal_max', 'lin_max', 'quad_max']].median().round(5).to_dict('index')
    # (b) leave-one-out over response nodes: flux error of the interpolated response at dX = +-0.25
    loo = []
    for i in range(len(good)):
        m = np.arange(len(good)) != i
        for k, el in enumerate(E):
            rb = RBFInterpolator(Xn[m], np.hstack([Rn[m, k], Qn[m, k]]), kernel='thin_plate_spline', degree=1)
            pr = rb(Xn[i:i + 1])[0]
            dR, dQ = pr[:npx] - Rn[i, k], pr[npx:] - Qn[i, k]
            e = dR * h + 0.5 * dQ * h ** 2
            loo.append(dict(node=good[i], el=el, signal_max=float(np.abs(Rn[i, k] * h + 0.5 * Qn[i, k] * h ** 2).max()),
                            err_max=float(np.abs(e).max()), err_rms_resp=float(np.sqrt((e[np.abs(Rn[i, k]) * h > 0.002] ** 2).mean()))
                            if (np.abs(Rn[i, k]) * h > 0.002).any() else 0.0))
    lo_ = pd.DataFrame(loo)
    lo_.to_csv(OUT / 'resp_loo.csv', index=False, float_format='%.5g')
    res['loo_at_0.25dex_by_element'] = lo_.groupby('el')[['signal_max', 'err_max', 'err_rms_resp']].median().round(5).to_dict('index')
    res['loo_at_0.25dex_by_element_p90'] = lo_.groupby('el')[['err_max']].quantile(0.9).round(5).to_dict('index')
    # (c) rtest: all 14 elements offset at once at held-out points
    rbR = [RBFInterpolator(Xn, np.hstack([Rn[:, k], Qn[:, k]]), kernel='thin_plate_spline', degree=1) for k in range(ne)]
    rows = []
    for r in jobs[jobs.kind == 'rtest'].itertuples():
        t = spec(r.job); f0 = F0.get(r.node)
        if t is None or f0 is None:
            continue
        x = norm(nodes.loc[r.node, LAB].values.astype(float))[None]
        offs = json.loads(r.offsets)
        model = f0.copy()
        for k, el in enumerate(E):
            pr = rbR[k](x)[0]
            model += pr[:npx] * offs[el] + 0.5 * pr[npx:] * offs[el] ** 2
        rows.append(dict(job=r.job, node=r.node, signal_max=float(np.abs(t - f0).max()),
                         signal_rms=float(np.sqrt(((t - f0) ** 2).mean())), **stats(model - t)))
    rt = pd.DataFrame(rows)
    if len(rt):
        rt.to_csv(OUT / 'resp_rtest.csv', index=False, float_format='%.5g')
        res['rtest'] = {c: summarize(rows, c) for c in ('signal_max', 'signal_rms', 'max', 'rms', 'frac_gt_1pct')}
    (OUT / 'resp_results.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1)[:3000])


if __name__ == '__main__':
    if WHAT in ('core', 'all'):
        core()
    if WHAT in ('resp', 'all'):
        resp()
