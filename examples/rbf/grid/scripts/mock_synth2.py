"""Mock stars: 60 new synspec spectra with unique labels and unique element offsets, saved at native resolution (no grid reduction).
Labels are random in the interior of the footprint (C/O <= 0.54) and are none of the design points; offsets: 14 elements uniform +-0.4 dex (20 stars), +-0.2 dex (20), and solar-scaled (20).
usage: mock_synth.py <out dir> <atm npz from full_atm.py on nodes.csv> <workers> | mock_synth.py <out dir> design"""
import json, os, shutil, sys
from pathlib import Path
import numpy as np, pandas as pd
O = Path(sys.argv[1]); (O / 'design').mkdir(parents=True, exist_ok=True); E = os.environ.get('MOCK_EL', 'Na,Mg,Al,Si,S,K,Ca,Ti,V,Cr,Mn,Fe,Ni,Ce').split(','); LAB = ['C', 'N', 'alpha', 'M', 'logg', 'Teff']
if sys.argv[2] == 'design':
    r = np.random.default_rng(int(os.environ.get("MOCK_SEED", 20261201))); rows = []
    A = json.load(open(Path(__file__).with_name('axes.json'))); cov = np.array(A['teff_logg_coverage']); ax = {a['label']: np.array(a['values']) for a in A['axes']}; T, G = ax['TEFF'], ax['LOGG']; cells = [(T[j], T[j + 1], G[i], G[i + 1]) for i in range(len(G) - 1) for j in range(len(T) - 1) if cov[i:i + 2, j:j + 2].min() == 1]
    env = lambda k, v: float(os.environ.get(k, v)); TL, TH, GL, GH, DL, DH = (env(k, v) for k, v in (('MOCK_TMIN', 3150), ('MOCK_TMAX', 5200), ('MOCK_GMIN', 0), ('MOCK_GMAX', 2.8), ('MOCK_DMIN', -0.6), ('MOCK_DMAX', 0)))
    def inside(t, g):
        if t < 3050: return -0.45 <= g <= 0.95                       # cool extension box (2800-3050 K, logg -0.5..1)
        return any(a <= t <= b and c + .03 <= g <= d - .03 for a, b, c, d in cells)
    while len(rows) < 60:
        t, g = r.uniform(TL, TH), r.uniform(GL, GH)
        if not inside(t, g): continue
        a = r.uniform(-.3, .5); dd = r.uniform(DL, DH); c = a + dd
        if c < -1.45 or c > .98: continue
        rows.append([c, r.uniform(0, .8), a, r.uniform(-1.5, .5), g, t])
    N = pd.DataFrame(rows, columns=LAB); N['node'] = np.arange(60); N['set'] = 'mock'; N.to_csv(O / 'design/nodes.csv', index=False, float_format='%.5f'); amp = np.array([float(a) for a in os.environ.get("MOCK_AMP", ".4,.2,0").split(",")]).repeat(60 // len(os.environ.get("MOCK_AMP", ".4,.2,0").split(","))); off = r.uniform(-1, 1, (60, len(E))) * amp[:, None]
    json.dump(dict(E=E, offsets=off.round(4).tolist(), amp=amp.tolist()), open(O / 'design/offsets.json', 'w')); print(N.describe().loc[['min', 'max']]); sys.exit()
sys.path.insert(0, os.path.join(os.environ['HGE_ROOT'], 'hge/irregular-interp-test/scripts'))
import synth
from concurrent.futures import ProcessPoolExecutor
synth.WMIN, synth.WMAX = 15100., 17010.; D = json.load(open(O / 'design/offsets.json')); N = pd.read_csv(O / 'design/nodes.csv'); Z = {k: v for k, v in np.load(sys.argv[2]).items()}; (O / 'raw').mkdir(exist_ok=True)
def one(k):
    if (O / f'raw/{k:03d}.npz').exists(): return k, 'have'
    case = synth.WORK / 'mock' / f'm{k:03d}'; a = Z['atm'][k]; synth.atmosphere = lambda t, g, m: tuple(a.T)
    if not Z['ok'][k]: return k, 'bad atmosphere'
    synth.prepare(tuple(N.loc[k, LAB].values), case); L = (case / 'fort.5').read_text().splitlines(); of = dict(zip(D['E'], D['offsets'][k]))
    for q in range(5, 104):
        f, c = L[q].split('!', 1); el = c.strip()
        if el in of: m, ab, fl = f.split(); L[q] = f' {m} {float(ab) * 10 ** of[el]:.6e} {fl}   !{c}'
    (case / 'fort.5').write_text('\n'.join(L) + '\n'); rc, s = synth.run(case)
    if rc: return k, 'synspec %d' % rc
    f, c = np.loadtxt(case / 'fort.7'), np.loadtxt(case / 'fort.17'); sc = float(np.float32(2.997925e18)) / 2.997925e18; np.savez_compressed(O / f'raw/{k:03d}.npz', wair=f[:, 0] / sc, flux=f[:, 1], wc=c[:, 0] / sc, cont=c[:, 1]); shutil.rmtree(case, ignore_errors=True); return k, 'ok %.0fs' % s
if __name__ == '__main__':
    with ProcessPoolExecutor(int(sys.argv[3])) as ex:
        for k, m in ex.map(one, range(60)): print(k, m, flush=True)
