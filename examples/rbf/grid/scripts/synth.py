"""Synthesize one HGE-style SYNSPEC spectrum at arbitrary 6D labels in a narrow window.

Setup follows the earlier HGE pilots (scratch/gravity_nn, scratch/carbon_alpha), which reproduce the
DR17 synspec giant-grid physics in LTE:
  * atmosphere (default): trilinear interpolation of native scaled-solar spherical MARCS models in
    (Teff, logg, [M/H]) (mmw_table.npz); [alpha/M], [C/M], [N/M] enter the synthesis only.
    (iNNterpol MARCS is kept as an option but gives non-monotonic column mass for ~50% of the
    cool, low-gravity design points.)
  * abundances: template solar fort.5 scaled by 10**[M/H]; C, N and alpha (O Mg Si S Ca Ti)
    additionally by 10**[X/M]
  * microturbulence: DR17 relation 2.3379795498 - 0.4343303307*logg km/s
  * DR17 line lists (atoms, giant molecules, BC8.5V water), sampling control 0.005 A
  * the validated "native" synspec54 build, rolling molecular cache
Only the files written into the case folder are new; all inputs are read-only.
"""
from pathlib import Path
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

# Paths can be overridden by env vars so the same script runs on the Mac and on Hulk/Thing
PRIOR = Path(os.environ.get('HGE_PRIOR', '/Users/nidever/Documents/Codex/2026-11-12/referenced-chatgpt-conversation-this-is-an/work'))
TEMPLATE = Path(os.environ.get('HGE_TEMPLATE', '/Users/nidever/Documents/Codex/2026-11-21/new-chat/scratch/3200'))
EXE = Path(os.environ.get('HGE_SYNSPEC_EXE', str(PRIOR / 'targeted-sampling/native')))
ROOT = Path(__file__).resolve().parent.parent
WORK = Path(os.environ.get('HGE_WORK', str(Path.home() / 'hge-irregular-interp-work')))   # bulk scratch, outside iCloud Documents
sys.path.insert(0, str(ROOT / 'vendor'))
sys.path.insert(0, os.environ.get('HGE_SYNSPEC_PY', str(PRIOR / 'synspec/python')))
sys.path.insert(0, os.environ.get('HGE_SPECMATH_PY', str(PRIOR / 'targeted-sampling')))

WMIN, WMAX = 15480.0, 15820.0     # synthesized range (A, air); analysis 15500-15800
ALPHA_EL = {'O', 'Mg', 'Si', 'S', 'Ca', 'Ti'}
LABELS = ('C', 'N', 'alpha', 'M', 'logg', 'Teff')

_mmw = None


def mmw_interp(teff, logg, mh):
    global _mmw
    if _mmw is None:
        from scipy.interpolate import RegularGridInterpolator
        t = np.load(ROOT / 'mmw_table.npz')
        _mmw = RegularGridInterpolator((t['teff'], t['logg'], t['mh']), t['mmw'])
    return _mmw([[teff, logg, mh]])[0]


def case_name(lab):
    return 'c{:+.4f}_n{:+.4f}_a{:+.4f}_m{:+.4f}_g{:+.4f}_t{:07.2f}'.format(*lab)


_atm = None


def atmosphere(teff, logg, mh):
    """Trilinear interpolation (log dm, log T, log rho, mmw, log Ne on the common MARCS tau grid)
    of native scaled-solar spherical MARCS models in (Teff, logg, [M/H])."""
    global _atm
    if _atm is None:
        from scipy.interpolate import RegularGridInterpolator
        t = np.load(ROOT / 'mmw_table.npz')
        L = np.log10(t['atm'])
        L[..., 3] = t['atm'][..., 3]
        _atm = RegularGridInterpolator((t['teff'].astype(float), t['logg'], t['mh']), L)
    x = _atm([[teff, logg, mh]])[0]
    dm, temp, rho, ne = (10 ** x[:, k] for k in (0, 1, 2, 4))
    return dm, temp, rho, x[:, 3], ne


def prepare(lab, case, atmos='marcs-linear'):
    from synspec import synthesis
    c, n, a, m, g, t = map(float, lab)
    if atmos == 'innterpol':
        from innterpol.marcs import innterpol
        ca, aa = float(np.clip(c, -1, 1)), float(np.clip(a, -1, 1))
        x, tau = innterpol([m, ca, aa, t, g])
        dm, temp, pg, ne = 10 ** np.asarray(x, dtype=float).T
        mmw = mmw_interp(t, g, m)
        rho = (pg / (1.380649e-16 * temp) - ne) * mmw * 1.67333e-24
        ainp = [m, ca, aa, t, g]
    else:
        dm, temp, rho, mmw, ne = atmosphere(t, g, m)
        ainp = [m, 0.0, 0.0, t, g]
    if np.any(np.diff(dm) <= 0):
        raise RuntimeError('nonmonotonic column mass')
    assert np.all(np.isfinite(rho)) and np.all(rho > 0)
    case.mkdir(parents=True, exist_ok=True)
    for name in ('data', 'fort.19', 'fort.20', 'fort.21', 'tas'):
        dest = case / name
        dest.unlink(missing_ok=True)
        src = TEMPLATE / name
        if name == 'data':   # local copy of the synspec data dir (two iCloud-evicted files restored)
            dest.symlink_to(ROOT / 'vendor/synspec-data')
        elif src.is_symlink():
            dest.symlink_to(src.resolve())
        else:
            shutil.copyfile(src, dest)
    lines = (TEMPLATE / 'fort.5').read_text().splitlines()
    lines[0] = f' {t:.2f} {g:.4f}       ! TEFF, GRAV'
    for k in range(7, 104):
        fields, comment = lines[k].split('!', 1)
        el = comment.strip()
        mode, ab, flag = fields.split()
        dex = m + (c if el == 'C' else n if el == 'N' else a if el in ALPHA_EL else 0.0)
        lines[k] = f' {mode} {float(ab) * 10 ** dex:.6e} {flag}   !{comment}'
    (case / 'fort.5').write_text('\n'.join(lines) + '\n')
    vmic = 2.3379795498263993 - 0.43433033061467907 * g
    f55 = (TEMPLATE / 'fort.55').read_text().splitlines()
    f55[5] = f' {WMIN:.6f} {WMAX:.6f} 250.000000 0 1.000000e-04 0.005000 '
    f55[7] = f' {vmic:.6f}  '
    (case / 'fort.55').write_text('\n'.join(f55) + '\n')
    layers = np.rec.fromarrays([dm, temp, rho, mmw, ne], names='dm,t,rho,mmw,ne')
    synthesis.write8(t, g, len(dm), layers, 'marcs', ofile=str(case / 'fort.8'))
    (case / 'meta.json').write_text(json.dumps(dict(
        labels=dict(zip(LABELS, map(float, lab))), atmosphere=atmos, atmosphere_inputs=ainp,
        vmicro=vmic, window=[WMIN, WMAX])) + '\n')


def run(case):
    env = dict(os.environ, DYLD_LIBRARY_PATH=os.environ.get('DYLD_LIBRARY_PATH', '/usr/local/Cellar/gcc/11.1.0_1/lib/gcc/11'),
               OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', SYNSPEC_MOL_CACHE='0',
               SYNSPEC_ROLL_CACHE='1', SYNSPEC_ROLL_STATS='1')
    t0 = time.perf_counter()
    with (case / 'fort.5').open('rb') as inp, (case / 'stdout').open('wb') as out:
        p = subprocess.run([str(EXE)], cwd=case, stdin=inp, stdout=out, stderr=subprocess.STDOUT,
                           env=env, timeout=3600)
    return p.returncode, time.perf_counter() - t0


# ---- post-processing: R=22500 Gaussian, continuum normalization, common log-lambda grid ----
WAVE = 10 ** np.arange(np.log10(15500.0), np.log10(15800.0), 6e-6)   # APOGEE-like pixels (air)
R = 22500.0


def reduce(case):
    from spectral_math import broaden, cell_average
    sigma = 1 / (R * np.sqrt(8 * np.log(2)))
    dl = 0.00125 / 16000
    scale = float(np.float32(2.997925e18)) / 2.997925e18
    flux = np.loadtxt(case / 'fort.7')
    cont = np.loadtxt(case / 'fort.17')
    for arr in (flux, cont):
        assert np.isfinite(arr).all() and np.all(np.diff(arr[:, 0]) > 0)
        arr[:, 0] /= scale
    lo, hi = max(flux[0, 0], cont[0, 0]), min(flux[-1, 0], cont[-1, 0])
    edges = np.arange(np.log(lo), np.log(hi), dl)
    centers = (edges[1:] + edges[:-1]) / 2
    assert WAVE[0] > lo * np.exp(6 * sigma) and WAVE[-1] < hi * np.exp(-6 * sigma)
    bf, bc = [broaden(cell_average(np.log(a[:, 0]), a[:, 1], edges), sigma / dl) for a in (flux, cont)]
    f = np.interp(np.log(WAVE), centers, bf)
    cc = np.interp(np.log(WAVE), centers, bc)
    assert np.all(f > 0) and np.all(cc > 0)
    return (f / cc).astype(np.float32), cc.astype(np.float32)


def one(lab, keep=False):
    """Prepare, synthesize, reduce; returns dict. Raw case folder removed unless keep."""
    case = WORK / 'cases' / case_name(lab)
    t0 = time.perf_counter()
    try:
        prepare(lab, case)
        rc, sec = run(case)
        if rc:
            raise RuntimeError('synspec rc=%d: %s' % (rc, (case / 'stdout').read_text()[-500:]))
        norm, cont = reduce(case)
        res = dict(ok=True, flux=norm, cont=cont, seconds=sec, total=time.perf_counter() - t0)
    except Exception as e:  # noqa: BLE001
        res = dict(ok=False, error=repr(e)[:800], total=time.perf_counter() - t0)
    if res['ok'] and not keep:
        shutil.rmtree(case, ignore_errors=True)
    return res
