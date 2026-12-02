"""Resumable full-APOGEE-range synthesis of the pilot jobs (run on Hulk/Thing after `source hge-env.sh`).

usage: python run_pilot.py <pilot dir> <workers> [<host index> <n hosts>]
  <pilot dir>/design/jobs.csv, nodes.csv and atm_nodes.npz (from marcs_interp.py) are read.
  Job j is done by host (j % n_hosts == host index). Output: <pilot dir>/spectra/<job>.npy
  (float32 [2, npix]: normalized flux, continuum) + spectra/log_<host>.jsonl. Existing .npy are skipped.
Synthesis = synth.py setup (DR17 line lists, 0.005 A, DR17 vmicro, R=22,500) over 15120-16980 A, analysed
15140-16960 A, with the interpolated MARCS atmosphere of the node; element offsets edit fort.5 on top of the
scaled abundances (atmosphere unchanged, as in a mini grid).
"""
import json
import os
import shutil
import socket
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.environ['HGE_ROOT'], 'hge/irregular-interp-test/scripts'))
import synth  # noqa: E402

LO, HI = 15140.0, 16960.0
synth.WMIN, synth.WMAX = LO - 20, HI + 20
synth.R = float(os.environ.get('HGE_R', 22500))            # output resolution; 40,000 grid: HGE_R=40000 HGE_DLOG=3e-6
# Output wavelength grid. Default: air, 6e-6. HGE_VAC=1: vacuum log grid aligned with the APOGEE DR17 one (log10 = 4.180476 + k*HGE_DLOG).
DLOG = float(os.environ.get('HGE_DLOG', 6e-6))
if os.environ.get('HGE_VAC') == '1':
    _k = np.arange(np.ceil((np.log10(LO) - 4.180476) / DLOG), np.floor((np.log10(HI) - 4.180476) / DLOG) + 1)
    OUTWAVE = 10 ** (4.180476 + _k * DLOG)
    _s2 = (1e4 / OUTWAVE) ** 2                                   # Ciddor (1996), as in APOGEE airvac
    synth.WAVE = OUTWAVE / (1 + 5.792105e-2 / (238.0185 - _s2) + 1.67917e-3 / (57.362 - _s2))   # air positions sampled from the synthesis
else:
    OUTWAVE = synth.WAVE = 10 ** np.arange(np.log10(LO), np.log10(HI), DLOG)
PILOT = Path(sys.argv[1]).resolve()
_A = None


def atm_for(node):
    global _A
    if _A is None:
        z = np.load(PILOT / 'design' / 'atm_nodes.npz')
        _A = dict(zip(z['node'].tolist(), z['atm']))
    a = _A[node]
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4]


def one(job, node, lab, offsets):
    case = synth.WORK / 'pilot-cases-lowco' / f'j{job:05d}'
    t0 = time.perf_counter()
    try:
        synth.atmosphere = lambda t, g, m, _n=node: atm_for(_n)    # interpolated MARCS of this node
        synth.prepare(tuple(lab), case)
        if offsets:
            lines = (case / 'fort.5').read_text().splitlines()
            hit = set()
            for k in range(5, 104):
                fields, comment = lines[k].split('!', 1)
                el = comment.strip()
                if el in offsets:
                    mode, ab, flag = fields.split()
                    lines[k] = f' {mode} {float(ab) * 10 ** offsets[el]:.6e} {flag}   !{comment}'
                    hit.add(el)
            assert hit == set(offsets), (hit, offsets)
            (case / 'fort.5').write_text('\n'.join(lines) + '\n')
        rc, sec = synth.run(case)
        if rc:
            raise RuntimeError('synspec rc=%d: %s' % (rc, (case / 'stdout').read_text()[-400:]))
        flux, cont = synth.reduce(case)
        tmp = PILOT / 'spectra' / f'.tmp_{job:05d}_{os.getpid()}.npy'   # atomic: a killed job never leaves a partial spectrum
        np.save(tmp, np.stack([flux, cont]))
        os.replace(tmp, PILOT / 'spectra' / f'{job:05d}.npy')
        res = dict(ok=True, seconds=sec)
        shutil.rmtree(case, ignore_errors=True)
    except Exception as e:  # noqa: BLE001
        res = dict(ok=False, error=repr(e)[:600])
    res.update(job=job, total=time.perf_counter() - t0)
    return res


def main():
    workers = int(sys.argv[2])
    hi, nh = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
    jobs = pd.read_csv(PILOT / 'design' / 'jobs.csv', keep_default_na=False)
    nodes = pd.read_csv(PILOT / 'design' / 'nodes.csv').set_index('node')
    ok = dict(zip(*[np.load(PILOT / 'design' / 'atm_nodes.npz')[k].tolist() for k in ('node', 'ok')]))
    (PILOT / 'spectra').mkdir(exist_ok=True)
    wf = PILOT / 'spectra' / 'wave.npy'
    wf.exists() or np.save(wf, OUTWAVE)
    todo = [r for r in jobs.itertuples() if r.job % nh == hi and ok[r.node]
            and not (PILOT / 'spectra' / f'{r.job:05d}.npy').exists()]
    print(f'{socket.gethostname()}: {len(todo)} jobs to do', flush=True)
    log = PILOT / 'spectra' / f'log_{socket.gethostname().split(".")[0]}.jsonl'
    t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        futs = [ex.submit(one, r.job, r.node, nodes.loc[r.node, ['C', 'N', 'alpha', 'M', 'logg', 'Teff']].values,
                          json.loads(r.offsets) if r.offsets else None) for r in todo]
        for k, f in enumerate(as_completed(futs), 1):
            res = f.result()
            with log.open('a') as fh:
                fh.write(json.dumps(res) + '\n')
            if not res['ok'] or k % 50 == 0 or k == len(futs):
                el = time.time() - t0
                print(f'{k}/{len(futs)} {el/3600:.2f} h, {k/el*3600:.0f}/h'
                      + ('' if res['ok'] else f"  FAIL job {res['job']}: {res['error'][:200]}"), flush=True)


if __name__ == '__main__':
    main()
