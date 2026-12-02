"""Time full APOGEE-range synspec spectra (15120-16980 A synthesized) on this host.
usage: python timing_full.py <nworkers>"""
import sys, time, os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
sys.path.insert(0, os.path.join(os.environ['HGE_ROOT'], 'hge/irregular-interp-test/scripts'))
import synth
LO, HI = 15140.0, 16960.0
synth.WMIN, synth.WMAX = LO - 20, HI + 20
synth.WAVE = 10 ** np.arange(np.log10(LO), np.log10(HI), 6e-6)
LABS = [(c, n, a, m, g, t) for (c, n, a, m, g, t) in [
    (0, 0, 0, 0, 0.5, 3000), (0, 0, 0, 0, 1.0, 3200), (0, 0, 0, 0, 1.4, 3500), (0.75, 1, -0.5, 0, 0.3, 3100),
    (-0.5, 0.5, 0.25, -1.0, 0.5, 3300), (0.5, 1.5, -0.25, 0.5, 0.2, 3000), (-0.25, 0, 0.3, -0.5, 1.2, 3450),
    (0.9, 2.0, 0.0, -2.0, 0.8, 3400)]]


def one(lab):
    case = synth.WORK / 'timing' / synth.case_name(lab)
    t0 = time.perf_counter()
    synth.prepare(lab, case)
    rc, sec = synth.run(case)
    ok = rc == 0
    if ok:
        f, c = synth.reduce(case)
    import shutil; shutil.rmtree(case, ignore_errors=True)
    return lab, ok, sec, time.perf_counter() - t0


if __name__ == '__main__':
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for lab, ok, sec, tot in ex.map(one, LABS):
            print(lab, ok, f'synspec {sec:.1f}s total {tot:.1f}s', flush=True)
