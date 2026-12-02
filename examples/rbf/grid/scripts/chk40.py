"""R=40,000 outputs convolved to R=22,500 must reproduce the stored R=22,500 files (flux and continuum separately)."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
w4 = np.load('/home/x51j468/hge-synspec/t40/spectra/wave.npy'); w2 = np.load('/home/x51j468/hge-synspec/runs/full1/spectra/wave.npy'); dl = np.log(w4[1] / w4[0]); s4 = 1 / (40000 * 2.35482); s2 = 1 / (22500 * 2.35482); sg = np.sqrt(s2 ** 2 - s4 ** 2) / dl
print('pixels', len(w4), 'step', np.log10(w4[1] / w4[0]), 'kernel sigma (px)', sg)
for j in (5, 900, 7777, 15000):
    a = np.load(f'/home/x51j468/hge-synspec/t40/spectra/{j:05d}.npy').astype(float); b = np.load(f'/home/x51j468/hge-synspec/runs/full1/spectra/{j:05d}.npy').astype(float)
    f = gaussian_filter1d(a[0] * a[1], sg, mode='nearest'); c = gaussian_filter1d(a[1], sg, mode='nearest'); n = np.interp(np.log(w2), np.log(w4), f / c); k = slice(80, -80); print(j, 'norm max diff', np.abs(n - b[0])[k].max(), 'rms', np.sqrt(((n - b[0])[k] ** 2).mean()), 'cont rel', np.abs(np.interp(np.log(w2), np.log(w4), c) / b[1] - 1)[k].max(), 'R40k depth %.3f vs %.3f' % (a[0].min(), b[0].min()))
