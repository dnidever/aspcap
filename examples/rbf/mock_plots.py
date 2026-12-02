"""Diagnostic plots for the mock self-consistency test: spectra with best-fit models, and recovered minus true labels and abundances."""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
src = open(os.path.join(os.path.dirname(__file__), 'mock_self_consistency.py')).read(); exec(src[:src.index('lib = np.loadtxt')])
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True); INK, MUTED, MODEL, GRID = '#2b2b29', '#8a8a83', '#2a78d6', '#e6e5df'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': .6})
lib = np.loadtxt(R + '/lib.csv', delimiter=','); Lb = StartLibrary(M, Mk, lib); res = pd.read_csv(R + '/mock_results.csv')
LINES = {'Mg': 15745.0, 'Al': 16723.5, 'Si': 15964.4, 'Ca': 16155.2, 'Ti': 15719.9, 'Mn': 15221.6, 'Fe': 15211.7, 'Ni': 16818.8, 'Ce': 15789.1, 'K': 15172.5, 'V': 15929.7, 'Na': 16378.3}
def mock(j, sn, seed):
    z = np.load(R + f'/raw/{j:03d}.npz'); f = np.interp(fine, airtovac(z['wair']), z['flux']); c = np.interp(fine, airtovac(z['wc']), z['cont']); obs, cont = B @ f, B @ c; r = np.random.default_rng(seed)
    shape = 1 + sum(a * np.sin(b * (w - 16000) / 900 + p) for a, b, p in zip([.12, .05, .02], [1.5, 4, 9], r.uniform(0, 6, 3))); y0 = obs / np.median(obs[good]) * shape * 3000; err = np.abs(y0) / sn; return y0 + r.normal(size=len(w)) * err, err
for j in [int(x) for x in sys.argv[2].split(',')]:
    y, err = mock(j, 100, 1000 + j); fit = fit_blind(M, w, y, err, Mk, Lb, segments=SEG, mask=good, max_iterations=40); t = N.loc[j, LAB].values.astype(float); ot = np.array(D['offsets'][j]); ab = absolute_abundances(M, fit)
    yn, mn, en = y / fit.continuum, fit.model / fit.continuum, err / fit.continuum; use = fit.used
    fig = plt.figure(figsize=(13, 9.5)); gs = fig.add_gridspec(5, 4, height_ratios=[2.2, .8, 2.2, .8, 2.6], hspace=.95, wspace=.25)
    for ci, (a, b) in enumerate(SEG):
        s = (w > a) & (w < b); sub = gs[0:2, :] if ci == 0 else gs[2:4, :2] if ci == 1 else gs[2:4, 2:]; g2 = sub.subgridspec(2, 1, height_ratios=[2.2, .8], hspace=.05); ax, axr = fig.add_subplot(g2[0]), fig.add_subplot(g2[1])
        ax.plot(w[s], np.where(use, yn, np.nan)[s], color=INK, lw=.7, label='mock data (S/N 100)'); ax.plot(w[s], np.where(use, mn, np.nan)[s], color=MODEL, lw=.9, label='best-fit model'); ax.set_xlim(a, b); ax.set_ylim(np.nanpercentile(np.where(use, yn, np.nan)[s], .3) - .05, 1.08); ax.tick_params(labelbottom=False); ax.set_ylabel('normalized flux')
        rr = np.where(use, yn - mn, np.nan)[s]; axr.fill_between(w[s], -np.where(use, en, np.nan)[s], np.where(use, en, np.nan)[s], color=GRID, lw=0, label='±1σ noise'); axr.plot(w[s], rr, color=INK, lw=.5); axr.axhline(0, color=MODEL, lw=.8); axr.set_xlim(a, b); axr.set_ylim(-.05, .05); axr.set_ylabel('data − model'); axr.set_xlabel('vacuum wavelength (Å)')
        if ci == 0: ax.legend(loc='lower left', frameon=False, ncol=2); axr.legend(loc='upper right', frameon=False, fontsize=8)
    zs = gs[4, :].subgridspec(1, 6, wspace=.3)
    for q, el in enumerate(['Fe', 'Mg', 'Al', 'Ca', 'Mn', 'Ce']):
        ax = fig.add_subplot(zs[q]); c0 = LINES[el]; s = (w > c0 - 2.2) & (w < c0 + 2.2) & use; ax.errorbar(w[s], yn[s], en[s], fmt='o', ms=2.5, color=INK, elinewidth=.6, label='data'); ax.plot(w[s], mn[s], color=MODEL, lw=1.4, label='model')
        k = M.elements.index(el); ax.set_title(f'{el} {c0:.1f} Å\nfit [{el}/H] {ab[el][0]:+.3f}±{ab[el][1]:.3f}\ntrue {t[3] + ot[k] + (t[2] if el in ("Mg", "Si", "S", "Ca", "Ti") else 0):+.3f}', fontsize=8, color=INK); ax.tick_params(labelsize=7); ax.xaxis.set_major_locator(plt.MaxNLocator(3)); ax.ticklabel_format(axis='x', useOffset=False, style='plain')
    L = fit.labels; Le = fit.label_errors; fig.suptitle(f'Mock star {j}: true Teff {t[5]:.0f}  log g {t[4]:.2f}  [M/H] {t[3]:+.2f}  [α/M] {t[2]:+.2f}  [C/M] {t[0]:+.2f}  [N/M] {t[1]:+.2f}  (offsets up to ±{D["amp"][j]:.1f} dex)\n'
                 f'blind fit:   Teff {L[5]:.1f}±{Le[5]:.1f}  log g {L[4]:.3f}±{Le[4]:.3f}  [M/H] {L[3]:+.3f}±{Le[3]:.3f}  [α/M] {L[2]:+.3f}  [C/M] {L[0]:+.3f}  [N/M] {L[1]:+.3f}   χ²/ν = {fit.reduced_chi2:.2f}', fontsize=10, color=INK, x=.06, ha='left')
    fig.savefig(f'{OUT}/mock_star_{j:02d}_fit.png', dpi=130, bbox_inches='tight'); plt.close(fig); print('star', j, 'done', flush=True)
# recovery summary
x = res[res['mode'] == 'SN100']; keys = ['Teff', 'logg', 'M', 'alpha', 'C', 'N'] + list(M.elements); nm = {'Teff': 'Teff (K)', 'logg': 'log g', 'M': '[M/H]', 'alpha': '[α/M]', 'C': '[C/M]', 'N': '[N/M]'}
fig, axs = plt.subplots(4, 5, figsize=(15, 12), sharex=True); amp = x.amp.values
for ax, k in zip(axs.ravel(), keys):
    d, s = x['d' + k].values, x['s' + k].values; ok = s < (60 if k == 'Teff' else .3)
    ax.errorbar(x.tTeff[ok], d[ok], s[ok], fmt='none', ecolor=GRID, elinewidth=.8, zorder=1); sc = ax.scatter(x.tTeff[ok], d[ok], c=np.where(amp[ok] > .3, '#2a78d6', np.where(amp[ok] > .1, '#eb6834', INK)), s=14, zorder=2, edgecolors='white', linewidths=.4)
    ax.axhline(0, color=MUTED, lw=.8); lim = (40 if k == 'Teff' else .12 if k in ('logg', 'M', 'alpha', 'C', 'N') else .12); ax.set_ylim(-lim, lim); rs = 1.4826 * np.median(np.abs(d - np.median(d)))
    out = int((np.abs(d[ok]) > lim).sum()); note = [f'{(~ok).sum()} with σ>0.3 not shown'] * (not ok.all()) + [f'{out} beyond axis'] * (out > 0)
    ax.set_title(f'{nm.get(k, "[" + k + "/H]")}   scatter {rs:.3g}, median σ {np.median(s):.3g}' + ('\n' + ', '.join(note) if note else '\n '), fontsize=8.5, color=INK)
for ax in axs[-1]: ax.set_xlabel('true Teff (K)')
for ax in axs[:, 0]: ax.set_ylabel('fitted − true')
from matplotlib.lines import Line2D
fig.legend([Line2D([], [], marker='o', ls='', color=c) for c in ('#2a78d6', '#eb6834', INK)], ['offsets up to ±0.4 dex', '±0.2 dex', 'no offsets'], loc='upper right', ncol=3, frameon=False)
fig.suptitle('Blind fits of 60 mock APOGEE stars at S/N 100 (20 free parameters each); bars are the quoted 1σ errors', x=.06, ha='left', fontsize=11, color=INK); fig.tight_layout(rect=(0, 0, 1, .96)); fig.savefig(f'{OUT}/mock_recovery_sn100.png', dpi=130); print('summary done')
