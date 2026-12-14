"""Figures 1-3 and the dz analysis of the preprint.
Usage: python3 figures.py results/singularities_up_to_10_symbols.csv figures/
dz is the offset in z of the real point below each singularity from the mean
layer of the attractor, defined as the least-squares polynomial of degree DEG
in |x| through all the points: dz = z - p(|x|)."""
import sys, os, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
DEG = 5
csv, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
rows, words = [], []
for l in list(open(csv))[1:]:
    p = l.strip().split(',')
    if len(p) >= 16:
        rows.append([float(v) for v in p[2:]]); words.append(p[0])
a = np.array(rows); L = np.array([len(w) for w in words])
im, Cr, Ci, Dr, Di = a[:, 2], a[:, 3], a[:, 4], a[:, 5], a[:, 6]
ax_, z = np.abs(a[:, 11]), a[:, 13]
print('singularities', len(a), ' orbits', len(set(words)))
print('Im D range %.1f .. %.1f, min Im D/|D| %.4f' % (Di.min(), Di.max(), (Di / np.hypot(Dr, Di)).min()))
# mean layer and dz
for d in (3, 5, 7, 9):
    r = z - np.polyval(np.polyfit(ax_, z, d), ax_)
    print('mean layer deg %d: rms dz %.2e' % (d, np.sqrt(np.mean(r ** 2))))
dz = z - np.polyval(np.polyfit(ax_, z, DEG), ax_)
dev = {}
for nm, v in [('Re C', Cr), ('Im C', Ci), ('Re D', Dr), ('Im D', Di)]:
    dev[nm] = v - np.polyval(np.polyfit(im, v, 7), im)
    print('corr(deviation of %s from curve in Im t0, dz) = %.3f' % (nm, np.corrcoef(dev[nm], dz)[0, 1]))
plt.rcParams.update({'font.size': 9, 'figure.dpi': 200})
cmap = plt.get_cmap('viridis')
# Figure 1
fig, axp = plt.subplots(figsize=(4.6, 3.2))
sc = axp.scatter(im, Di, c=L, s=6, cmap=cmap, vmin=2, vmax=10)
axp.set_xlabel(r'$\mathrm{Im}\,t_0$'); axp.set_ylabel(r'$\mathrm{Im}\,D$')
axp.set_ylim(0, None)
cb = fig.colorbar(sc, ax=axp); cb.set_label('symbols in the orbit')
fig.tight_layout(); fig.savefig(os.path.join(outdir, 'fig1_imD.pdf')); plt.close(fig)
# Figure 2
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.8))
axs[0].scatter(ax_, z, s=3, c='k')
axs[0].set_xlabel(r'$|x|$'); axs[0].set_ylabel(r'$z$')
sc = axs[1].scatter(ax_, dz * 1e3, s=4, c=im, cmap=cmap)
axs[1].set_xlabel(r'$|x|$'); axs[1].set_ylabel(r'$dz$ ($\times 10^{-3}$)')
cb = fig.colorbar(sc, ax=axs[1]); cb.set_label(r'$\mathrm{Im}\,t_0$')
fig.tight_layout(); fig.savefig(os.path.join(outdir, 'fig2_sheet.pdf')); plt.close(fig)
# Figure 3
fig, axs = plt.subplots(1, 3, figsize=(6.6, 2.3))
for axp, nm in zip(axs, ['Re C', 'Re D', 'Im D']):
    e = int(np.floor(np.log10(np.max(np.abs(dev[nm])))))
    sc = 10.0 ** (-e) if e < -1 else 1.0
    axp.scatter(dz * 1e3, dev[nm] * sc, s=3, c='k')
    axp.set_xlabel(r'$dz$ ($\times 10^{-3}$)')
    lab = {'Re C': r'$\mathrm{Re}\,C$', 'Re D': r'$\mathrm{Re}\,D$', 'Im D': r'$\mathrm{Im}\,D$'}[nm]
    axp.set_title('deviation of ' + lab + ((r' ($\times 10^{%d}$)' % e) if sc != 1.0 else ''), fontsize=9)
    axp.text(0.04, 0.9, 'r = %.3f' % np.corrcoef(dev[nm], dz)[0, 1], transform=axp.transAxes)
fig.tight_layout(); fig.savefig(os.path.join(outdir, 'fig3_dz.pdf')); plt.close(fig)
