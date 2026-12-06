"""One condensed figure for the article: error and correlation per method, error against rho, steps with and without the tree.

Reads the same files as plot_p100_results.py and ablation_nopre.py. Writes figures/p100_condensed.png and .pdf.
"""
import csv, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors
import matplotlib.ticker
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
import plot_p100_results as P

plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 7.5, 'axes.linewidth': 0.8,
                     'axes.spines.top': False, 'axes.spines.right': False})
sets = [('GMRES\n$10^{-2}$', 'p100_eval.csv', 'gmres', '#0F4D92'), ('GMRES\n$10^{-3}$', 'p100_tol3_eval.csv', 'gmres', '#3775BA'),
        ('GMRES\n$10^{-6}$', 'p100_tol6_eval.csv', 'gmres', '#06294F'), ('Series\n1', 'p100_eval.csv', 'series1', '#42949E'),
        ('Series\n2', 'p100_eval.csv', 'series2', '#8BCF8B'), ('Series\n3', 'p100_eval.csv', 'series3', '#9A4D8E')]
labs = ['gmres_e2c67', 'gmres_e3', 'gmres_e6c67', 'series1', 'series2', 'series3']
rho = {r['mat_id']: float(r['rho']) for r in csv.DictReader(open(ROOT / 'platform/materials_v2.csv'))}
rng = np.random.default_rng(1)


def box(ax, k, v, col):
    ax.boxplot([v], positions=[k], widths=0.55, showfliers=False, patch_artist=True,
               boxprops={'facecolor': col, 'alpha': 0.35, 'edgecolor': col}, medianprops={'color': 'black', 'lw': 1.2},
               whiskerprops={'color': col}, capprops={'color': col})
    ax.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=3, color=col, alpha=0.7, lw=0)


fig = plt.figure(figsize=(7.1, 2.9))
gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 0.9, 0.04], wspace=0.62, left=0.085, right=0.9, top=0.9, bottom=0.25)
a, b, d = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
cax = fig.add_subplot(gs[3])
pe = {}
for r in csv.DictReader(open(ROOT / 'analysis/out/p100_extra_metrics.csv')):
    pe.setdefault(r['label'], {})[r['case']] = 1 - float(r['pearson'])
cm = plt.get_cmap('viridis'); norm = matplotlib.colors.LogNorm(0.3, 3)
sc = None


def strip(ax, k, cases, v, col):
    ax.boxplot([v], positions=[k], widths=0.6, showfliers=False, patch_artist=True,
               boxprops={'facecolor': 'none', 'edgecolor': col, 'lw': 1.1}, medianprops={'color': col, 'lw': 1.6},
               whiskerprops={'color': col, 'lw': 0.8}, capprops={'color': col, 'lw': 0.8})
    return ax.scatter(k + rng.uniform(-0.2, 0.2, len(v)), v, s=5, c=[rho[c] for c in cases], cmap=cm, norm=norm, lw=0, alpha=0.9, zorder=3)


for k, ((lab, f, m, col), key) in enumerate(zip(sets, labs)):
    rs = P.load_all(f, m)
    sc = strip(a, k, [r['case'] for r in rs], np.array([max(float(r['eps_2']), 1e-8) for r in rs]), col)
    cs = list(pe[key]); strip(b, k, cs, np.array([max(pe[key][c], 1e-14) for c in cs]), col)
a.axhline(1.0, color='grey', ls=':', lw=0.8); a.text(-0.4, 1.6, 'error = signal', fontsize=6, color='grey', ha='left')
for x, y in ((a, r'$\varepsilon_2$ against dense LU'), (b, '$1-r$ against dense LU')):
    x.set_yscale('log'); x.set_xticks(range(6)); x.set_xticklabels(['$10^{-2}$', '$10^{-3}$', '$10^{-6}$', '1', '2', '3'], fontsize=6.5)
    x.text(1, -0.2, 'GMRES, tolerance', transform=x.get_xaxis_transform(), ha='center', fontsize=6)
    x.text(4, -0.2, 'series, order', transform=x.get_xaxis_transform(), ha='center', fontsize=6)
    x.set_ylabel(y); x.axvline(2.5, color='0.8', lw=0.6)
a.set_ylim(1e-8, 1e3)
cb = fig.colorbar(sc, cax=cax); cb.set_label(r'$\rho$ of the cluster', fontsize=6.5); cb.ax.tick_params(labelsize=6)
cb.set_ticks([0.3, 1, 3]); cb.set_ticklabels(['0.3', '1', '3']); cb.ax.minorticks_off()
rows = list(csv.DictReader(open(ROOT / 'analysis/out/ablation_nopre.csv')))
for tol, col in (('1e-2', '#0F4D92'), ('1e-6', '#B64342')):
    R = [r for r in rows if r['tol'] == tol and r['tree_ok'] == '1' and r['nopre_ok'] == '1']
    d.scatter([int(r['tree_steps']) for r in R], [int(r['nopre_steps']) for r in R], s=6, color=col, alpha=0.8, lw=0,
              label='tolerance $10^{-%s}$' % tol[-1])
d.plot([1, 120], [1, 120], 'k:', lw=0.8); d.set_xscale('log'); d.set_yscale('log')
d.set_xlabel('steps with tree'); d.set_ylabel(r'steps without tree ($\mathbf{M}=\mathbf{I}$)'); d.legend(frameon=False, fontsize=6, loc='upper left')
for x, t in ((a, '(a) Error'), (b, '(b) Pearson correlation'), (d, '(c) Steps')):
    x.set_title(t, loc='left', fontsize=8, fontweight='bold')
fig.savefig(ROOT / 'figures/p100_condensed.png', dpi=300, bbox_inches='tight'); fig.savefig(ROOT / 'figures/p100_condensed.pdf', bbox_inches='tight')
print('ok')
