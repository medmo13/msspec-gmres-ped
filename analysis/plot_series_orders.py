"""Series expansion of orders 1 to 7 against dense LU on one strong scatterer of the test set
(Ru hcp(0001), 3d5/2, H42), with GMRES at tol 1e-2. Reads runs/p100/H42 (LU, GMRES, series 1-3) and
runs/b3_series_test/H42 (series 4-7). Writes figures/series_orders_Ru.{pdf,png} and analysis/out/series_orders_Ru.csv."""
import csv, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
mid = 'H42'
ref = np.load(f'runs/p100/{mid}/lu_0/result.npz')['cross_section']
lu = json.load(open(f'runs/p100/{mid}/lu_0/row.json'))
g = json.load(open(f'runs/p100/{mid}/gmres_0/row.json'))
eps = lambda x: float(np.linalg.norm(x - ref) / np.linalg.norm(ref) * 100)
gx = np.load(f'runs/p100/{mid}/gmres_0/result.npz')['cross_section']
rows = [dict(method='dense LU', order='', eps2_pct=0.0, wall_s=lu['wall_s']),
        dict(method='GMRES tol 1e-2', order='', eps2_pct=eps(gx), wall_s=g['wall_s'])]
for n in range(1, 8):
    d = Path(f'runs/p100/{mid}/series{n}_0') if n <= 3 else Path(f'runs/b3_series_test/{mid}/series{n}_0')
    x = np.load(d / 'result.npz')['cross_section']; r = json.load(open(d / 'row.json'))
    rows.append(dict(method='series', order=n, eps2_pct=eps(x) if np.all(np.isfinite(x)) else float('nan'), wall_s=r['wall_s']))
with open('analysis/out/series_orders_Ru.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['method', 'order', 'eps2_pct', 'wall_s']); w.writeheader(); w.writerows(rows)
ser = [r for r in rows if r['method'] == 'series']
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'],
    'mathtext.fontset': 'stixsans',
    'font.size': 8.0,
    'axes.titlesize': 8.5,
    'axes.labelsize': 8.5,
    'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5,
    'legend.fontsize': 7.0,
    'axes.linewidth': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})
fig, ax = plt.subplots(1, 2, figsize=(7.1, 2.85))
o = [r['order'] for r in ser]
ax[0].semilogy(o, [r['eps2_pct'] for r in ser], 'o-', c='#6A3D9A', lw=1.4, ms=4.5, label='Series')
ax[0].axhline(rows[1]['eps2_pct'], c='#0F4D92', ls='--', lw=1.3, label=r'GMRES, tol $10^{-2}$')
ax[0].set_xlabel(r'Series order $n_{\max}$'); ax[0].set_ylabel(r'$\varepsilon_2$ against dense LU (%)')
ax[0].set_xticks(o)
ax[1].semilogy(o, [r['wall_s'] for r in ser], 'o-', c='#6A3D9A', lw=1.4, ms=4.5, label='Series')
ax[1].axhline(rows[1]['wall_s'], c='#0F4D92', ls='--', lw=1.3, label=r'GMRES, tol $10^{-2}$ (1 thread)')
ax[1].axhline(rows[0]['wall_s'], c='#B64342', ls=':', lw=1.3, label='Dense LU (8 threads)')
ax[1].set_xlabel(r'Series order $n_{\max}$'); ax[1].set_ylabel('Wall time (s)')
ax[1].set_xticks(o)
for k, a in enumerate(ax):
    a.legend(fontsize=7.0, frameon=False)
    a.text(-0.16, 1.04, '(%s)' % 'ab'[k], transform=a.transAxes, fontweight='bold', fontsize=9.0)
fig.tight_layout()
for ext in ('pdf', 'png'):
    fig.savefig(f'figures/series_orders_Ru.{ext}', dpi=300)
for r in rows: print(r)
