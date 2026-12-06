"""GMRES after exactly 1, 2 and 3 steps, with the tree preconditioner and without it (M = I), against dense LU.

Reads runs/p100_steps/<case>/k{1,2,3}_0 (tree), runs/nopre_steps/<case>/nk{1,2,3}_0 (no tree, D46) and the LU run
runs/p100/<case>/lu_0. Clusters are split at rho = 1. Writes analysis/out/nopre_steps.csv and figures/nopre_steps.png/.pdf.
"""
import sys as _s, pathlib as _p; _s.path.insert(0, str(_p.Path(__file__).resolve().parent)); from evaluate import lu_path
import csv
import json
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
from evaluate import metrics  # noqa: E402
RUNS = ROOT / 'runs'
METHODS = [('tree 1', 'p100_steps', 'k1_0'), ('tree 2', 'p100_steps', 'k2_0'), ('tree 3', 'p100_steps', 'k3_0'),
           ('M=I 1', 'nopre_steps', 'nk1_0'), ('M=I 2', 'nopre_steps', 'nk2_0'), ('M=I 3', 'nopre_steps', 'nk3_0')]
COLOR = {'t': '#0F4D92', 'M': '#B64342'}
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10, 'axes.linewidth': 1.2,
                     'axes.spines.top': False, 'axes.spines.right': False})

rows = []
for sd in sorted((RUNS / 'nopre_steps').iterdir()):
    if not sd.is_dir():
        continue
    ref = lu_path(RUNS / 'p100' / sd.name)
    if not (ref / 'result.npz').exists():
        continue
    rho = float(json.loads((ref / 'row.json').read_text())['rho'])
    y = np.load(ref / 'result.npz')['cross_section']
    for lab, s, name in METHODS:
        f = RUNS / s / sd.name / name / 'result.npz'
        if f.exists():
            a = np.load(f)['cross_section']
            if np.all(np.isfinite(a)):
                rows.append(dict(case=sd.name, rho=rho, method=lab, eps2=metrics(a, y)['eps_2'] * 100,
                                 one_minus_r=1 - float(np.corrcoef(a, y)[0, 1])))
with open(ROOT / 'analysis/out/nopre_steps.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('columns:', list(rows[0]), len(rows), 'rows')

fig, axes = plt.subplots(2, 2, figsize=(8, 6), sharey='row')
rng = np.random.default_rng(1)
for r_, (key, yl) in enumerate([('eps2', r'$\varepsilon_2$ against dense LU (%)'), ('one_minus_r', r'$1-r$ (Pearson)')]):
    for c_, (title, sel) in enumerate([(r'weak scatterers, $\rho<1$', lambda r: r < 1), (r'strong scatterers, $\rho\geq1$', lambda r: r >= 1)]):
        ax = axes[r_, c_]
        for i, (lab, _, _) in enumerate(METHODS):
            v = np.array([x[key] for x in rows if x['method'] == lab and sel(x['rho'])])
            ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=10, color=COLOR[lab[0]], alpha=0.45, lw=0)
            med = np.median(v)
            ax.hlines(med, i - 0.38, i + 0.38, color='k', lw=2)
            print(key, title, lab, len(v), 'median %.4g' % med)
        ax.set_yscale('log'); ax.set_xticks(range(6)); ax.set_xticklabels([m[0].replace('tree ', 'tree\n').replace('M=I ', 'M=I\n') for m in METHODS], fontsize=8)
        if r_ == 0:
            ax.set_title(title, fontsize=10)
        if c_ == 0:
            ax.set_ylabel(yl)
        if key == 'eps2':
            ax.axhline(10, color='0.5', lw=0.8, ls=':')
fig.text(0.5, -0.01, 'GMRES stopped after 1, 2 or 3 steps; blue: tree preconditioner, red: M = I. One dot per cluster; black bar: median.', ha='center', fontsize=7)
fig.tight_layout()
fig.savefig(ROOT / 'figures/nopre_steps.png', dpi=200, bbox_inches='tight'); fig.savefig(ROOT / 'figures/nopre_steps.pdf', bbox_inches='tight')
