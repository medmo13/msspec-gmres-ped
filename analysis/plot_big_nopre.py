"""Large clusters: GMRES with and without the tree preconditioner at tolerance 1e-3 (D45).

Reads runs/big (tree), runs/big_nopre (M = I, cap 200) and the dense-LU reference runs/big_lu.
Left: steps to reach the tolerance (min to max over the right-hand sides). Right: eps_2 and eps_inf against dense LU (percent).
Writes figures/big_nopre.png/.pdf and analysis/out/big_nopre.csv."""
import csv, json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
from evaluate import metrics  # noqa: E402

CASES = [('B01', 'LiF, 800 eV\n277 atoms\n$\\rho$ 0.56'), ('B05', 'S, 2p\n280 atoms\n$\\rho$ 1.04'), ('B06', 'Ir, 4f$_{7/2}$\n288 atoms\n$\\rho$ 2.24')]
TREE, NOTREE = '#0F4D92', '#E8A33D'
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10, 'axes.linewidth': 1.2, 'axes.spines.top': False, 'axes.spines.right': False})
rows = []
for c, _ in CASES:
    ref = np.load(ROOT / 'runs/big_lu' / c / 'lu_0/result.npz')['cross_section']
    for lab, s, m in (('tree', 'big', 'gmres_0'), ('no tree', 'big_nopre', 'nopre_0')):
        d = ROOT / 'runs' / s / c / m
        r = json.loads((d / 'row.json').read_text()); e = metrics(np.load(d / 'result.npz')['cross_section'], ref)
        assert r['tol'] == 0.001 and r['run_status'] == 'ok', (c, lab)
        rows.append(dict(case=c, preconditioner=lab, steps_min=int(r['iters_min']), steps_max=int(r['iters_max']), wall_s=r['wall_s'],
                         eps2_pct=100 * e['eps_2'], epsinf_pct=100 * e['eps_inf']))
with open(ROOT / 'analysis/out/big_nopre.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(list(rows[0]))
for r in rows: print(r)

fig, ax = plt.subplots(1, 3, figsize=(11, 3.6), gridspec_kw=dict(wspace=0.4, width_ratios=[1.2, 1, 1]))
x = np.arange(len(CASES)); wd = 0.36
for k, (lab, col) in enumerate((('tree', TREE), ('no tree', NOTREE))):
    sel = [r for r in rows if r['preconditioner'] == lab]
    off = (k - 0.5) * wd
    lo = np.array([r['steps_min'] for r in sel]); hi = np.array([r['steps_max'] for r in sel])
    ax[0].bar(x + off, hi, wd, color=col, label='tree preconditioner' if lab == 'tree' else 'no preconditioner ($M=I$)')
    ax[0].bar(x + off, lo, wd, color='white', alpha=.35)
    for xi, h in zip(x + off, hi): ax[0].text(xi, h + .5, str(h), ha='center', fontsize=8)
    for j, key in ((1, 'eps2_pct'), (2, 'epsinf_pct')):
        v = [r[key] for r in sel]; ax[j].bar(x + off, v, wd, color=col)
        for xi, h in zip(x + off, v): ax[j].text(xi, h * 1.03, '%.2g' % h, ha='center', va='bottom', rotation=90, fontsize=8)
for a, t in zip(ax, ('steps to tolerance $10^{-3}$\n(light part: fewest steps over the RHS)', '$\\varepsilon_2$ against dense LU (%)', '$\\varepsilon_\\infty$ against dense LU (%)')):
    a.set_xticks(x); a.set_xticklabels([n for _, n in CASES], fontsize=8); a.set_title(t, fontsize=9)
ax[0].legend(frameon=False, fontsize=8, loc='upper left')
for a in ax[1:]: a.set_ylim(0, a.get_ylim()[1] * 1.25)
fig.savefig(ROOT / 'figures/big_nopre.png', dpi=300, bbox_inches='tight'); fig.savefig(ROOT / 'figures/big_nopre.pdf', bbox_inches='tight')
print('wrote figures/big_nopre')
