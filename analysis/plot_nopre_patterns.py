"""Theta patterns of GMRES after 1, 2, 3 steps (tree and M = I) against dense LU for chosen clusters (D46)."""
import csv, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]; R = ROOT / 'runs'
sys.path.insert(0, str(ROOT / 'analysis'))
from evaluate import metrics
cases = sys.argv[1:] or ['H01', 'H11']
mat = {x['mat_id']: x for x in csv.DictReader(open(ROOT / 'platform/materials_v2.csv'))}
fig, ax = plt.subplots(len(cases), 3, figsize=(12, 3.3 * len(cases)), squeeze=False)
for i, c in enumerate(cases):
    lu = np.load(R / 'p100' / c / 'lu_0/result.npz')['cross_section']; th = np.arange(-90, 90)
    for k in (1, 2, 3):
        a = ax[i, k - 1]; a.plot(th, lu, 'k', lw=2, label='dense LU')
        for lab, s, n, col in [('tree', 'p100_steps', 'k%d_0' % k, '#0F4D92'), ('M = I', 'nopre_steps', 'nk%d_0' % k, '#B64342')]:
            f = R / s / c / n / 'result.npz'
            if not f.exists() and s == 'nopre_steps': f = R / 'nopre_steps_test' / c / n / 'result.npz'
            if f.exists():
                y = np.load(f)['cross_section']
                a.plot(th, y, color=col, lw=1.2, label='%s, $\\varepsilon_2$=%.1f%%' % (lab, 100 * metrics(y, lu)['eps_2']))
        a.set_title('%s (%s atoms, rho %.2f): %d step%s' % (c, mat[c]['natoms'], float(mat[c]['rho']), k, 's' if k > 1 else ''), fontsize=9)
        a.set_xlabel(r'$\theta$ (deg)'); a.legend(frameon=False, fontsize=7); a.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(ROOT / 'figures/nopre_patterns.png', dpi=150)
