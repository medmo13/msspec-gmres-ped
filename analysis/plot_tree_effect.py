"""Where does the tree preconditioner help? Ratio of GMRES steps (and wall time) without / with the tree,
against rho and cluster size, from analysis/out/ablation_nopre.csv (100 clusters, tol 1e-2 and 1e-6)
and analysis/out/big_nopre.csv (3 large clusters, tol 1e-3). Writes figures/tree_effect.png."""
import csv, statistics as st
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
r = list(csv.DictReader(open('analysis/out/ablation_nopre.csv')))
print('columns:', list(r[0].keys()))
fig, ax = plt.subplots(1, 3, figsize=(12, 3.8))
for tol, mk in (('1e-2', 'o'), ('1e-6', 's')):
    x = [d for d in r if d['tol'] == tol and d['tree_ok'] == '1' and d['nopre_ok'] == '1']
    q = [int(d['nopre_steps']) / int(d['tree_steps']) for d in x]
    rho = [float(d['rho']) for d in x]; na = [int(d['natoms']) for d in x]
    w = [float(d['nopre_wall_s']) / float(d['tree_wall_s']) for d in x]
    c = ['tab:red' if v >= 1 else 'tab:blue' for v in rho]
    ax[0].scatter(rho, q, c=c, marker=mk, s=18, alpha=.7, label=f'tol {tol}')
    ax[1].scatter(na, q, c=c, marker=mk, s=18, alpha=.7, label=f'tol {tol}')
    ax[2].scatter(rho, w, c=c, marker=mk, s=18, alpha=.7, label=f'tol {tol}')
    print(tol, 'n', len(x), 'median step ratio %.2f' % st.median(q), 'median wall ratio %.2f' % st.median(w),
          'spearman(q,rho) %.2f' % spearmanr(q, rho)[0], 'spearman(q,natoms) %.2f' % spearmanr(q, na)[0])
b = {}
for d in csv.DictReader(open('analysis/out/big_nopre.csv')):
    b.setdefault(d['case'], {})[d['preconditioner']] = float(d['wall_s'])
for k, v in b.items():
    print('large', k, 'wall ratio %.2f' % (v['no tree'] / v['tree']))
for a, xl, yl in ((ax[0], r'spectral radius $\rho$', 'steps without / with tree'),
                  (ax[1], 'atoms', 'steps without / with tree'),
                  (ax[2], r'spectral radius $\rho$', 'wall time without / with tree')):
    a.axhline(1, ls='--', c='k', lw=.8); a.set_xlabel(xl); a.set_ylabel(yl); a.set_ylim(0.8, 1.9)
ax[0].legend(fontsize=8, title='red: rho>=1, blue: rho<1', title_fontsize=7)
fig.tight_layout(); fig.savefig('figures/tree_effect.png', dpi=150)
print('wrote figures/tree_effect.png')
