"""Equal-cost comparison on the 100 test clusters: GMRES stopped after exactly k steps (runs/p100_steps, k1..k3)
against the series expansion of order k (runs/p100, series1..3), both against dense LU (runs/p100, lu).
Each set is compared with its own same-session dense LU (runs/p100_steps/<case>/lu_0, runs/p100/<case>/lu_0).
Both use k products with the matrix (GMRES also k tree solves); k0 is the tree preconditioner alone.
Measures: eps_2 on the intensity I and on the anisotropy chi = (I - I0)/I0 (I0 = direct signal), in percent.
Writes analysis/out/equal_cost.csv (one row per case and method) and figures/equal_cost.{pdf,png}."""
import csv, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

P, S = Path('runs/p100'), Path('runs/p100_steps')
def load(p):
    if not (p / 'result.npz').exists(): return None
    d = np.load(p / 'result.npz'); I, I0 = d['cross_section'], d['direct_signal']
    if not np.all(np.isfinite(I)): return (np.full_like(I, np.nan),) * 2
    chi = np.full_like(I, np.nan); ok = I0 > 0.01 * I0.max(); chi[ok] = (I[ok] - I0[ok]) / I0[ok]   # 1 % floor as eps_inf: grazing directions with I0 ~ 0 excluded
    return I, chi
def e2(a, r):
    ok = np.isfinite(r) & np.isfinite(a) if np.all(np.isfinite(a)) else np.isfinite(r)
    return float(np.linalg.norm(a[ok] - r[ok]) / np.linalg.norm(r[ok]) * 100)
rows = []
for c in sorted(x.name for x in P.iterdir() if (x / 'lu_0' / 'row.json').exists()):
    rho = float(json.load(open(P / c / 'lu_0' / 'row.json'))['rho'])
    # each set against its own dense LU; the two LU sets are identical to the last bit on the 97 cases where both exist,
    # so the 3 cases whose steps-set LU was skipped for low RAM use the main-set LU
    # H19, H37, H49 (148-149 atoms) had no LU in either set (low RAM); their LU is in runs/p100_lu_excluded (run later, D-entry)
    X = Path('runs/p100_lu_excluded') / c / 'lu_0'
    ref = {'G': load(S / c / 'lu_0') or load(P / c / 'lu_0') or load(X), 'S': load(P / c / 'lu_0') or load(X)}
    meth = {'G%d' % k: S / c / ('k%d_0' % k) for k in range(4)}
    meth.update({'S%d' % k: P / c / ('series%d_0' % k) for k in (1, 2, 3)})
    # converged GMRES at tolerance 1e-2 (cap 12; the 5 cases that reached it were rerun with cap 67 in runs/p100_cap67)
    C67 = Path('runs/p100_cap67') / c / 'gmres_0'
    meth['T2'] = C67 if (C67 / 'result.npz').exists() else P / c / 'gmres_0'
    for m, p in meth.items():
        x, r0 = load(p), ref['S' if m[0] == 'T' else m[0]]
        ok = x is not None and r0 is not None
        rows.append(dict(case=c, rho=rho, method=m, k=int(m[1]) if m[0] != 'T' else -1,
                         eps2_I=e2(x[0], r0[0]) if ok else '', eps2_chi=e2(x[1], r0[1]) if ok else ''))
with open('analysis/out/equal_cost.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
cases = sorted({r['case'] for r in rows}); print('cases', len(cases), 'rows', len(rows))
def val(m, key, strong):
    return np.array([r[key] for r in rows if r['method'] == m and r[key] != '' and (r['rho'] >= 1) == strong], float)
summ = {}
for strong in (False, True):
    for m in ('G0', 'G1', 'G2', 'G3', 'S1', 'S2', 'S3', 'T2'):
        for key in ('eps2_I', 'eps2_chi'):
            v = val(m, key, strong); summ[(strong, m, key)] = (np.nanmedian(v), len(v), int(np.sum(~np.isfinite(v))))
for k, v in summ.items(): print(('strong' if k[0] else 'weak  '), k[1], k[2], 'median %.3g %%  n=%d nonfinite=%d' % v)
# paired: for each case and k, does GMRES after k steps beat the series of order k?
for k in (1, 2, 3):
    g = {r['case']: r['eps2_I'] for r in rows if r['method'] == 'G%d' % k}
    s = {r['case']: r['eps2_I'] for r in rows if r['method'] == 'S%d' % k}
    both = [c for c in cases if g[c] != '' and s[c] != '' and np.isfinite(g[c])]
    print('k=%d: GMRES better than series in %d of %d cases' % (k, sum(g[c] < s[c] or not np.isfinite(s[c]) for c in both), len(both)))

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'],
    'mathtext.fontset': 'stixsans',
    'font.size': 8.0,
    'axes.titlesize': 8.5,
    'axes.labelsize': 8.5,
    'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5,
    'legend.fontsize': 7.2,
    'axes.linewidth': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})
fig, ax = plt.subplots(1, 2, figsize=(7.1, 2.95), sharey=True)
for i, (a, strong, title) in enumerate(((ax[0], False, r'(a) Weak scatterers ($\rho<1$)'), (ax[1], True, r'(b) Strong scatterers ($\rho\geq1$)'))):
    for m, col, mk, dx in (('G', '#0F4D92', 'o', -0.12), ('S', '#B64342', 's', 0.12)):
        ks = (1, 2, 3)
        for k in ks:
            v = val('%s%d' % (m, k), 'eps2_I', strong); v = np.where(np.isfinite(v), v, 1e6)
            a.scatter(np.full(len(v), k + dx) + np.random.default_rng(k).uniform(-0.05, 0.05, len(v)), v, s=7, c=col, alpha=0.35, lw=0, marker=mk)
        med = [np.nanmedian(val('%s%d' % (m, k), 'eps2_I', strong)) for k in ks]
        a.plot(np.array(ks) + dx, med, mk + '-', c=col, ms=6, mec='k', mew=0.6,
               label='GMRES, $k$ steps' if m == 'G' else 'Series, order $k$')
    a.set_yscale('log'); a.axhline(10, c='0.5', ls=':', lw=0.8); a.set_xticks([1, 2, 3])
    a.set_title(title, loc='left', fontsize=8.5, fontweight='bold')
    a.set_xlabel('Matrix--vector products $k$')
ax[0].set_ylabel(r'$\varepsilon_2$ against dense LU (%)'); ax[0].legend(fontsize=7.2, frameon=False, loc='upper right')
fig.tight_layout()
for ext in ('pdf', 'png'): fig.savefig('figures/equal_cost.' + ext, dpi=200)
