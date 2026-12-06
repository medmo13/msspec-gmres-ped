"""B1: cluster-size and thread scaling of GMRES (with and without the tree) and dense LU on Ag(001) clusters
(Ag 3d5/2, 50 eV, lmax 8). Reads runs/b1/b1_runs.csv and the result files, and runs/b1_ref (converged GMRES
references at tol 1e-4 / 1e-6 for the clusters that dense LU cannot hold). Medians over the timed repetitions
(tags r0, r1, r2; warm-up rows excluded).
Writes figures/b1_scaling.{pdf,png} and analysis/out/b1_summary.csv."""
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker

ROOT = Path(__file__).resolve().parents[1]
RUNS, REF = ROOT / 'runs/b1', ROOT / 'runs/b1_ref'
rows = [r for r in csv.DictReader(open(RUNS / 'b1_runs.csv')) if r['tag'] != 'warmup' and r['rc'] == '0']
grp = defaultdict(list)
for r in rows:
    grp[(int(r['natoms']), r['method'], int(r['threads']))].append(r)

med = {
    k: dict(
        wall=float(np.median([float(r['wall_s']) for r in v])),
        rss=float(np.median([float(r['rss_mib']) for r in v])) / 1024.0,
        n=len(v),
        steps=max(int(r['gmres_steps_max']) for r in v) if v[0]['gmres_steps_max'] else '',
        d=int(v[0]['diameter']),
    )
    for k, v in grp.items()
}


def eps2(x, r):
    return float(np.linalg.norm(x - r) / np.linalg.norm(r) * 100.0)


acc = {}
ref_vs_lu = {}
for (n, m, t), v in med.items():
    if m not in ('gmres', 'nopre') or t != 8:
        continue
    x = np.load(RUNS / ('Ag_d%d_%s_t8_r0.npz' % (v['d'], m)))['cross_section']
    lu = RUNS / ('Ag_d%d_lu_t8_r0.npz' % v['d'])
    ref6 = REF / ('Ag_d%d_tol1e-6.npz' % v['d'])
    if lu.exists():
        I_lu = np.load(lu)['cross_section']
        acc[(n, m)] = ('dense LU', eps2(x, I_lu))
        if ref6.exists() and m == 'gmres':
            ref_vs_lu[n] = eps2(np.load(ref6)['cross_section'], I_lu)
    elif ref6.exists():
        acc[(n, m)] = ('GMRES tol 1e-6', eps2(x, np.load(ref6)['cross_section']))

out = []
for (n, m, t), v in sorted(med.items()):
    a = acc.get((n, m), ('', ''))
    out.append(dict(
        natoms=n,
        method=m,
        threads=t,
        reps=v['n'],
        wall_med_s=round(v['wall'], 2),
        rss_med_gib=round(v['rss'], 3),
        gmres_steps_max=v['steps'],
        eps2_pct=a[1],
        reference=a[0],
        tol6_vs_lu_pct=ref_vs_lu.get(n, '') if (m == 'gmres' and t == 8) else '',
    ))

out_csv = ROOT / 'analysis/out/b1_summary.csv'
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)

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

C = {'gmres': '#0F4D92', 'nopre': '#6A3D9A', 'lu': '#B64342'}
L = {'gmres': 'GMRES, spanning tree', 'nopre': r'GMRES, $\mathbf{M}=\mathbf{I}$', 'lu': 'Dense LU'}

fig, ax = plt.subplots(2, 2, figsize=(7.1, 5.15))
ax = ax.ravel()

for m in ('gmres', 'nopre', 'lu'):
    s = sorted((n, v) for (n, mm, t), v in med.items() if mm == m and t == 8)
    if not s:
        continue
    ax[0].loglog([p[0] for p in s], [p[1]['wall'] for p in s], 'o-' if m != 'nopre' else 's--', lw=1.4, ms=4.2, c=C[m], label=L[m])
    if m == 'nopre':
        ax[1].loglog([p[0] for p in s], [p[1]['rss'] for p in s], 's--', lw=1.2, ms=3.5, c=C[m], label=L[m])
    else:
        ax[1].loglog([p[0] for p in s], [p[1]['rss'] for p in s], 'o-', lw=1.5, ms=4.6, c=C[m], label=L[m])

memtot = int(open('/proc/meminfo').readline().split()[1]) / 2**20
nn = np.geomspace(50, 1150, 60)
ax[1].loglog(nn, 16 * (nn * 81) ** 2 / 2**30, ':', lw=1.3, c=C['lu'], label=r'Dense storage ($16N^2$)')
ax[1].axhline(memtot, c='0.25', ls='--', lw=0.9, label='Workstation RAM (%.0f GiB)' % memtot)
ax[1].set_ylim(0.14, 480)

for (n, m), mk in (((260, 'gmres'), 'o-'), ((701, 'gmres'), 's-'), ((260, 'lu'), '^-')):
    s = sorted((t, v['wall']) for (nn_, mm, t), v in med.items() if nn_ == n and mm == m)
    if len(s) < 2 or s[0][0] != 1:
        continue
    ax[2].plot([p[0] for p in s], [s[0][1] / p[1] for p in s], mk, lw=1.4, ms=4.2, c=C[m],
               label='%s (%d atoms)' % ('GMRES' if m == 'gmres' else 'Dense LU', n))
ax[2].plot([1, 14], [1, 14], 'k:', lw=0.9, label='Ideal')
ax[2].axvline(6, c='0.45', lw=0.8, ls='--')
ax[2].text(6.3, 7.5, '6 performance\ncores', fontsize=7.0, color='0.35', va='center')
ax[2].set_xticks([1, 2, 4, 8, 14])

for m, mk in (('gmres', 'o'), ('nopre', 's')):
    s = sorted((n, v[1], v[0]) for (n, mm), v in acc.items() if mm == m)
    if s:
        ax[3].semilogy([p[0] for p in s], [p[1] for p in s], mk + ('-' if m == 'gmres' else '--'), lw=1.4, ms=4.2, c=C[m],
                       label=L[m] + r', tol $10^{-2}$')
ax[3].set_xscale('log')
ax[3].set_ylim(0.7, 5.5)
ax[3].set_yticks([1, 2, 3, 5])
ax[3].get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
ax[3].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

ax[0].set_ylabel('Wall time (s)')
ax[1].set_ylabel('Peak RSS (GiB)')
ax[2].set_ylabel('Speed-up over 1 thread')
ax[3].set_ylabel(r'$\varepsilon_2$ against reference (%)')
for a in (ax[0], ax[1], ax[3]):
    a.set_xlabel(r'Cluster size $N_{\mathrm{at}}$')
ax[2].set_xlabel('Threads')

ax[0].legend(fontsize=7.0, frameon=False, loc='upper left')
ax[1].legend(fontsize=6.7, frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left')
ax[2].legend(fontsize=6.8, frameon=False, loc='upper left')
ax[3].legend(fontsize=7.0, frameon=False, loc='lower left')

for k, a in enumerate(ax):
    a.text(-0.18, 1.04, '(%s)' % 'abcd'[k], transform=a.transAxes, fontweight='bold', fontsize=9.5)

fig.tight_layout()
for ext in ('pdf', 'png'):
    fig.savefig(ROOT / 'figures' / ('b1_scaling.' + ext), dpi=200)
for r in out:
    print(r)
print('timed rows', len(rows), '; groups', len(med))
