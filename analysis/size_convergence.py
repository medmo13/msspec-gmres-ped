"""Physics application (plan step P3a): how the Ag 3d5/2 polar scan of Ag(001) at 50 eV converges with cluster size.
Uses the B1 GMRES runs (tolerance 1e-2, 8 threads, first timed repetition r0) for the 8 hemispherical clusters of 54 to
1053 atoms; the same physical model at every size (lmax 8, Debye model, emitter in the third plane).
Measure: eps_2 of the anisotropy chi = (I - I0)/I0 (polar angles |theta| <= 70 deg, the usual measured range, and I0 above 1 % of its maximum) against the
largest cluster, and between successive sizes; also the GMRES error of each size against its own reference
(dense LU up to 372 atoms, GMRES at tolerance 1e-6 above) from analysis/out/b1_summary.csv, to show that the change
with size is far larger than the solver error.
Writes analysis/out/size_convergence.csv and figures/size_convergence.{pdf,png}."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / 'runs/b1'
D = [15, 18, 22, 25, 28, 30, 35, 40]
S = {}
for d in D:
    f = R / ('Ag_d%d_gmres_t8_r0.npz' % d)
    if f.exists():
        z = np.load(f)
        I, I0 = z['cross_section'], z['direct_signal']
        chi = np.full_like(I, np.nan)
        ok = (I0 > 0.01 * I0.max()) & (np.abs(z['theta']) <= 70)
        chi[ok] = (I[ok] - I0[ok]) / I0[ok]
        S[d] = dict(n=int(z['natoms']), theta=z['theta'], chi=chi, I=I)
print('sizes with data:', [(d, S[d]['n']) for d in S])


def e2(a, r):
    ok = np.isfinite(a) & np.isfinite(r)
    return float(np.linalg.norm(a[ok] - r[ok]) / np.linalg.norm(r[ok]) * 100)


big = max(S)
solver = {}
p = ROOT / 'analysis/out/b1_summary.csv'
if p.exists():
    for r in csv.DictReader(open(p)):
        if r['method'] == 'gmres' and r['threads'] == '8' and r['eps2_pct']:
            solver[int(r['natoms'])] = float(r['eps2_pct'])

rows, prev = [], None
for d in sorted(S):
    rows.append(dict(
        diameter=d,
        natoms=S[d]['n'],
        eps2_chi_vs_largest=e2(S[d]['chi'], S[big]['chi']) if d != big else 0.0,
        eps2_chi_vs_previous=e2(S[d]['chi'], S[prev]['chi']) if prev else '',
        gmres_eps2_I_vs_reference=solver.get(S[d]['n'], ''),
        largest_natoms=S[big]['n'],
    ))
    prev = d

out_csv = ROOT / 'analysis/out/size_convergence.csv'
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)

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

fig, ax = plt.subplots(1, 2, figsize=(7.1, 2.95))
cm = plt.get_cmap('viridis')
show_sizes = [54, 183, 372, 701, 1053]
for i, d in enumerate(sorted(S)):
    n_at = S[d]['n']
    lbl = '%d atoms' % n_at if n_at in show_sizes else None
    ax[0].plot(S[d]['theta'], S[d]['chi'], c=cm(i / max(1, len(S) - 1)),
               lw=1.3 if n_at in (372, 1053) else 0.85,
               alpha=1.0 if n_at in show_sizes else 0.45,
               label=lbl)
ax[0].set_xlabel(r'Polar angle $\theta$ (deg)')
ax[0].set_ylabel(r'Anisotropy $\chi$')
ax[0].set_ylim(-1.15, 2.95)
ax[0].legend(fontsize=6.8, frameon=False, ncol=3, loc='upper center')

n = [r['natoms'] for r in rows if r['natoms'] != S[big]['n']]
ax[1].loglog(n, [r['eps2_chi_vs_largest'] for r in rows if r['natoms'] != S[big]['n']], 'o-',
             lw=1.5, ms=4.5, c='#0F4D92', label='Anisotropy shift vs. %d atoms' % S[big]['n'])
sv = [(r['natoms'], r['gmres_eps2_I_vs_reference']) for r in rows if r['gmres_eps2_I_vs_reference'] != '']
if sv:
    ax[1].loglog(*zip(*sv), 's--', lw=1.4, ms=4.2, c='#B64342', label=r'GMRES error vs. reference (tol $10^{-2}$)')
ax[1].axvline(372, c='0.4', lw=0.9, ls=':')
ax[1].text(390, 4.3, 'Dense-LU limit\nof workstation', fontsize=7.0, color='0.35', va='center')
ax[1].set_ylim(0.8, 70)
ax[1].set_xlabel(r'Cluster size $N_{\mathrm{at}}$')
ax[1].set_ylabel(r'$\varepsilon_2$ (%)')
ax[1].legend(fontsize=7.0, frameon=False, loc='lower left')

for k, a in enumerate(ax):
    a.text(-0.16, 1.04, '(%s)' % 'ab'[k], transform=a.transAxes, fontweight='bold', fontsize=9.5)

fig.tight_layout()
for ext in ('pdf', 'png'):
    fig.savefig(ROOT / 'figures' / ('size_convergence.' + ext), dpi=200)
