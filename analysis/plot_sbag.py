"""B4: Sb 4d azimuthal scan of Sb/Ag(111) at 45 eV against the experiment of Cruguel et al. (1997)
(digitized, C3v-symmetrized, normalized to [0,1]; data/inputs/sbag111_sb4d_azimuthal_cruguel1997.txt).
Site models: c surface substitution, b second-layer substitution, a fcc adatom; polar angle inside the crystal 28-40 deg;
solvers dense LU and GMRES (tol 1e-2), with the Debye model (300 K, Debye temperature 225 K).
Each scan is normalized to [0,1] (as in the masterclass) and compared with the experiment by
R = sum (I_exp - I_calc)^2 / sum I_exp^2.
Reads runs/sbag_dw/, writes analysis/out/sbag.csv and figures/sbag.{png,pdf}."""
import csv
import glob
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / 'data' / 'inputs' / 'sbag111_sb4d_azimuthal_cruguel1997.txt'
xe, ye = np.loadtxt(EXP).T


def norm(y):
    y = y - y.min()
    return y / y.max()


NAMES = {
    'c': 'surface substitution',
    'b': 'second-layer substitution',
    'a': 'fcc adatom',
}

res = {}
for f in sorted(glob.glob(str(ROOT / 'runs' / 'sbag_dw' / 'SbAg_*_t*.npz'))):
    s, m, t = re.search(r'SbAg_(\w)_(\w+)_t(\d+)\.npz', f).groups()
    z = np.load(f)
    assert np.allclose(z['phi'], xe)
    log = Path(f[:-4] + '.log').read_text()
    it = [int(x) for x in re.findall(r'TREE_GMRES iterations,rhs=\s+(\d+)', log)]
    res[(s, m, int(t))] = dict(cs=z['cross_section'], n=int(z['natoms']), it=it)

rows = []
for (s, m, t), d in sorted(res.items()):
    y = norm(d['cs'])
    R = float(np.sum((ye - y) ** 2) / np.sum(ye ** 2))
    e2 = ''
    if m == 'gmres':
        l = res[(s, 'lu', t)]['cs']
        e2 = float(np.linalg.norm(d['cs'] - l) / np.linalg.norm(l) * 100)
    d['R'] = R
    rows.append({
        'site': s,
        'model': NAMES[s],
        'method': m,
        'theta_int': t,
        'natoms': d['n'],
        'R': R,
        'eps2_vs_lu_pct': e2,
        'steps_max': max(d['it']) if d['it'] else '',
    })

out_csv = ROOT / 'analysis' / 'out' / 'sbag.csv'
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

ts = sorted({t for (_, _, t) in res})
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

fig, ax = plt.subplots(1, 2, figsize=(7.1, 2.9))
COLORS = {'c': '#0F4D92', 'b': '#D55E00', 'a': '#009E73'}
LABELS = {'c': 'Surface substitution', 'b': 'Second-layer substitution', 'a': 'fcc hollow adatom'}
for s in ('c', 'b', 'a'):
    c = COLORS[s]
    for m, ls in (('lu', '-'), ('gmres', '--')):
        lbl = '%s (%s)' % (LABELS[s], 'LU' if m == 'lu' else 'GMRES')
        ax[0].plot(ts, [res[(s, m, t)]['R'] for t in ts], ls, c=c,
                   lw=1.5 if m == 'lu' else 1.2,
                   marker='o' if m == 'lu' else 'x', ms=4.2, label=lbl)
    best = min(ts, key=lambda t: res[(s, 'lu', t)]['R'])
    rl, rg = res[(s, 'lu', best)]['R'], res[(s, 'gmres', best)]['R']
    print('%-26s best theta %d: R LU %.4f GMRES %.4f |dR| %.4f' % (NAMES[s], best, rl, rg, abs(rl - rg)))

ax[0].set_xlabel(r'Internal polar angle $\theta$ (deg)')
ax[0].set_ylabel(r'Reliability factor $R$')
ax[0].set_ylim(0, 1.92)
ax[0].legend(fontsize=6.5, frameon=False, ncol=1, loc='upper left')
ax[0].text(-0.16, 1.04, '(a)', transform=ax[0].transAxes, fontweight='bold', fontsize=9.0)

s = 'c'
best = min(ts, key=lambda t: res[(s, 'lu', t)]['R'])
ax[1].plot(xe, ye, 'ko', ms=2.6, label='Experiment (Cruguel et al.)')
ax[1].plot(xe, norm(res[(s, 'lu', best)]['cs']), '-', c='#B64342', lw=1.8, label='Dense LU')
ax[1].plot(xe, norm(res[(s, 'gmres', best)]['cs']), '--', c='#0F4D92', lw=1.4, label=r'GMRES, tol $10^{-2}$')
ax[1].set_xlabel(r'Azimuth $\phi$ (deg)')
ax[1].set_ylabel('Normalized intensity')
ax[1].set_ylim(-0.04, 1.32)
ax[1].legend(fontsize=7.0, frameon=False, loc='upper right')
ax[1].set_title('%s (%d atoms, $\\theta = %d^\\circ$)' % (LABELS[s], res[(s, 'lu', best)]['n'], best), fontsize=8.5)
ax[1].text(-0.16, 1.04, '(b)', transform=ax[1].transAxes, fontweight='bold', fontsize=9.0)

e2 = [r['eps2_vs_lu_pct'] for r in rows if r['method'] == 'gmres']
dR = [abs(res[(s, 'gmres', t)]['R'] - res[(s, 'lu', t)]['R']) for s in 'cba' for t in ts]
print('GMRES vs LU over %d scans: eps2 max %.3f %%, |dR| max %.4f' % (len(e2), max(e2), max(dR)))
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(ROOT / 'figures' / ('sbag.' + ext), dpi=200)
print('wrote figures/sbag.{png,pdf}, analysis/out/sbag.csv')
