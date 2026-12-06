"""Compare EDAC iterative solvers (recursion, Jacobi, Gauss-Seidel) against MsSpec tree-GMRES
on hemispherical Ag(001) clusters (54, 103, 183, 260 atoms; Ag 3d, 50 eV, lmax 8, Debye model).

At 54 and 103 atoms, every EDAC solver is measured against EDAC's own exact inversion on the same input,
and MsSpec GMRES (tol 1e-2) is measured against MsSpec dense LU. Across 54-260 atoms, consecutive
iteration differences for EDAC recursion and max|I| divergence diagnostics for Jacobi/Gauss-Seidel are
recorded in analysis/out/edac_size_diag.csv.

Writes analysis/out/edac_compare.csv, analysis/out/edac_size_diag.csv, and figures/edac_compare.{pdf,png}.
"""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
EDIR = ROOT / 'runs' / 'edac'
OUT = ROOT / 'analysis' / 'out'


def eps2(a, b):
    if not np.all(np.isfinite(a)):
        return float('inf')
    return float(np.linalg.norm(a - b) / np.linalg.norm(b) * 100.0)


def main():
    refs = {}
    for d in (15, 18):
        ex = EDIR / ('Ag_d%d_exact.npz' % d)
        if ex.exists():
            refs[d] = np.load(ex)['cross_section']

    rows = []
    for jsn in sorted(EDIR.glob('Ag_d*.npz.json')):
        meta = json.loads(jsn.read_text())
        d = int(round(meta['diameter']))
        npz = Path(str(jsn)[:-5])
        cs = np.load(npz)['cross_section']
        max_I = float(np.max(np.abs(cs))) if np.all(np.isfinite(cs)) else float('inf')
        if d in refs:
            e = eps2(cs, refs[d])
            rlabel = 'EDAC exact'
        else:
            e = float('nan')
            rlabel = ''
        rows.append(dict(
            code='EDAC',
            diameter=d,
            natoms=int(meta['natoms']),
            method=meta['method'],
            n_iter=int(meta['n_iter']),
            eps2_pct='' if np.isnan(e) else ('inf' if np.isinf(e) else f'{e:.6g}'),
            max_abs_I='inf' if np.isinf(max_I) else f'{max_I:.6g}',
            wall_s=meta['wall_s'],
            rss_mib=round(float(meta['rss_mib']), 2),
            reference=rlabel,
        ))

    b1_sum = list(csv.DictReader(open(OUT / 'b1_summary.csv')))
    d_map = {54: 15, 103: 18, 183: 22, 260: 25}
    for r in b1_sum:
        n_at = int(r['natoms'])
        if n_at in d_map and int(r['threads']) == 8 and r['method'] in ('gmres', 'nopre', 'lu'):
            rows.append(dict(
                code='MsSpec',
                diameter=d_map[n_at],
                natoms=n_at,
                method=r['method'],
                n_iter=r['gmres_steps_max'] if r['gmres_steps_max'] else '',
                eps2_pct=f"{float(r['eps2_pct']):.6g}" if r['eps2_pct'] else '',
                max_abs_I='',
                wall_s=r['wall_med_s'],
                rss_mib=round(float(r['rss_med_gib']) * 1024.0, 2),
                reference='MsSpec dense LU' if r['reference'] else '',
            ))

    rows.sort(key=lambda x: (x['code'], x['natoms'], x['method'], int(x['n_iter']) if x['n_iter'] != '' else 0))
    out_csv = OUT / 'edac_compare.csv'
    with open(out_csv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print('wrote', out_csv)

    # Size diagnostic table: consecutive recursion changes & divergence max|I|
    diag = []
    for d, n_at in ((15, 54), (18, 103), (22, 183), (25, 260)):
        rec_pairs = ((40, 80), (80, 120), (120, 160))
        for n1, n2 in rec_pairs:
            p1 = EDIR / ('Ag_d%d_recursion_n%d.npz' % (d, n1))
            p2 = EDIR / ('Ag_d%d_recursion_n%d.npz' % (d, n2))
            if p1.exists() and p2.exists():
                diff = eps2(np.load(p1)['cross_section'], np.load(p2)['cross_section'])
                diag.append(dict(diameter=d, natoms=n_at, method='recursion', metric='eps2_n%d_vs_n%d_pct' % (n1, n2), value=f'{diff:.6g}'))
        for m in ('Gauss', 'Jacobi'):
            for n in (10, 20, 40, 80, 120):
                p = EDIR / ('Ag_d%d_%s_n%d.npz' % (d, m, n))
                if p.exists():
                    cs = np.load(p)['cross_section']
                    mx = float(np.max(np.abs(cs))) if np.all(np.isfinite(cs)) else float('inf')
                    diag.append(dict(diameter=d, natoms=n_at, method=m, metric='max_abs_I_n%d' % n, value=f'{mx:.6g}'))
    diag_csv = OUT / 'edac_size_diag.csv'
    with open(diag_csv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['diameter', 'natoms', 'method', 'metric', 'value'])
        w.writeheader()
        w.writerows(diag)
    print('wrote', diag_csv)

    # Plotting: 54 atoms (a) and 103 atoms (b), both against exact inversion in each program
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

    def get_curve(d, method):
        pts = [
            (int(r['n_iter']), float(r['eps2_pct']))
            for r in rows
            if r['code'] == 'EDAC' and r['diameter'] == d and r['method'] == method
            and r['eps2_pct'] not in ('', 'inf', 'nan')
        ]
        return sorted(pts)

    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.0), sharey=True)
    for ax, d, n_at, ttl in (
        (axes[0], 15, 54, '(a) Ag(001), 54 atoms, 50 eV'),
        (axes[1], 18, 103, '(b) Ag(001), 103 atoms, 50 eV'),
    ):
        for m, col, mk, lbl in (
            ('Jacobi', '#D55E00', '^:', 'EDAC Jacobi'),
            ('recursion', '#009E73', 'o-', 'EDAC recursion'),
            ('Gauss', '#6A3D9A', 's--', 'EDAC Gauss--Seidel'),
        ):
            pts = get_curve(d, m)
            if not pts:
                continue
            xs = [p[0] for p in pts]
            ys = [max(p[1], 1e-3) for p in pts]
            ax.loglog(xs, ys, mk, c=col, lw=1.4, ms=4.2, label=lbl)

        gm = next(r for r in rows if r['code'] == 'MsSpec' and r['natoms'] == n_at and r['method'] == 'gmres')
        ax.plot(int(gm['n_iter']), float(gm['eps2_pct']), '*', c='#0F4D92', ms=10.5, mec='k', mew=0.6,
                zorder=5, label=r'MsSpec GMRES (tol $10^{-2}$)')
        ax.axhline(3.0, c='0.55', ls=':', lw=0.8)
        ax.set_ylim(1e-3, 1e4)
        ax.set_xlim(0.8, 115)
        ax.set_xlabel('Iterations / matrix--vector products')
        ax.set_title(ttl, loc='left', fontsize=8.5, fontweight='bold')

    axes[0].set_ylabel(r'$\varepsilon_2$ against exact inversion (%)')
    axes[0].legend(fontsize=7.0, frameon=False, loc='lower left')
    axes[1].legend(fontsize=7.0, frameon=False, loc='lower left')

    fig.tight_layout()
    for ext in ('pdf', 'png'):
        fig.savefig(ROOT / 'figures' / ('edac_compare.' + ext), dpi=200)
    print('wrote figures/edac_compare.{pdf,png}')


if __name__ == '__main__':
    main()
