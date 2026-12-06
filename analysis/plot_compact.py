"""Compact article versions of Fig. 2 (scans), Fig. 4 (large clusters), Fig. 7 (energy scans) and the merged Fig. 5.

Same data and measures as plot_theta_scans.py, plot_big.py, plot_e17_scan.py, plot_condensed.py and plot_e3.py; only the layout is
shorter and sized for the full text width (7.1 in). The full versions stay as SI figures.
Usage: python analysis/plot_compact.py scans|big|energy|main5
"""
import csv, json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
from extra_metrics import measures  # noqa: E402
from cluster_ase import draw  # noqa: E402
import plot_p100_results as P  # noqa: E402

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
REF = '#B64342'


def scan_rows(fig, rows, stem, note, ncol):
    n = len(rows)
    outer = fig.add_gridspec(n, 1, hspace=0.85, top=0.97, bottom=0.2)
    handles = None
    for i, r in enumerate(rows):
        inner = outer[i].subgridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.3)
        right = inner[1].subgridspec(2, 1, height_ratios=[0.8, 1.6], hspace=0.12)
        draw([fig.add_subplot(right[0].subgridspec(1, 3, wspace=0.02)[0, j]) for j in range(3)], r['case'], r['tag'])
        a1, a2 = fig.add_subplot(inner[0]), fig.add_subplot(right[1])
        a1.plot(r['theta'], r['ref'], color=REF, lw=1.8, label='dense LU (reference)')
        eps, om = [], []
        for lab, col, ls, cs in r['methods']:
            a1.plot(r['theta'], cs, color=col, lw=1.0, ls=ls, label=lab)
            e, _, _, p = measures(r['theta'], r['ref'], cs)
            eps.append(e); om.append(max(1 - p, 1e-16))
        a1.set_xlabel('Theta (degrees)'); a1.set_ylabel('Intensity (arb. units)'); a1.set_yscale('log')
        a1.set_ylim(bottom=r['ref'].max() * 1e-5); a1.set_title(r['title'], loc='left', fontsize=7)
        if handles is None:
            handles = a1.get_legend_handles_labels()
        k = len(r['methods'])
        a2.bar(np.arange(k), eps, color=[m[1] for m in r['methods']], width=0.75)
        a2.set_yscale('log'); a2.set_ylabel(r'$\varepsilon_2$ (%)'); a2.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a2.set_xticks(np.arange(k)); a2.set_xticklabels(['G', 'S1', 'S2', 'S3'], fontsize=6.5)
        a2r = a2.twinx(); a2r.spines['right'].set_visible(True)
        a2r.plot(np.arange(k), om, 'D', color='k', ms=2.5); a2r.set_yscale('log'); a2r.set_ylabel(r'$1-r$ (diamonds)')
        a2r.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.legend(*handles, frameon=False, fontsize=6.3, ncol=ncol, loc='lower center', bbox_to_anchor=(0.5, 0.045))
    fig.text(0.5, 0.0, note, ha='center', fontsize=6.3)
    fig.savefig(ROOT / 'figures' / (stem + '.png'), dpi=300, bbox_inches='tight')
    fig.savefig(ROOT / 'figures' / (stem + '.pdf'), bbox_inches='tight')
    print('wrote', stem)


def scans():
    run = ROOT / 'runs' / 'p100'
    C = {'gmres': ('GMRES, tol $10^{-2}$', '#0F4D92', '--'), 'series1': ('Series 1', '#42949E', ':'),
         'series2': ('Series 2', '#8BCF8B', ':'), 'series3': ('Series 3', '#9A4D8E', ':')}
    rows = []
    for case in ['L22', 'L14', 'H01']:
        ld = lambda m: (np.load(run / case / (m + '_0') / 'result.npz'), json.loads((run / case / (m + '_0') / 'row.json').read_text()))
        ref, row = ld('lu')
        mat = row['run_tag'].split('_ke_')[1].split('_o_')[0].split('_', 1)[1].replace('_', ' ')
        rows.append(dict(case=case, tag=None, theta=ref['theta'], ref=ref['cross_section'],
                         title=r'%s, %s atoms, %s eV, $\rho$ = %.2f' % (mat, row['natoms'], row['ke'], float(row['rho'])),
                         methods=[(C[m][0], C[m][1], C[m][2], ld(m)[0]['cross_section']) for m in C]))
    scan_rows(plt.figure(figsize=(7.1, 4.7)), rows, 'theta_scans_compact',
              'G: GMRES, tolerance $10^{-2}$.  S1 to S3: series of order 1 to 3.  Bars: $\\varepsilon_2$; diamonds: $1-r$ (Pearson).', 5)


def big():
    M = [('GMRES, tol $10^{-3}$', 'big', 'gmres_0', '#0F4D92'), ('Series, order 1', 'big', 'series1_0', '#42949E'),
         ('Series, order 2', 'big', 'series2_0', '#8BCF8B'), ('Series, order 3', 'big', 'series3_0', '#9A4D8E')]
    ld = lambda s, c, m: (np.load(ROOT / 'runs' / s / c / m / 'result.npz'), json.loads((ROOT / 'runs' / s / c / m / 'row.json').read_text()))
    rows = []
    for c in ['B01', 'B05', 'B06']:
        ref, _ = ld('big_lu', c, 'lu_0'); _, row = ld('big_ref', c, 'gmres_0')
        mat = row['run_tag'].split('_ke_')[1].split('_o_')[0].split('_', 1)[1].replace('_', ' ')
        rows.append(dict(case=c, tag=row['run_tag'], theta=ref['theta'], ref=ref['cross_section'],
                         title='%s, %s atoms, $\\rho$ = %.2f, %s eV' % (mat, row['natoms'], float(row['rho']), row['ke']),
                         methods=[(l, col, '--', ld(s, c, m)[0]['cross_section']) for l, s, m, col in M]))
    scan_rows(plt.figure(figsize=(7.1, 4.7)), rows, 'big_clusters_compact',
              'G: GMRES, tolerance $10^{-3}$.  S1 to S3: series of order 1 to 3.  Reference: dense LU.  Bars: $\\varepsilon_2$; diamonds: $1-r$ (Pearson).', 5)


def energy():
    B = ROOT / 'runs' / 'e17_scan'
    CASES = [('H42', 'Ru hcp (0001), 26 atoms', B, '#0F4D92'), ('H17', 'PbB rocksalt (011), 48 atoms', B, '#42949E'),
             ('H28', 'TiO$_2$ rutile, 85 atoms', B, '#8BCF8B'), ('H48', 'Hf hcp, 106 atoms', B, '#9A4D8E'),
             ('B01', 'LiF rocksalt (m201), 277 atoms', ROOT / 'runs' / 'e17_big', '#B64342')]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.7))
    for c, ttl, B_, col in CASES:
        ld = lambda m: np.load(B_ / c / (m + '_0') / 'result.npz') if (B_ / c / (m + '_0') / 'result.npz').exists() else None
        lu, g, s = ld('lu'), ld('gmres'), ld('series3')
        gdir = B_ / c / 'gmres_0'
        if g is None:
            gdir = ROOT / 'runs' / 'e17_scan_cap67' / c / 'gmres_0'; g = np.load(gdir / 'result.npz')
        E = (lu if lu is not None else g)['energy']
        if lu is not None:
            for arr, ls, lw, lab in ((g, '-', 1.3, ttl), (s, ':', 0.9, None)):
                if arr is not None:
                    err = 100 * np.abs(arr['cross_section'] - lu['cross_section']) / np.abs(lu['cross_section'])
                    a.plot(E, err, ls, color=col, lw=lw, label=lab)
        it = np.array([int(x) for x in json.load(open(gdir / 'row.json'))['iters_list'].split()]).reshape(len(E), -1)
        b.plot(E, it.max(axis=1), 'o-', ms=2.2, lw=1.0, color=col)
    a.set_yscale('log'); a.set_xlabel('Kinetic energy (eV)'); a.set_ylabel(r'error against dense LU at $\theta=0^\circ$ (%)')
    a.set_title('(a) Error at each energy', loc='left', fontsize=7.5, fontweight='bold')
    h, l = a.get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=6.3, ncol=5, loc='lower center', bbox_to_anchor=(0.5, 0.0), title='solid: GMRES, tolerance $10^{-2}$; dotted: series 3', title_fontsize=6.3)
    b.set_xlabel('Kinetic energy (eV)'); b.set_ylabel('GMRES steps (largest of 10 right-hand sides)')
    b.set_title('(b) Steps at each energy', loc='left', fontsize=7.5, fontweight='bold')
    fig.tight_layout(rect=(0, 0.14, 1, 1))
    fig.savefig(ROOT / 'figures/e17_compact.png', dpi=300, bbox_inches='tight'); fig.savefig(ROOT / 'figures/e17_compact.pdf'); print('wrote e17_compact')


def main5():
    sets = [('$10^{-2}$', 'p100_eval.csv', 'gmres', '#0F4D92'), ('$10^{-3}$', 'p100_tol3_eval.csv', 'gmres', '#3775BA'),
            ('$10^{-6}$', 'p100_tol6_eval.csv', 'gmres', '#06294F'), ('1', 'p100_eval.csv', 'series1', '#42949E'),
            ('2', 'p100_eval.csv', 'series2', '#009E73'), ('3', 'p100_eval.csv', 'series3', '#6A3D9A')]
    rng = np.random.default_rng(1)
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.1, 2.75), gridspec_kw={'wspace': 0.42, 'left': 0.08, 'right': 0.965, 'top': 0.88, 'bottom': 0.25})
    for k, (lab, f, m, col) in enumerate(sets):
        v = np.array([max(100.0 * float(r['eps_2']), 1e-6) for r in P.load_all(f, m)])
        a.boxplot([v], positions=[k], widths=0.58, showfliers=False, patch_artist=True, boxprops={'facecolor': 'none', 'edgecolor': col, 'lw': 1.0},
                  medianprops={'color': col, 'lw': 1.5}, whiskerprops={'color': col, 'lw': 0.8}, capprops={'color': col, 'lw': 0.8})
        a.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=col, alpha=0.65, lw=0)
    a.axhline(100.0, color='0.45', ls=':', lw=0.8)
    a.text(-0.4, 160.0, 'error = signal', fontsize=6.5, color='0.35')
    a.set_yscale('log'); a.set_ylim(1e-6, 1e5); a.set_xticks(range(6)); a.set_xticklabels([s[0] for s in sets]); a.axvline(2.5, color='0.8', lw=0.6)
    a.text(1, -0.22, 'GMRES tolerance', transform=a.get_xaxis_transform(), ha='center', fontsize=7.5)
    a.text(4, -0.22, 'Series order', transform=a.get_xaxis_transform(), ha='center', fontsize=7.5)
    a.set_ylabel(r'$\varepsilon_2$ against dense LU (%)'); a.set_title('(a) Error per cluster', loc='left', fontsize=8.5, fontweight='bold')
    rows = list(csv.DictReader(open(ROOT / 'analysis/out/ablation_nopre.csv')))
    for tol, col in (('1e-2', '#0F4D92'), ('1e-6', '#B64342')):
        R = [r for r in rows if r['tol'] == tol and r['tree_ok'] == '1' and r['nopre_ok'] == '1']
        b.scatter([int(r['tree_steps']) for r in R], [int(r['nopre_steps']) for r in R], s=5, color=col, alpha=0.8, lw=0, label='Tolerance $10^{-%s}$' % tol[-1])
    b.plot([1, 130], [1, 130], 'k:', lw=0.8); b.set_xscale('log'); b.set_yscale('log'); b.legend(frameon=False, fontsize=7.0, loc='upper left')
    b.set_xlabel('Steps with spanning tree'); b.set_ylabel(r'Steps without tree ($\mathbf{M}=\mathbf{I}$)'); b.set_title('(b) Step counts', loc='left', fontsize=8.5, fontweight='bold')
    cur = list(csv.DictReader(open(ROOT / 'analysis/out/p100_e3_curves.csv')))
    mat = {r['mat_id']: float(r['rho']) for r in csv.DictReader(open(ROOT / 'platform/materials_v2.csv'))}
    for strong, col, lab in ((False, '#0F4D92', r'$\rho<1$'), (True, '#B64342', r'$\rho\geq1$')):
        pts = [(float(r['resid_max']), 100.0 * float(r['eps_2'])) for r in cur if r['step'] not in ('0', 'final') and (mat[r['case']] >= 1) == strong]
        p = np.array(pts); c.scatter(p[:, 0], p[:, 1], s=3, color=col, alpha=0.45, lw=0, label=lab)
    c.plot([1e-4, 3], [1e-2, 300], 'k:', lw=0.8); c.set_xscale('log'); c.set_yscale('log'); c.set_ylim(1e-4, 5e2)
    c.legend(frameon=False, fontsize=7.0, loc='upper left')
    c.set_xlabel('Relative preconditioned residual'); c.set_ylabel(r'$\varepsilon_2$ against dense LU (%)'); c.set_title('(c) Error vs. residual', loc='left', fontsize=8.5, fontweight='bold')
    fig.savefig(ROOT / 'figures/p100_main.png', dpi=300); fig.savefig(ROOT / 'figures/p100_main.pdf'); print('wrote p100_main')


def grid4(specs, stem, note, figsize=(7.1, 6.4)):
    """2 x 2 grid of four emitters. specs: list of dict(case, tag, theta, ref, title, methods=[(label, colour, ls, cs)]).
    Per cell: title and three cluster views on top (the full cell width), the scan below left, small error bars below right."""
    fig = plt.figure(figsize=figsize)
    outer = fig.add_gridspec(2, 2, hspace=0.22, wspace=0.44, top=0.98, bottom=0.115, left=0.08, right=0.94)
    handles = None
    for i, r in enumerate(specs):
        cell = outer[i // 2, i % 2].subgridspec(3, 2, height_ratios=[0.13, 1.12, 1.38], width_ratios=[2.15, 0.80], hspace=0.22, wspace=0.88)
        top = cell[1, :].subgridspec(1, 3, wspace=0.0)
        cax_ = [fig.add_subplot(top[0, j]) for j in range(3)]
        draw(cax_, r['case'], r['tag'])
        for q in cax_: q.set_title('')
        ta = fig.add_subplot(cell[0, :]); ta.axis('off')
        ta.text(0.0, 0.0, r['title'].replace('\n', ' '), fontsize=7.6, va='bottom', fontweight='bold', transform=ta.transAxes)
        a1, a2 = fig.add_subplot(cell[2, 0]), fig.add_subplot(cell[2, 1])
        a1.plot(r['theta'], r['ref'], color=REF, lw=1.8, label='dense LU (reference)')
        eps, om = [], []
        for lab, col, ls, cs in r['methods']:
            a1.plot(r['theta'], cs, color=col, lw=1.0, ls=ls, label=lab)
            e, _, _, pr = measures(r['theta'], r['ref'], cs); eps.append(e); om.append(max(1 - pr, 1e-16))
        a1.set_xlabel('Theta (degrees)', fontsize=7.5); a1.set_ylabel('Intensity (arb. units)', fontsize=7.5); a1.set_yscale('log'); a1.set_ylim(bottom=r['ref'].max() * 1e-5)
        a1.tick_params(labelsize=7.0)
        if handles is None:
            handles = a1.get_legend_handles_labels()
        k = len(r['methods'])
        a2.bar(np.arange(k), eps, color=[m[1] for m in r['methods']], width=0.75); a2.set_yscale('log'); a2.set_ylabel(r'$\varepsilon_2$ (%)', fontsize=7.0)
        a2.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a2.set_xticks(np.arange(k)); a2.set_xticklabels(['G', 'S1', 'S2', 'S3'], fontsize=6.8)
        a2.tick_params(labelsize=6.5)
        a2r = a2.twinx(); a2r.spines['right'].set_visible(True); a2r.plot(np.arange(k), om, 'D', color='k', ms=2.2); a2r.set_yscale('log')
        a2r.set_ylabel(r'$1-r$ (diamonds)', fontsize=7.0); a2r.tick_params(labelsize=6.5); a2r.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.legend(*handles, frameon=False, fontsize=7.2, ncol=5, loc='lower center', bbox_to_anchor=(0.5, 0.025))
    fig.text(0.5, 0.0, note, ha='center', fontsize=7.0)
    fig.savefig(ROOT / 'figures' / (stem + '.png'), dpi=300, bbox_inches='tight'); fig.savefig(ROOT / 'figures' / (stem + '.pdf'), bbox_inches='tight')
    print('wrote', stem)


def _ld(s, c, m):
    d = ROOT / 'runs' / s / c / m
    return np.load(d / 'result.npz'), json.loads((d / 'row.json').read_text())


def _mat(row):
    return row['run_tag'].split('_ke_')[1].split('_o_')[0].split('_', 1)[1].replace('_', ' ')


def scans4():
    """Fig. 2: four emitters (p100 test set), GMRES at tolerance 1e-2."""
    C = {'gmres': ('GMRES, tol $10^{-2}$', '#0F4D92', '--'), 'series1': ('Series 1', '#42949E', ':'),
         'series2': ('Series 2', '#8BCF8B', ':'), 'series3': ('Series 3', '#9A4D8E', ':')}
    specs = []
    for i, case in enumerate(['L22', 'L14', 'H01', 'H11']):
        ref, row = _ld('p100', case, 'lu_0')
        specs.append(dict(case=case, tag=None, theta=ref['theta'], ref=ref['cross_section'],
                          title='(%s) %s\n%s atoms,\n%s eV,\n$\\rho$ = %.2f' % ('abcd'[i], _mat(row), row['natoms'], row['ke'], float(row['rho'])),
                          methods=[(C[m][0], C[m][1], C[m][2], _ld('p100', case, m + '_0')[0]['cross_section']) for m in C]))
    grid4(specs, 'theta_scans_compact', 'G: GMRES, tolerance $10^{-2}$.  S1 to S3: series of order 1 to 3.  Bars: $\\varepsilon_2$; diamonds: $1-r$ (Pearson).')


def big4():
    """Fig. 4: three large clusters (tolerance 1e-3) and BaTiO3 of Figs. 2 and 3 (same tolerance, p100_tol3)."""
    M = [('GMRES, tol $10^{-3}$', 'big', 'gmres_0', '#0F4D92'), ('Series 1', 'big', 'series1_0', '#42949E'),
         ('Series 2', 'big', 'series2_0', '#8BCF8B'), ('Series 3', 'big', 'series3_0', '#9A4D8E')]
    specs = []
    for i, c in enumerate(['B01', 'B05', 'B06']):
        ref, _ = _ld('big_lu', c, 'lu_0'); _, row = _ld('big_ref', c, 'gmres_0')
        specs.append(dict(case=c, tag=row['run_tag'], theta=ref['theta'], ref=ref['cross_section'],
                          title='(%s) %s\n%s atoms,\n%s eV,\n$\\rho$ = %.2f' % ('abcd'[i], _mat(row), row['natoms'], row['ke'], float(row['rho'])),
                          methods=[(l, col, '--', _ld(s, c, m)[0]['cross_section']) for l, s, m, col in M]))
    ref, row = _ld('p100_tol3', 'H11', 'lu_0')
    meth = [(M[0][0], M[0][3], '--', _ld('p100_tol3', 'H11', 'gmres_0')[0]['cross_section'])]
    meth += [(M[j][0], M[j][3], '--', _ld('p100', 'H11', 'series%d_0' % j)[0]['cross_section']) for j in (1, 2, 3)]
    specs.append(dict(case='H11', tag=None, theta=ref['theta'], ref=ref['cross_section'],
                      title='(d) %s\n%s atoms,\n%s eV,\n$\\rho$ = %.2f' % (_mat(row), row['natoms'], row['ke'], float(row['rho'])), methods=meth))
    grid4(specs, 'big_clusters_compact', 'G: GMRES, tolerance $10^{-3}$.  S1 to S3: series of order 1 to 3.  Reference: dense LU.  Bars: $\\varepsilon_2$; diamonds: $1-r$ (Pearson).')


def _fmt_sci_tex(v):
    if v <= 0:
        return '0'
    if v >= 0.01:
        return '%.2f' % v
    exp = int(np.floor(np.log10(v)))
    mant = v / (10.0 ** exp)
    if round(mant, 1) >= 10.0:
        mant /= 10.0; exp += 1
    return r'$%.1f\times10^{%d}$' % (mant, exp)


def energy2():
    """SI Fig. S5: cross section at theta 0 against energy, two materials per row."""
    B = ROOT / 'runs' / 'e17_scan'
    CASES = [('H42', 'Ru hcp (0001), 26 atoms', B), ('H17', 'PbB rocksalt (011), 48 atoms', B), ('H28', 'TiO$_2$ rutile, 85 atoms', B),
             ('H48', 'Hf hcp, 106 atoms', B), ('B01', r'LiF rocksalt $(\bar{2}01)$, 277 atoms', ROOT / 'runs' / 'e17_big')]
    fig, axs = plt.subplots(3, 2, figsize=(7.1, 6.0), gridspec_kw={'hspace': 0.50, 'wspace': 0.30, 'left': 0.09, 'right': 0.99, 'top': 0.97, 'bottom': 0.09})
    axs = axs.ravel()
    for i, (c, ttl, B_) in enumerate(CASES):
        ld = lambda m: np.load(B_ / c / (m + '_0') / 'result.npz') if (B_ / c / (m + '_0') / 'result.npz').exists() else None
        lu, g, s = ld('lu'), ld('gmres'), ld('series3')
        if g is None:
            g = np.load(ROOT / 'runs' / 'e17_scan_cap67' / c / 'gmres_0' / 'result.npz')
        a = axs[i]; E = (lu if lu is not None else g)['energy']
        a.plot(E, lu['cross_section'], '-', lw=3.8, color='#E8A9A8', label='Dense LU')
        a.plot(E, g['cross_section'], 's', ms=3.5, mfc='none', mew=1.0, color='#0F4D92', label='GMRES, tol $10^{-2}$')
        a.plot(E, s['cross_section'], '^:', ms=2.5, lw=0.8, color='#009E73', label='Series, order 3')
        a.set_yscale('log'); a.set_ylabel('Cross section'); a.set_title('(%s) %s' % ('abcde'[i], ttl), loc='left', fontsize=8.0, fontweight='bold')
        y0, y1 = a.get_ylim()
        a.set_ylim(y0 * 0.45, y1 * 1.15)
        t = ['%s %s' % (n, _fmt_sci_tex(1.0 - np.corrcoef(x['cross_section'], lu['cross_section'])[0, 1])) for n, x in (('GMRES', g), ('Series 3', s))]
        a.text(0.98, 0.04, r'$1-r$: ' + ', '.join(t), transform=a.transAxes, ha='right', va='bottom', fontsize=6.2,
               bbox={'boxstyle': 'square,pad=0.15', 'fc': 'white', 'ec': 'none', 'alpha': 0.85})
    h, l = axs[0].get_legend_handles_labels()
    axs[5].axis('off'); axs[5].legend(h, l, frameon=False, fontsize=7.8, loc='center')
    for a in axs[:5]:
        a.set_xlabel('Kinetic energy (eV)')
    fig.savefig(ROOT / 'figures/e17_cross.png', dpi=300); fig.savefig(ROOT / 'figures/e17_cross.pdf'); print('wrote e17_cross')


if __name__ == '__main__':
    globals()[sys.argv[1]]()
