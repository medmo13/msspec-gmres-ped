"""Stereographic maps of dense LU, GMRES after 1 to 3 steps, converged GMRES and the series of order 1 to 3.

Usage: python analysis/plot_maps.py <set dir> <case> <out stem> [gmres tolerance label]
Reads <set dir>/<case>/{lu_0,k1_0,k2_0,k3_0,gmres_0,series1_0..series3_0}/result.npz (cross_section, theta, phi).
Style after msspec_gpu/archive/v1_msspec_gpu_inversion/harness/plots_physics.py (draw_cluster, stereo_panel): ASE cluster
views with the emitter in magenta; stereographic projection r = tan(theta/2), rings every 15 degrees, grey intensity, RdBu_r
differences; the maps are interpolated for display only, eps_2 uses the native points (analysis/evaluate.metrics).
Row 1: intensity normalised to the LU maximum. Row 2: difference to dense LU in percent of the LU maximum, saturated at
+-10 percent. Writes figures/<out stem>.png/.pdf.
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
from evaluate import metrics  # noqa: E402
from cluster_ase import draw  # noqa: E402

plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
                     'font.size': 7, 'axes.linewidth': 0.8, 'mathtext.default': 'regular'})


def stereo_panel(ax, theta_deg, phi_deg, vals, vmin, vmax, cmap, levels=None):
    """Stereographic projection r = tan(theta/2); scattered samples are triangulated and resampled on a pixel grid
    for display only (copied from plots_physics.stereo_panel, v1 msspec_gpu)."""
    th, ph = np.radians(theta_deg), np.radians(phi_deg)
    r = np.tan(th / 2)
    xy = np.column_stack([r * np.cos(ph), r * np.sin(ph)])
    _, idx = np.unique(np.round(xy, 10), axis=0, return_index=True)
    tri = mtri.Triangulation(xy[idx, 0], xy[idx, 1])
    rmax = np.tan(np.radians(theta_deg.max()) / 2)
    xx, yy = np.meshgrid(np.linspace(-rmax, rmax, 220), np.linspace(-rmax, rmax, 220))
    rr = np.hypot(xx, yy)
    z = mtri.LinearTriInterpolator(tri, vals[idx])(xx, yy)
    z = np.ma.masked_where((rr > rmax) | (rr < np.tan(np.radians(2) / 2)), z)
    art = ax.pcolormesh(xx, yy, z, cmap=cmap, vmin=vmin, vmax=vmax, shading='auto', rasterized=True)
    ax.set_aspect('equal')
    lim = 1.12 * rmax
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.axis('off')
    for t in (30, 60, 90):
        rt = np.tan(np.radians(t) / 2)
        ax.add_patch(plt.Circle((0, 0), rt, fill=False, ec='#767676', alpha=.4, lw=.4))
    for p in range(0, 360, 90):
        a = np.radians(p)
        ax.plot([0, rmax * np.cos(a)], [0, rmax * np.sin(a)], color='#767676', alpha=.25, lw=.4)
    return art


def main(set_dir, case, stem, tol_label='tol 10$^{-2}$', nopre_dir=None, nocluster=None):
    names = [('lu_0', 'Dense LU'), ('k1_0', 'Tree GMRES\n1 step'), ('k2_0', 'Tree GMRES\n2 steps'), ('k3_0', 'Tree GMRES\n3 steps'),
             ('gmres_0', 'Tree GMRES\n' + tol_label)]
    if nopre_dir:       # GMRES with M = I (D46), after 1 to 3 steps and at the tolerance
        names += [('nk1_0', 'No-tree GMRES\n1 step'), ('nk2_0', 'No-tree GMRES\n2 steps'), ('nk3_0', 'No-tree GMRES\n3 steps'),
                  ('nopre_0', 'No-tree GMRES\n' + tol_label)]
    names += [('series1_0', 'Series\norder 1'), ('series2_0', 'Series\norder 2'), ('series3_0', 'Series\norder 3')]
    z = {n: np.load((Path(nopre_dir) if n.startswith('n') else Path(set_dir)) / case / n / 'result.npz') for n, _ in names}
    ref = z['lu_0']['cross_section']
    th, ph = z['lu_0']['theta'], z['lu_0']['phi']
    # two blocks of maps (tree and dense LU; no tree and series), seven columns, so that every map is large;
    # the cluster views are small and only fill the top row
    blocks = [names[:5], names[5:]] if nopre_dir else [names[:5], names[5:]]
    ncol = 7
    nb = len(blocks)
    hr = [0.02 if nocluster else 0.45, 0.5, 1.0, 1.0, 0.5, 1.0, 1.0, 0.2, 0.07]
    fig = plt.figure(figsize=(7.2, 5.9 if nocluster else 6.1))
    gs = fig.add_gridspec(len(hr), ncol, height_ratios=hr, hspace=0.05, wspace=0.04,
                          left=0.045, right=0.995, top=0.965, bottom=0.05)
    if not nocluster:
        axs = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[0, 4:6])]
        mat, esym = draw(axs, case)
        axi = fig.add_subplot(gs[0, 6]); axi.axis('off')
        axi.text(0, 0.95, '%s (%s)' % (mat['name'], mat['prototype']), fontsize=7.5, fontweight='bold', va='top')
        axi.text(0, 0.55, '%s atoms\n%.0f eV\nemitter %s %s\n(magenta)' % (mat['natoms'], float(mat['ke']), esym, mat['level']),
                 fontsize=6.5, va='top', linespacing=1.4)
        axs[0].text(-0.95, 1.1, '(a)', transform=axs[0].transAxes, fontsize=9, fontweight='bold', va='bottom')
    ci = cd = None
    for ib, blk in enumerate(blocks):
        ri, rd = 2 + 3 * ib, 3 + 3 * ib
        first = True
        for j, (n, title) in enumerate(blk):
            a = z[n]['cross_section']
            ax = fig.add_subplot(gs[ri, j])
            ci = stereo_panel(ax, th, ph, a / ref.max(), 0, 1, 'gray')
            e = 'reference' if n == 'lu_0' else (r'$\varepsilon_2$ = %.3g %%' % (100 * metrics(a, ref)['eps_2'])
                                                 + '\n$1-r$ = %.2g' % (1 - np.corrcoef(a, ref)[0, 1]))
            ax.set_title(title + '\n' + e, fontsize=6.3, pad=3, linespacing=1.25)
            if j == 0:
                ax.text(-0.45, 1.0, '(%s)' % ('ab' if nocluster else 'bcd')[ib], transform=ax.transAxes, fontsize=9, fontweight='bold', va='top')
                ax.text(-0.05, 0.5, 'Intensity', transform=ax.transAxes, rotation=90, va='center', ha='right', fontsize=6.5)
            if n != 'lu_0':
                axd = fig.add_subplot(gs[rd, j])
                cd = stereo_panel(axd, th, ph, 100 * (a - ref) / ref.max(), -10, 10, 'RdBu_r')
                if first:
                    axd.text(-0.05, 0.5, 'Difference', transform=axd.transAxes, rotation=90, va='center', ha='right', fontsize=6.5)
                    first = False
    cax = fig.add_subplot(gs[-1, 0:3]); cb = fig.colorbar(ci, cax=cax, orientation='horizontal', ticks=[0, 0.5, 1])
    cb.set_label('intensity / LU maximum', fontsize=6.5, labelpad=1); cb.ax.tick_params(labelsize=6, length=2)
    cax2 = fig.add_subplot(gs[-1, 4:7]); cb2 = fig.colorbar(cd, cax=cax2, orientation='horizontal', ticks=[-10, -5, 0, 5, 10])
    cb2.set_label('difference to LU (% of LU maximum, saturated at $\\pm$10)', fontsize=6.5, labelpad=1)
    cb2.ax.tick_params(labelsize=6, length=2)
    out = ROOT / 'figures' / stem
    fig.savefig(str(out) + '.png', dpi=300, bbox_inches='tight')
    fig.savefig(str(out) + '.pdf', bbox_inches='tight')
    print('wrote', out)




def main_row(set_dir, case, stem, tol_label='tol 10$^{-2}$', nopre_dir='runs/maps_nopre'):
    """Layout of the first versions (Figure 4 of the ACS manuscript): one row of 12 maps per emitter, with a small
    cluster row (a) above the intensity and difference rows (b). Maps are about 1.7 times larger than in that version
    and the cluster views are smaller."""
    names = [('lu_0', 'Dense LU'), ('k1_0', 'Tree\n1 step'), ('k2_0', 'Tree\n2 steps'), ('k3_0', 'Tree\n3 steps'), ('gmres_0', 'Tree\n' + tol_label),
             ('nk1_0', 'No-tree\n1 step'), ('nk2_0', 'No-tree\n2 steps'), ('nk3_0', 'No-tree\n3 steps'), ('nopre_0', 'No-tree\n' + tol_label),
             ('series1_0', 'Series\norder 1'), ('series2_0', 'Series\norder 2'), ('series3_0', 'Series\norder 3')]
    z = {n: np.load((Path(nopre_dir) if n.startswith('n') else Path(set_dir)) / case / n / 'result.npz') for n, _ in names}
    ref = z['lu_0']['cross_section']
    th, ph = z['lu_0']['theta'], z['lu_0']['phi']
    fig = plt.figure(figsize=(7.2, 2.6))
    gs = fig.add_gridspec(5, 12, height_ratios=[0.42, 0.55, 0.62, 0.62, 0.09], hspace=0.04, wspace=0.03,
                          left=0.03, right=0.995, top=0.985, bottom=0.035)
    axs = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[0, 4:6])]
    mat, esym = draw(axs, case)
    for a in axs:
        a.title.set_fontsize(5)
    axi = fig.add_subplot(gs[0, 6:12]); axi.axis('off')
    axi.text(0, 0.8, '%s (%s), %s atoms, %.0f eV, emitter %s %s (magenta)' % (mat['name'], mat['prototype'], mat['natoms'], float(mat['ke']), esym, mat['level']),
             fontsize=6.5, va='top')
    fig.text(0.002, 0.985, '(a)', fontsize=8, fontweight='bold', va='top')
    fig.text(0.002, 0.70, '(b)', fontsize=8, fontweight='bold', va='top')
    ci = cd = None
    for j, (n, title) in enumerate(names):
        a = z[n]['cross_section']
        ax = fig.add_subplot(gs[2, j])
        ci = stereo_panel(ax, th, ph, a / ref.max(), 0, 1, 'gray')
        e2 = 100 * metrics(a, ref)['eps_2']
        e = 'reference' if n == 'lu_0' else (r'$\varepsilon_2$=%s%%' % ('%.0f' % e2 if e2 >= 100 else '%.3g' % e2)
                                             + '\n$1-r$=%.2g' % (1 - np.corrcoef(a, ref)[0, 1]))
        ax.set_title(title + '\n' + e, fontsize=4.6, pad=1.5, linespacing=1.2)
        if n != 'lu_0':
            axd = fig.add_subplot(gs[3, j])
            cd = stereo_panel(axd, th, ph, 100 * (a - ref) / ref.max(), -10, 10, 'RdBu_r')
    cax = fig.add_subplot(gs[4, 0:4]); cb = fig.colorbar(ci, cax=cax, orientation='horizontal', ticks=[0, 0.5, 1])
    cb.set_label('intensity / LU maximum', fontsize=5, labelpad=0.5); cb.ax.tick_params(labelsize=4.5, length=1.5, pad=1)
    cax2 = fig.add_subplot(gs[4, 5:12]); cb2 = fig.colorbar(cd, cax=cax2, orientation='horizontal', ticks=[-10, -5, 0, 5, 10])
    cb2.set_label('difference to LU (% of LU maximum, saturated at $\\pm$10)', fontsize=5, labelpad=0.5)
    cb2.ax.tick_params(labelsize=4.5, length=1.5, pad=1)
    fig.text(0.017, 0.42, 'Intensity', rotation=90, va='center', fontsize=5.5)
    fig.text(0.017, 0.17, 'Difference', rotation=90, va='center', fontsize=5.5)
    out = ROOT / 'figures' / stem
    fig.savefig(str(out) + '.png', dpi=400, bbox_inches='tight')
    fig.savefig(str(out) + '.pdf', bbox_inches='tight')
    print('wrote', out)


def main_three(cases, stem, set_dir='runs/maps_e16', nopre_dir='runs/maps_nopre', tol_label='tol 10$^{-2}$', diff=True):
    """Article Fig. 3: three emitters, 5 maps per emitter; the cluster views sit in the empty cell under the dense-LU map."""
    names = [('lu_0', 'Dense LU'), ('k3_0', 'Tree\n3 steps'), ('gmres_0', 'Tree\n' + tol_label),
             ('nopre_0', 'No-tree\n' + tol_label), ('series3_0', 'Series\norder 3')]
    hr = []
    for _ in cases:
        hr += [0.17, 0.24, 1.0, 1.0] if diff else [0.6, 1.0, 0.62]
    hr += [0.07]
    per = 4 if diff else 3
    fig = plt.figure(figsize=(7.1, 2.0 * len(cases) + 0.6) if diff else (7.1, (2.22 * len(cases) + 0.07) * 1.35 + 0.3))
    gs = fig.add_gridspec(len(hr), 5, height_ratios=hr, hspace=0.05, wspace=0.03, left=0.02, right=0.995, top=0.995, bottom=0.015)
    ci = cd = None
    for k, case in enumerate(cases):
        z = {n: np.load((Path(nopre_dir) if n.startswith('n') else Path(set_dir)) / case / n / 'result.npz') for n, _ in names}
        ref = z['lu_0']['cross_section']; th, ph = z['lu_0']['theta'], z['lu_0']['phi']
        r0 = per * k
        if diff:
            sub = gs[r0 + 3, 0].subgridspec(3, 1, hspace=0.1)
            axs = [fig.add_subplot(sub[i]) for i in range(3)]
        else:
            sub = gs[r0 + 2, :].subgridspec(1, 3, wspace=0.05)
            axs = [fig.add_subplot(sub[0, i]) for i in range(3)]
        mat, esym = draw(axs, case)
        for a_ in axs:
            a_.set_title('')
        axi = fig.add_subplot(gs[r0, :]); axi.axis('off')
        axi.text(0.0, 1.0, '%s (%s), %s atoms, %.0f eV, emitter %s %s (magenta)' % (mat['name'], mat['prototype'], mat['natoms'], float(mat['ke']), esym, mat['level']),
                 fontsize=6.5, va='top', transform=axi.transAxes)
        for j, (n, title) in enumerate(names):
            a = z[n]['cross_section']
            ax = fig.add_subplot(gs[r0 + (2 if diff else 1), j])
            ci = stereo_panel(ax, th, ph, a / ref.max(), 0, 1, 'gray')
            e2 = 100 * metrics(a, ref)['eps_2']
            e = 'reference' if n == 'lu_0' else (r'$\varepsilon_2$=%s%%' % ('%.0f' % e2 if e2 >= 100 else '%.3g' % e2)
                                                 + '  $1-r$=%.2g' % (1 - np.corrcoef(a, ref)[0, 1]))
            ax.set_title(title + '\n' + e, fontsize=5.4, pad=1.5, linespacing=1.15)
            if diff and n != 'lu_0':
                cd = stereo_panel(fig.add_subplot(gs[r0 + 3, j]), th, ph, 100 * (a - ref) / ref.max(), -10, 10, 'RdBu_r')
    if diff:
        cax = fig.add_subplot(gs[-1, 0:2]); cb = fig.colorbar(ci, cax=cax, orientation='horizontal', ticks=[0, 0.5, 1])
        cb.set_label('intensity / LU maximum', fontsize=5.5, labelpad=0.5); cb.ax.tick_params(labelsize=5, length=1.5, pad=1)
        cax2 = fig.add_subplot(gs[-1, 3:5]); cb2 = fig.colorbar(cd, cax=cax2, orientation='horizontal', ticks=[-10, -5, 0, 5, 10])
        cb2.set_label('difference to LU (% of LU maximum, saturated at $\\pm$10)', fontsize=5.5, labelpad=0.5)
        cb2.ax.tick_params(labelsize=5, length=1.5, pad=1)
    else:
        cax = fig.add_subplot(gs[-1, 1:4]); cb = fig.colorbar(ci, cax=cax, orientation='horizontal', ticks=[0, 0.5, 1])
        cb.set_label('intensity / LU maximum', fontsize=5.5, labelpad=0.5); cb.ax.tick_params(labelsize=5, length=1.5, pad=1)
    out = ROOT / 'figures' / stem
    fig.savefig(str(out) + '.png', dpi=400, bbox_inches='tight')
    fig.savefig(str(out) + '.pdf', bbox_inches='tight')
    print('wrote', out)


if __name__ == '__main__':
    if sys.argv[1] == 'three':
        main_three(['L22', 'L14', 'H01', 'H11'], 'maps_three')
        main_three(['L22', 'L14'], 'maps_three_main_a', diff=False)
        main_three(['H01', 'H11'], 'maps_three_main_b', diff=False)
    elif sys.argv[1] == 'row':
        main_row(*sys.argv[2:])
    else:
        main(*sys.argv[1:])
