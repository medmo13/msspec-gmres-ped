"""Generate LaTeX macros for manuscript_cpc.tex and si_cpc_body.tex.

Reads:
- analysis/out/sbag.csv (Debye-damped Sb/Ag(111))
- analysis/out/ablation_nopre.csv
- analysis/out/series_orders_Ru.csv, runs/p100/H42/lu_0/row.json
- analysis/out/b1_summary.csv, analysis/out/rho_eig_check.csv
- analysis/out/size_convergence.csv
- analysis/out/equal_cost.csv
- analysis/out/p100_*eval.csv
- analysis/out/rho_eig_check.csv
- analysis/out/fastmath_check.csv
- analysis/out/edac_compare.csv, analysis/out/edac_size_diag.csv

Writes manuscript/numbers_cpc.tex. Never edit numbers_cpc.tex by hand.
"""
import csv
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'analysis' / 'out'
M = {}


def put(name, value, fmt='{}'):
    M[name] = fmt.format(value) if value is not None else None


def fmt_auto(v):
    if v is None:
        return None
    if v < 0.01:
        exp = int(np.floor(np.log10(v)))
        mant = v / (10.0 ** exp)
        return r'\ensuremath{%.1f\times10^{%d}}' % (mant, exp)
    if v < 1.0:
        return '%.2f' % v
    if v < 10.0:
        return '%.1f' % v
    if v >= 1e5:
        exp = int(np.floor(np.log10(v)))
        mant = v / (10.0 ** exp)
        return r'\ensuremath{%.1f\times10^{%d}}' % (mant, exp)
    return '%.0f' % v


def fmt_sci(v):
    if v is None:
        return None
    if v == 0.0:
        return '0'
    exp = int(np.floor(np.log10(abs(v))))
    mant = v / (10.0 ** exp)
    return r'\ensuremath{%.1f\times10^{%d}}' % (mant, exp)


# 1. Sb on Ag(111) with Debye damping (analysis/out/sbag.csv)
s = list(csv.DictReader(open(OUT / 'sbag.csv')))
R = {(r['site'], r['theta_int'], r['method']): float(r['R']) for r in s}
put('SbAgRMin', min(R.values()), '{:.2f}')
put('SbAgRMax', max(R.values()), '{:.2f}')
put('SbAgDeltaRMax', max(abs(R[(a, t, 'gmres')] - R[(a, t, 'lu')]) for (a, t, m) in R if m == 'lu'), '{:.3f}')
put('SbAgEpsTwoMax', max(float(r['eps2_vs_lu_pct']) for r in s if r['method'] == 'gmres'), '{:.2f}')
put('SbAgThetaN', len({r['theta_int'] for r in s}))
for site, nm in (('a', 'Adatom'), ('b', 'Second'), ('c', 'Surface')):
    best = min((R[(a, t, 'lu')], t) for (a, t, m) in R if a == site and m == 'lu')
    put('SbAgRBest' + nm, best[0], '{:.2f}')
    put('SbAgThetaBest' + nm, best[1])
    put('SbAgAtoms' + nm, next(r['natoms'] for r in s if r['site'] == site))

# 2. Tree preconditioner step ratios (analysis/out/ablation_nopre.csv)
a = list(csv.DictReader(open(OUT / 'ablation_nopre.csv')))
for tol, tn in (('1e-2', 'Two'), ('1e-6', 'Six')):
    for nm, sel in (('Weak', lambda x: x < 1), ('Strong', lambda x: x >= 1)):
        v = [float(r['nopre_steps']) / float(r['tree_steps']) for r in a
             if r['tol'] == tol and sel(float(r['rho'])) and r['tree_ok'] == '1' and r['nopre_ok'] == '1']
        put('TreeRatio%s%s' % (nm, tn), float(np.median(v)), '{:.2f}')
        put('TreeRatioN%s%s' % (nm, tn), len(v))

# 3. Series orders 1 to 7 on Ru hcp(0001)
o = list(csv.DictReader(open(OUT / 'series_orders_Ru.csv')))
words = ['', 'One', 'Two', 'Three', 'Four', 'Five', 'Six', 'Seven']
for r in o:
    if r['method'] == 'series':
        n = int(r['order'])
        put('RuSer%sEps' % words[n], float(r['eps2_pct']), '{:.0f}')
        put('RuSer%sWall' % words[n], float(r['wall_s']), '{:.0f}')
    elif r['method'].startswith('GMRES'):
        put('RuGmresEps', float(r['eps2_pct']), '{:.2f}')
        put('RuGmresWall', float(r['wall_s']), '{:.1f}')
lu_ru = json.load(open(ROOT / 'runs/p100/H42/lu_0/row.json'))
put('RuAtoms', lu_ru['natoms'])
put('RuRho', float(lu_ru['rho']), '{:.2f}')

# 4. B1 size and thread scaling (analysis/out/b1_summary.csv)
B = {}
p_b1 = OUT / 'b1_summary.csv'
if p_b1.exists():
    for r in csv.DictReader(open(p_b1)):
        B[(int(r['natoms']), r['method'], int(r['threads']))] = r


def b(n, m, t, key):
    r = B.get((n, m, t))
    return float(r[key]) if r and r[key] not in ('', None) else None


sizes = sorted({k[0] for k in B})
full = [54, 103, 183, 260, 372, 440, 701, 1053]
rho_54 = next(float(r['rho_power']) for r in csv.DictReader(open(OUT / 'rho_eig_check.csv')) if int(r['natoms']) == 54)
put('BOneRhoSmall', rho_54, '{:.2f}')
put('BOneSizesN', len(full))
put('BOneAtomsMin', full[0])
put('BOneAtomsMax', full[-1])
put('BOneLuAtomsMax', 372)
put('BOneLuEstBig', 16 * (1053 * 81) ** 2 / 2**30, '{:.0f}')
put('BOneLuEstSevenHundred', 16 * (701 * 81) ** 2 / 2**30, '{:.0f}')
g_big, rss_big = b(1053, 'gmres', 8, 'wall_med_s'), b(1053, 'gmres', 8, 'rss_med_gib')
put('BOneGWallBig', g_big, '{:.0f}')
put('BOneGRssBig', rss_big, '{:.2f}')
put('BOneGWallSevenHundred', b(701, 'gmres', 8, 'wall_med_s'), '{:.0f}')
lw, gw = b(372, 'lu', 8, 'wall_med_s'), b(372, 'gmres', 8, 'wall_med_s')
lr, gr = b(372, 'lu', 8, 'rss_med_gib'), b(372, 'gmres', 8, 'rss_med_gib')
put('BOneLuWallMax', lw, '{:.0f}')
put('BOneGWallLuMax', gw, '{:.0f}')
put('BOneLuRssMax', lr, '{:.1f}')
put('BOneGRssLuMax', gr, '{:.2f}')
put('BOneSpeedLuMax', lw / gw if lw and gw else None, '{:.1f}')
put('BOneMemRatioLuMax', lr / gr if lr and gr else None, '{:.0f}')
put('BOneRefSixVsLu', b(372, 'gmres', 8, 'tol6_vs_lu_pct'), '{:.5f}')


def slope(m, nmin):
    pts = [(n, b(n, m, 8, 'wall_med_s')) for n in sizes if n >= nmin and b(n, m, 8, 'wall_med_s')]
    return float(np.polyfit(np.log([q[0] for q in pts]), np.log([q[1] for q in pts]), 1)[0]) if len(pts) >= 3 else None


put('BOneGSlope', slope('gmres', 183), '{:.1f}')
put('BOneLuSlope', slope('lu', 103), '{:.1f}')
for n, nm in ((260, 'Small'), (701, 'Big')):
    t1 = b(n, 'gmres', 1, 'wall_med_s')
    for t, tn in ((8, 'Eight'), (14, 'Fourteen'), (4, 'Four')):
        tt = b(n, 'gmres', t, 'wall_med_s')
        put('BOneThrG%s%s' % (nm, tn), t1 / tt if t1 and tt else None, '{:.1f}')
l1 = b(260, 'lu', 1, 'wall_med_s')
for t, tn in ((8, 'Eight'), (14, 'Fourteen'), (4, 'Four')):
    tt = b(260, 'lu', t, 'wall_med_s')
    put('BOneThrLu%s' % tn, l1 / tt if l1 and tt else None, '{:.1f}')
ratios = [b(n, 'nopre', 8, 'wall_med_s') / b(n, 'gmres', 8, 'wall_med_s') for n in sizes
          if b(n, 'nopre', 8, 'wall_med_s') and b(n, 'gmres', 8, 'wall_med_s')]
put('BOneTreeWallMin', min(ratios) if len(ratios) == len(full) else None, '{:.2f}')
put('BOneTreeWallMax', max(ratios) if len(ratios) == len(full) else None, '{:.2f}')
sr = [b(n, 'nopre', 8, 'gmres_steps_max') / b(n, 'gmres', 8, 'gmres_steps_max') for n in sizes
      if b(n, 'nopre', 8, 'gmres_steps_max') and b(n, 'gmres', 8, 'gmres_steps_max')]
put('BOneTreeStepsMin', min(sr) if len(sr) == len(full) else None, '{:.2f}')
put('BOneTreeStepsMax', max(sr) if len(sr) == len(full) else None, '{:.2f}')
el = [float(r['eps2_pct']) for k, r in B.items() if k[1] == 'gmres' and k[2] == 8 and r['reference'] == 'dense LU']
er = [float(r['eps2_pct']) for k, r in B.items() if k[1] == 'gmres' and k[2] == 8 and r['reference'].startswith('GMRES')]
put('BOneEpsLuMax', max(el) if len(el) == 5 else None, '{:.2f}')
put('BOneEpsRefMax', max(er) if len(er) == 3 else None, '{:.2f}')
steps = [b(n, 'gmres', 8, 'gmres_steps_max') for n in full]
put('BOneStepsMin', min(steps) if None not in steps else None, '{:.0f}')
put('BOneStepsMax', max(steps) if None not in steps else None, '{:.0f}')
put('BOneNopreStepsBig', b(1053, 'nopre', 8, 'gmres_steps_max'), '{:.0f}')
put('BOneNopreWallBig', b(1053, 'nopre', 8, 'wall_med_s'), '{:.0f}')

# 5. Cluster-size convergence (analysis/out/size_convergence.csv)
sc = {int(r['natoms']): float(r['eps2_chi_vs_largest']) for r in csv.DictReader(open(OUT / 'size_convergence.csv'))}
put('SizeConvSmallChi', sc.get(54), '{:.1f}')
put('SizeConvTwoSixtyChi', sc.get(260), '{:.1f}')
put('SizeConvLuLimitChi', sc.get(372), '{:.1f}')
put('SizeConvFourFortyChi', sc.get(440), '{:.1f}')
put('SizeConvSevenHundredChi', sc.get(701), '{:.1f}')

# 6. Equal cost (analysis/out/equal_cost.csv)
ec = list(csv.DictReader(open(OUT / 'equal_cost.csv')))


def ecv(m, key, strong):
    return [float(r[key]) for r in ec if r['method'] == m and r[key] != '' and (float(r['rho']) >= 1) == strong]


for m, mn in (('G1', 'GOne'), ('G2', 'GTwo'), ('G3', 'GThree'), ('S1', 'SOne'), ('S2', 'STwo'), ('S3', 'SThree'), ('T2', 'Conv')):
    for strong, sn in ((False, 'Weak'), (True, 'Strong')):
        for key, kn in (('eps2_I', 'I'), ('eps2_chi', 'Chi')):
            v = float(np.median(ecv(m, key, strong)))
            put('Ec%s%s%s' % (mn, sn, kn), v, '{:.2f}' if v < 1 else '{:.1f}' if v < 10 else '{:.0f}')
for k, kn in ((1, 'One'), (2, 'Two'), (3, 'Three')):
    g = {r['case']: float(r['eps2_I']) for r in ec if r['method'] == 'G%d' % k and r['eps2_I'] != ''}
    sr_map = {r['case']: float(r['eps2_I']) for r in ec if r['method'] == 'S%d' % k and r['eps2_I'] != ''}
    both = [c for c in g if c in sr_map]
    put('EcBetter%s' % kn, sum(g[c] < sr_map[c] for c in both))
    put('EcN%s' % kn, len(both))


def stat(f):
    return {r['case']: r['status'] for r in csv.DictReader(open(OUT / f)) if r['method'] == 'gmres'}


for tol, f12, f67 in (('Two', 'p100_eval.csv', 'p100_cap67_eval.csv'),
                      ('Six', 'p100_tol6_eval.csv', 'p100_tol6_cap67_eval.csv')):
    s12, s67 = stat(f12), stat(f67)
    final = {c: (s67.get(c, st) if st != 'ok' else st) for c, st in s12.items()}
    put('CapOk%s' % tol, sum(v == 'ok' for v in final.values()))
    put('CapN%s' % tol, len(final))

# 7. Dense-eigenvalue check of rho (analysis/out/rho_eig_check.csv)
rho_rows = {int(r['natoms']): r for r in csv.DictReader(open(OUT / 'rho_eig_check.csv'))}
put('RhoCheckSmallAtoms', 14)
put('RhoCheckSmallPower', float(rho_rows[14]['rho_power']), '{:.4f}')
put('RhoCheckSmallDense', float(rho_rows[14]['rho_dense']), '{:.4f}')
put('RhoCheckAtoms', 54)
put('RhoCheckPower', float(rho_rows[54]['rho_power']), '{:.4f}')
put('RhoCheckDense', float(rho_rows[54]['rho_dense']), '{:.4f}')
put('RhoCheckRelDiff', float(rho_rows[54]['rel_diff_pct']), '{:.2f}')

# 8. No-fast-math check (analysis/out/fastmath_check.csv)
fm = list(csv.DictReader(open(OUT / 'fastmath_check.csv')))[0]
put('FastMathEpsFast', float(fm['eps2_gmres_vs_lu_fast_pct']), '{:.4f}')
put('FastMathEpsNoFast', float(fm['eps2_gmres_vs_lu_nofast_pct']), '{:.4f}')
put('FastMathSpecEpsNoFast', float(fm['eps2_spec_gmres_vs_lu_nofast_pct']), '{:.4f}')
M['FastMathSpecDiffLu'] = fmt_sci(float(fm['eps2_spec_lu_nofast_vs_fast_pct']))
M['FastMathSpecDiffG'] = fmt_sci(float(fm['eps2_spec_gmres_nofast_vs_fast_pct']))
put('FastMathFullDiffLu', float(fm['eps2_lu_nofast_vs_fast_pct']), '{:.1f}')

def fmt_sci_sig(v, sig=2):
    if v is None:
        return None
    if v == 0.0:
        return '0'
    exp = int(np.floor(np.log10(abs(v))))
    mant = v / (10.0 ** exp)
    if abs(round(mant, sig - 1)) >= 10.0:
        mant /= 10.0
        exp += 1
    fmt = '%%.%df' % (sig - 1)
    return r'\ensuremath{%s\times10^{%d}}' % (fmt % mant, exp)


def fmt_sig(v, sig=2):
    """Consistent significant-figure formatter for publication tables."""
    if v is None:
        return '---'
    if v == 0.0:
        return '0'
    av = abs(v)
    if 0.01 <= av < 10.0:
        exp = int(np.floor(np.log10(av)))
        dec = max(0, sig - 1 - exp)
        return ('%%.%df' % dec) % v
    if 10.0 <= av < 1000.0:
        return '%.0f' % v
    return fmt_sci_sig(v, sig=sig)


def fmt_int(n):
    s = '%d' % int(n)
    if len(s) >= 4:
        return r'%s\,%s' % (s[:-3], s[-3:])
    return s


def fmt_time(v):
    if v is None:
        return '---'
    if v < 10.0:
        return '%.2f' % v
    if v < 100.0:
        return '%.1f' % v
    return '%.0f' % v


def fmt_sci_inner(v, sig=2):
    exp = int(np.floor(np.log10(abs(v))))
    mant = v / (10.0 ** exp)
    if abs(round(mant, sig - 1)) >= 10.0:
        mant /= 10.0
        exp += 1
    fmt = '%%.%df' % (sig - 1)
    return r'%s\times10^{%d}' % (fmt % mant, exp)


# 9. EDAC comparison (analysis/out/edac_compare.csv & edac_size_diag.csv)
p_ed = OUT / 'edac_compare.csv'
ED = {}
if p_ed.exists():
    for r in csv.DictReader(open(p_ed)):
        ni = int(r['n_iter']) if r['n_iter'] != '' else 0
        ED[(r['code'], int(r['natoms']), r['method'], ni)] = r


def edv(code, natoms, method, n_iter, key):
    r = ED.get((code, natoms, method, n_iter))
    if not r or r[key] in ('', 'inf', 'nan', None):
        return None
    return float(r[key])


for nat, nm in ((54, 'FiftyFour'), (103, 'OneZeroThree')):
    put('Edac%sExactWall' % nm, edv('EDAC', nat, 'exact', 1, 'wall_s'), '{:.0f}')
    put('Edac%sExactRss' % nm, edv('EDAC', nat, 'exact', 1, 'rss_mib'), '{:.0f}')
    for m, mn in (('recursion', 'Rec'), ('Gauss', 'Gauss')):
        for ni, nn in ((3, 'Three'), (5, 'Five'), (10, 'Ten'), (20, 'Twenty'), (40, 'Forty'), (80, 'Eighty')):
            if nat == 54 and ni == 3:
                continue
            M['Edac%s%s%s' % (nm, mn, nn)] = fmt_auto(edv('EDAC', nat, m, ni, 'eps2_pct'))
    if nat == 54:
        for ni, nn in ((1, 'One'), (3, 'Three'), (5, 'Five'), (10, 'Ten')):
            M['EdacFiftyFourJacobi%s' % nn] = fmt_auto(edv('EDAC', 54, 'Jacobi', ni, 'eps2_pct'))
    else:
        M['EdacOneZeroThreeJacobiThree'] = fmt_auto(edv('EDAC', 103, 'Jacobi', 3, 'eps2_pct'))

for nat, nm in ((54, 'FiftyFour'), (103, 'OneZeroThree'), (183, 'OneEightThree'), (260, 'TwoSixty')):
    st = int(b(nat, 'gmres', 8, 'gmres_steps_max') or 0)
    r_g = ED.get(('MsSpec', nat, 'gmres', st))
    put('Edac%sGmresSteps' % nm, int(r_g['n_iter']) if r_g else st if st else None)
    put('Edac%sGmresEps' % nm, float(r_g['eps2_pct']) if r_g and r_g['eps2_pct'] else b(nat, 'gmres', 8, 'eps2_pct'), '{:.2f}')

p_diag = OUT / 'edac_size_diag.csv'
DG = {}
if p_diag.exists():
    for r in csv.DictReader(open(p_diag)):
        DG[(int(r['natoms']), r['method'], r['metric'])] = float(r['value'])
M['EdacOneEightThreeRecEightyVsOneTwenty'] = fmt_auto(DG.get((183, 'recursion', 'eps2_n80_vs_n120_pct')))
M['EdacOneEightThreeRecOneTwentyVsOneSixty'] = fmt_auto(DG.get((183, 'recursion', 'eps2_n120_vs_n160_pct')))

# 10. Additional verified macros (SI formatting, cap-100/200, Sb/Ag steps, matrix orders)
maps_rows = {(r['case'], r['method']): r for r in csv.DictReader(open(OUT / 'maps_e16.csv'))}
put('MapHZeroOneSThreeEpsTwoFmt', fmt_sci_sig(float(maps_rows[('H01', 'S3')]['eps2_pct']), sig=3))

ab6 = [r for r in a if r['tol'] == '1e-6']
put('CapHundredOkSix', sum(r['tree_ok'] == '1' for r in ab6))
put('CapHundredTotalSix', len(ab6))
put('CapNopreHundredOkSix', sum(r['nopre_ok'] == '1' and int(r['nopre_steps']) <= 100 for r in ab6))
put('CapNopreTwoHundredOkSix', sum(r['nopre_ok'] == '1' for r in ab6))
strongest = max(ab6, key=lambda r: float(r['rho']))
put('CapStrongestAtoms', int(strongest['natoms']))
put('CapStrongestRho', float(strongest['rho']), '{:.2f}')
put('CapStrongestTreeSteps', int(strongest['tree_steps']))
put('CapStrongestNopreSteps', int(strongest['nopre_steps']))
put('CapStrongestTreeEpsTwoPct', fmt_sci_sig(float(strongest['tree_eps2']) * 100.0, sig=2))

sbag_steps = [int(r['steps_max']) for r in s if r['method'] == 'gmres']
put('SbAgStepsMin', min(sbag_steps))
put('SbAgStepsMax', max(sbag_steps))

put('BOneOrderMin', fmt_int(54 * 81))
put('BOneOrderLuMax', fmt_int(372 * 81))
put('BOneOrderBig', fmt_int(1053 * 81))
put('BOneGWallOneThreadTwoSixty', b(260, 'gmres', 1, 'wall_med_s'), '{:.1f}')

with open(ROOT / 'manuscript/numbers_cpc.tex', 'w') as fh:
    fh.write('% Generated by analysis/make_numbers_cpc.py. Do not edit by hand.\n')
    for k, v in M.items():
        fh.write('\\newcommand{\\%s}{%s}\n' % (k, v if v is not None else '\\TODOnum{%s}' % k))

# 11. Programmatic table bodies (manuscript/tables_cpc.tex)
err_sum = {(r['method'], r['stratum']): r for r in csv.DictReader(open(OUT / 'p100_error_summary.csv'))}
ext_sum = {r['label']: r for r in csv.DictReader(open(OUT / 'p100_extra_summary.csv'))}

acc_specs = [
    ('GMRES, tol $10^{-2}$', 'gmres_e2c67', 'gmres_e2c67'),
    ('GMRES, tol $10^{-3}$', 'gmres_e3', 'gmres_e3'),
    ('GMRES, tol $10^{-6}$', 'gmres_e6c67', 'gmres_e6c67'),
    ('Series, order 1', 'series1', 'series1'),
    ('Series, order 2', 'series2', 'series2'),
    ('Series, order 3', 'series3', 'series3'),
]
acc_lines = []
for label, ek, xk in acc_specs:
    ra, rh, rl = err_sum[(ek, 'all')], err_sum[(ek, 'high')], err_sum[(ek, 'low')]
    rx = ext_sum[xk]
    n_res = int(ra['with_result'])
    acc_lines.append(' & '.join([
        label,
        '%d' % n_res,
        fmt_sig(float(ra['e2_median']) * 100.0),
        fmt_sig(float(rh['e2_median']) * 100.0),
        fmt_sig(float(rl['e2_median']) * 100.0),
        fmt_sig(float(ra['einf_median']) * 100.0),
        fmt_sig(1.0 - float(rx['pearson_med'])),
    ]) + r'\\')

b1_lines = []
for n_at in full:
    lw_v = b(n_at, 'lu', 8, 'wall_med_s')
    lr_v = b(n_at, 'lu', 8, 'rss_med_gib')
    gw_v = b(n_at, 'gmres', 8, 'wall_med_s')
    gr_v = b(n_at, 'gmres', 8, 'rss_med_gib')
    st_t = int(b(n_at, 'gmres', 8, 'gmres_steps_max'))
    st_n = int(b(n_at, 'nopre', 8, 'gmres_steps_max'))
    eps_i = b(n_at, 'gmres', 8, 'eps2_pct')
    chi_v = sc.get(n_at, 0.0)
    lu_w_s = fmt_time(lw_v)
    lu_r_s = ('%.2f' % lr_v if lr_v < 10 else '%.1f' % lr_v) if lr_v is not None else '---'
    gw_s = fmt_time(gw_v)
    gr_s = '%.2f' % gr_v
    eps_s = '%.2f' % eps_i + ('' if n_at <= 372 else r'$^{\dagger}$')
    chi_s = '%.1f' % chi_v if n_at != full[-1] else '---'
    b1_lines.append(' & '.join([
        str(n_at), fmt_int(n_at * 81), lu_w_s, lu_r_s, gw_s, gr_s, '%d / %d' % (st_t, st_n), eps_s, chi_s,
    ]) + r'\\')

edac_lines = []
for nat in (54, 103, 183, 260):
    if nat == 54:
        j_err = fmt_sig(edv('EDAC', 54, 'Jacobi', 10, 'eps2_pct')) + r' ($n=10$)'
        g_err = r'%s / %s' % (fmt_sig(edv('EDAC', 54, 'Gauss', 20, 'eps2_pct')), fmt_sig(edv('EDAC', 54, 'Gauss', 80, 'eps2_pct')))
        r_err = r'%s / %s' % (fmt_sig(edv('EDAC', 54, 'recursion', 5, 'eps2_pct')), fmt_sig(edv('EDAC', 54, 'recursion', 80, 'eps2_pct')))
        ex_w = fmt_time(edv('EDAC', 54, 'exact', 1, 'wall_s'))
        r_w = fmt_time(edv('EDAC', 54, 'recursion', 80, 'wall_s'))
    elif nat == 103:
        j_err = fmt_sig(edv('EDAC', 103, 'Jacobi', 3, 'eps2_pct')) + r' ($n=3$)'
        g_err = r'%s / %s' % (fmt_sig(edv('EDAC', 103, 'Gauss', 20, 'eps2_pct')), fmt_sig(edv('EDAC', 103, 'Gauss', 80, 'eps2_pct')))
        r_err = r'%s / %s' % (fmt_sig(edv('EDAC', 103, 'recursion', 3, 'eps2_pct')), fmt_sig(edv('EDAC', 103, 'recursion', 80, 'eps2_pct')))
        ex_w = fmt_time(edv('EDAC', 103, 'exact', 1, 'wall_s'))
        r_w = fmt_time(edv('EDAC', 103, 'recursion', 80, 'wall_s'))
    elif nat == 183:
        j_err = r'$|I|_{\max}=%s$ ($n=10$)' % fmt_sci_inner(DG[(183, 'Jacobi', 'max_abs_I_n10')])
        g_err = r'$|I|_{\max}=%s$ ($n=120$)' % fmt_sci_inner(DG[(183, 'Gauss', 'max_abs_I_n120')])
        r_err = r'$\Delta\varepsilon_2=%.1f$, $%.1f$' % (DG[(183, 'recursion', 'eps2_n80_vs_n120_pct')], DG[(183, 'recursion', 'eps2_n120_vs_n160_pct')])
        ex_w = '---'
        r_w = fmt_time(edv('EDAC', 183, 'recursion', 160, 'wall_s'))
    else:
        j_err = r'$|I|_{\max}=%s$ ($n=10$)' % fmt_sci_inner(DG[(260, 'Jacobi', 'max_abs_I_n10')])
        g_err = r'$|I|_{\max}=%s$ ($n=40$)' % fmt_sci_inner(DG[(260, 'Gauss', 'max_abs_I_n40')])
        r_err = '---'
        ex_w = '---'
        r_w = fmt_time(edv('EDAC', 260, 'recursion', 40, 'wall_s'))
    gm_st = int(b(nat, 'gmres', 8, 'gmres_steps_max'))
    gm_eps = '%.2f' % b(nat, 'gmres', 8, 'eps2_pct')
    gm_w = fmt_time(b(nat, 'gmres', 8, 'wall_med_s'))
    edac_lines.append(' & '.join([
        str(nat), j_err, g_err, r_err, '%s (%d)' % (gm_eps, gm_st), ex_w, r_w, gm_w,
    ]) + r'\\')

with open(ROOT / 'manuscript/tables_cpc.tex', 'w') as fh:
    fh.write('% Generated by analysis/make_numbers_cpc.py. Do not edit by hand.\n')
    fh.write('\\newcommand{\\TableAccuracyRows}{%\n' + '\n'.join(acc_lines) + '\n}\n')
    fh.write('\\newcommand{\\TableBOneRows}{%\n' + '\n'.join(b1_lines) + '\n}\n')
    fh.write('\\newcommand{\\TableEdacRows}{%\n' + '\n'.join(edac_lines) + '\n}\n')

todos = [k for k, v in M.items() if v is None]
print('written', len(M), 'macros;', len(todos), 'placeholders:', todos)
