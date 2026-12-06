"""Dense-eigenvalue cross-check of the power-method spectral radius rho(K).

Runs MsSpec EIG with both algorithm='power' and algorithm='inversion' (LAPACK ZGEEV)
on 14-atom (d=9 A) and 54-atom (d=15 A) Ag(001) clusters at 50 eV, lmax=8.
Writes analysis/out/rho_eig_check.csv.
"""
import csv
import os
import resource
import sys
import time
from pathlib import Path
import numpy as np

_s, _h = resource.getrlimit(resource.RLIMIT_STACK)
if _s != _h:
    resource.setrlimit(resource.RLIMIT_STACK, (_h, _h))

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'code' / 'msspec_gmres' / 'src'))
sys.path.insert(0, str(ROOT / 'platform'))

from size_cluster import build
from msspec.calculator import MSSPEC


def run_eig(d, alg):
    cl = build('Ag', 4.09, d, 2)
    folder = str(ROOT / 'platform' / 'work' / 'rho_check' / f'Ag_d{d}_{alg}')
    t0 = time.time()
    calc = MSSPEC(spectroscopy='EIG', algorithm=alg, folder=folder, txt=None)
    calc.tmatrix_parameters.set_parameter('lmax_mode', 'imposed')
    calc.tmatrix_parameters.set_parameter('lmaxt', 8)
    calc.set_atoms(cl)
    calc.get_eigen_values(kinetic_energy=50.0)
    wall = time.time() - t0
    res_path = Path(calc.tmp_folder) / 'output' / 'results.dat'
    rho = float(res_path.read_text().split()[1])
    return len(cl), rho, wall, Path(calc.tmp_folder) / 'output'


def main():
    rows = []
    for d in (9, 15):
        n_pw, rho_pw, w_pw, _ = run_eig(d, 'power')
        n_mi, rho_mi, w_mi, out_mi = run_eig(d, 'inversion')
        assert n_pw == n_mi
        # Also cross-check eigenvalues.dat if present (unformatted stream: f32 ke, i32 n, c128[n])
        ev_file = out_mi / 'eigenvalues.dat'
        rho_ev = ''
        if ev_file.exists():
            with open(ev_file, 'rb') as fh:
                ke = np.fromfile(fh, dtype=np.float32, count=1)[0]
                n_eig = np.fromfile(fh, dtype=np.int32, count=1)[0]
                eigs = np.fromfile(fh, dtype=np.complex128, count=int(n_eig))
                rho_ev = float(np.max(np.abs(eigs)))
        abs_diff = abs(rho_pw - rho_mi)
        rel_diff_pct = abs_diff / rho_mi * 100.0
        row = dict(
            diameter=d,
            natoms=n_mi,
            ke=50.0,
            lmax=8,
            rho_power=f'{rho_pw:.6f}',
            rho_dense=f'{rho_mi:.6f}',
            rho_dense_evfile=f'{rho_ev:.6f}' if rho_ev != '' else '',
            abs_diff=f'{abs_diff:.6f}',
            rel_diff_pct=f'{rel_diff_pct:.4f}',
            wall_power_s=f'{w_pw:.2f}',
            wall_dense_s=f'{w_mi:.2f}',
        )
        rows.append(row)
        print(row)

    out_csv = ROOT / 'analysis' / 'out' / 'rho_eig_check.csv'
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print('wrote', out_csv)


if __name__ == '__main__':
    main()
