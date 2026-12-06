"""Verify that removing -ffast-math gives the same cross sections on 54-atom Ag(001) at 50 eV, lmax=8.

Copies code/msspec_gmres/src into platform/work/nofastmath/src, removes -ffast-math from options.mk,
rebuilds phagen + spec inside that temporary copy, runs dense LU and GMRES (tol 1e-2, cap 67, restart 6)
for (1) full build without -ffast-math and (2) spec-only without -ffast-math (identical libphagen.so),
and compares against runs/b1/. Writes analysis/out/fastmath_check.csv. Leaves code/msspec_gmres/ untouched.
"""
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / 'platform' / 'work'
NF = WORK / 'nofastmath'
SRC_ORIG = ROOT / 'code' / 'msspec_gmres' / 'src'
SRC_NF = NF / 'src'
PY = str(ROOT / 'code' / '_venv' / 'bin' / 'python')


def run(cmd, cwd, env):
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-3000:])
        print(r.stderr[-3000:])
        raise SystemExit('Command failed: %s' % (cmd,))
    return r


RUNNER_CODE = """
import resource, sys
from pathlib import Path
import numpy as np
_s, _h = resource.getrlimit(resource.RLIMIT_STACK)
if _s != _h:
    resource.setrlimit(resource.RLIMIT_STACK, (_h, _h))

src_nf = Path(sys.argv[1]).resolve()
method = sys.argv[2]
out_npz = Path(sys.argv[3])
work_dir = sys.argv[4]

sys.path.insert(0, str(src_nf))
import msspec
import msspec.spec.fortran._phd_gm_noso_nosp_nosym as _gm
import msspec.spec.fortran._phd_mi_noso_nosp_nosym as _mi
assert Path(msspec.__file__).resolve().is_relative_to(src_nf), msspec.__file__
assert Path(_gm.__file__).resolve().is_relative_to(src_nf), _gm.__file__
assert Path(_mi.__file__).resolve().is_relative_to(src_nf), _mi.__file__

from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

prim = bulk('Ag', a=4.09, cubic=True)
cl = hemispherical_cluster(prim, diameter=15, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)

alg = 'inversion' if method == 'lu' else 'gmres'
calc = MSSPEC(spectroscopy='PED', algorithm=alg, folder=work_dir, txt=None)
if alg == 'gmres':
    calc.calculation_parameters.set_parameter('linear_solver_tolerance', 1e-2)
    calc.calculation_parameters.set_parameter('linear_solver_max_iterations', 67)
    calc.calculation_parameters.set_parameter('linear_solver_restart', 6)
calc.tmatrix_parameters.lmax_mode = 'imposed'
calc.tmatrix_parameters.lmaxt = 8
calc.calculation_parameters.use_debye_model = True
calc.calculation_parameters.vibrational_damping = 'debye_waller'
calc.calculation_parameters.temperature = 300.0
calc.calculation_parameters.debye_temperature = 225.0
calc.set_atoms(cl)
data = calc.get_theta_scan(phi=0.0, theta=np.linspace(-90, 89, 180), level='3d5/2', kinetic_energy=50.0,
                           malloc={'NATCLU_M': max(300, len(cl) + 10)})
ds = data.get_last_dset()
np.savez(out_npz, cross_section=np.asarray(ds.cross_section, float), direct_signal=np.asarray(ds.direct_signal, float),
         theta=np.asarray(ds.theta, float), natoms=len(cl))
print('NOFASTMATH_OK', method, len(cl), _gm.__file__)
"""


def main():
    reuse = '--spec-only-reuse' in sys.argv
    env = {
        **os.environ,
        'TMPDIR': str(WORK),
        'PATH': str(ROOT / 'code' / '_venv' / 'bin') + ':' + os.environ.get('PATH', ''),
        'OMP_NUM_THREADS': '1',
        'OPENBLAS_NUM_THREADS': '1',
        'MSSPEC_TREE_ACTION_THREADS': '1',
    }
    phagen_dir = SRC_NF / 'msspec' / 'phagen' / 'fortran'
    spec_dir = SRC_NF / 'msspec' / 'spec' / 'fortran'
    runner_py = NF / 'run_one.py'

    if not reuse:
        if NF.exists():
            shutil.rmtree(NF)
        NF.mkdir(parents=True)
        shutil.copytree(
            SRC_ORIG,
            SRC_NF,
            ignore=shutil.ignore_patterns('build', '*.so', '*.o', '*.mod', '__pycache__'),
        )
        opt = SRC_NF / 'options.mk'
        txt = opt.read_text()
        assert 'GFORTRAN_FFLAGS      = -O2 -ffast-math' in txt
        opt.write_text(txt.replace('GFORTRAN_FFLAGS      = -O2 -ffast-math', 'GFORTRAN_FFLAGS      = -O2'))
        print('Building phagen without -ffast-math...')
        run(['make', 'all', 'BUILDDIR=' + str(phagen_dir / 'build'), 'VERBOSE=1'], phagen_dir, env)
        print('Building spec bindings without -ffast-math...')
        run(['make', 'all', 'BUILDDIR=' + str(spec_dir / 'build'), 'VERBOSE=1'], spec_dir, env)
        runner_py.write_text(RUNNER_CODE)
        for m in ('lu', 'gmres'):
            out_npz = NF / ('Ag_d15_%s_nofast.npz' % m)
            r = run([PY, str(runner_py), str(SRC_NF), m, str(out_npz), str(NF / ('calc_' + m))], ROOT, env)
            print(r.stdout.strip().splitlines()[-1])

    # Spec-only pass: restore original libphagen.so so T-matrices are bit-identical and only spec solver has -O2
    shutil.copy2(SRC_ORIG / 'msspec' / 'phagen' / 'fortran' / 'libphagen.so', phagen_dir / 'libphagen.so')
    for m in ('lu', 'gmres'):
        out_npz = NF / ('Ag_d15_%s_spec_nofast.npz' % m)
        r = run([PY, str(runner_py), str(SRC_NF), m, str(out_npz), str(NF / ('calc_spec_' + m))], ROOT, env)
        print(r.stdout.strip().splitlines()[-1])

    def e2(a, b):
        return float(np.linalg.norm(a - b) / np.linalg.norm(b) * 100.0)

    I_lu_f = np.load(ROOT / 'runs' / 'b1' / 'Ag_d15_lu_t8_r0.npz')['cross_section']
    I_g_f = np.load(ROOT / 'runs' / 'b1' / 'Ag_d15_gmres_t8_r0.npz')['cross_section']
    I_lu_nf = np.load(NF / 'Ag_d15_lu_nofast.npz')['cross_section']
    I_g_nf = np.load(NF / 'Ag_d15_gmres_nofast.npz')['cross_section']
    I_lu_snf = np.load(NF / 'Ag_d15_lu_spec_nofast.npz')['cross_section']
    I_g_snf = np.load(NF / 'Ag_d15_gmres_spec_nofast.npz')['cross_section']

    row = dict(
        natoms=54,
        ke=50.0,
        eps2_gmres_vs_lu_fast_pct=f'{e2(I_g_f, I_lu_f):.6f}',
        eps2_gmres_vs_lu_nofast_pct=f'{e2(I_g_nf, I_lu_nf):.6f}',
        eps2_lu_nofast_vs_fast_pct=f'{e2(I_lu_nf, I_lu_f):.6e}',
        eps2_gmres_nofast_vs_fast_pct=f'{e2(I_g_nf, I_g_f):.6e}',
        eps2_spec_gmres_vs_lu_nofast_pct=f'{e2(I_g_snf, I_lu_snf):.6f}',
        eps2_spec_lu_nofast_vs_fast_pct=f'{e2(I_lu_snf, I_lu_f):.6e}',
        eps2_spec_gmres_nofast_vs_fast_pct=f'{e2(I_g_snf, I_g_f):.6e}',
    )
    print('FASTMATH_CHECK:', row)
    out_csv = ROOT / 'analysis' / 'out' / 'fastmath_check.csv'
    with open(out_csv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(row.keys()))
        w.writeheader()
        w.writerow(row)
    print('wrote', out_csv)


if __name__ == '__main__':
    main()
