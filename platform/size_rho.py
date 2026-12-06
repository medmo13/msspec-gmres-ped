"""Spectral radius of a size-series cluster: python platform/size_rho.py elem a emitter_plane diameter ke lmax"""
import sys, json, time, tempfile
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'platform'))
from size_cluster import build
from msspec.calculator import MSSPEC
elem, a, ep, d, ke, lmax = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
cl = build(elem, a, d, ep)
folder = str(ROOT / 'platform' / 'work' / 'size' / ('rho_%s_d%g_ke%g_l%d' % (elem, d, ke, lmax)))
calc = MSSPEC(spectroscopy='EIG', algorithm='power', folder=folder, txt=None)
calc.tmatrix_parameters.set_parameter('lmax_mode', 'imposed')
calc.tmatrix_parameters.set_parameter('lmaxt', lmax)
calc.set_atoms(cl)
t0 = time.time(); calc.get_eigen_values(kinetic_energy=ke)
rho = float((Path(calc.tmp_folder) / 'output' / 'results.dat').read_text().split()[1])
print(json.dumps({'elem': elem, 'diameter': d, 'natoms': len(cl), 'ke': ke, 'lmax': lmax, 'rho': rho, 'wall_s': round(time.time() - t0, 1), 'folder': folder}))
