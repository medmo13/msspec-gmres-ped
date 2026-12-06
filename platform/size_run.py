"""One PED calculation of the size series (B1) in this process. Timed from outside with /usr/bin/time -v.
python platform/size_run.py elem a emitter_plane diameter ke level method out.npz [tol cap restart]
method: lu | gmres | nopre | seriesN. Same calculator set-up as code/runners/worker.py (lmax 8 imposed,
Debye model, debye_waller damping)."""
import sys, json, resource, time
from pathlib import Path
import numpy as np
_s, _h = resource.getrlimit(resource.RLIMIT_STACK)
if _s != _h:
    resource.setrlimit(resource.RLIMIT_STACK, (_h, _h))
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'platform'))
from size_cluster import build
from msspec.calculator import MSSPEC
elem, a, ep, d, ke, level, method, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6], sys.argv[7], sys.argv[8]
tol, cap, restart = (float(sys.argv[9]), int(sys.argv[10]), int(sys.argv[11])) if len(sys.argv) > 9 else (1e-2, 67, 6)
DEBYE = {'Ag': 225.0, 'Cu': 343.0, 'Ir': 420.0}
cl = build(elem, a, d, ep)
folder = str(ROOT / 'platform' / 'work' / 'size' / Path(out).stem)
if method == 'lu':
    calc = MSSPEC(spectroscopy='PED', algorithm='inversion', folder=folder, txt=None)
elif method in ('gmres', 'nopre'):
    calc = MSSPEC(spectroscopy='PED', algorithm='gmres', folder=folder, txt=None)
    calc.calculation_parameters.set_parameter('linear_solver_tolerance', tol)
    calc.calculation_parameters.set_parameter('linear_solver_max_iterations', cap)
    calc.calculation_parameters.set_parameter('linear_solver_restart', restart)
elif method.startswith('series'):
    calc = MSSPEC(spectroscopy='PED', algorithm='expansion', folder=folder, txt=None)
    calc.calculation_parameters.scattering_order = int(method[6:])
    calc.spec_parameters.calc_npath = 0
calc.tmatrix_parameters.lmax_mode = 'imposed'
calc.tmatrix_parameters.lmaxt = 8
calc.calculation_parameters.use_debye_model = True
calc.calculation_parameters.vibrational_damping = 'debye_waller'
calc.calculation_parameters.temperature = 300.0
calc.calculation_parameters.debye_temperature = DEBYE[elem]
calc.set_atoms(cl)
data = calc.get_theta_scan(phi=0.0, theta=np.linspace(-90, 89, 180), level=level, kinetic_energy=ke,
                           malloc={'NATCLU_M': max(300, len(cl) + 10)})
ds = data.get_last_dset()
np.savez(out, cross_section=np.asarray(ds.cross_section, float), direct_signal=np.asarray(ds.direct_signal, float),
         theta=np.asarray(ds.theta, float), natoms=len(cl))
print('SIZE_RUN natoms %d method %s' % (len(cl), method))
