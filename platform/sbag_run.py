"""B4: Sb 4d azimuthal PED of Sb on Ag(111) at 45 eV, set-up of the MsSpec Spectroscopy Masterclass Activity02
(references/masterclass/SbAg_masterclass.py; experiment H. Cruguel et al., Phys. Rev. B 55, R16061 (1997)).
python platform/sbag_run.py <site> <method> <out.npz> [tol]
site: c = Sb substituting a surface Ag atom (masterclass model); b = Sb substituting a second-layer Ag atom;
      a = Sb adatom in the fcc hollow above the surface (height h = bulk interlayer spacing).
method: lu | gmres | nopre | seriesN | rho"""
import sys, json, resource, time
from pathlib import Path
import numpy as np
_s, _h = resource.getrlimit(resource.RLIMIT_STACK)
if _s != _h:
    resource.setrlimit(resource.RLIMIT_STACK, (_h, _h))
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'code' / 'msspec_gmres' / 'src'))
from ase import Atom
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index, cut_plane

def cluster(site):
    Ag = bulk('Ag', cubic=True)
    Ag.rotate((1, 1, 1), (0, 0, 1), rotate_cell=True)
    Ag.rotate(15, 'z', rotate_cell=True)
    if site in ('c', 'a'):
        cl = hemispherical_cluster(Ag, diameter=20, emitter_plane=0)
        cl = cut_plane(cl, z=-4.8)
    else:  # b: emitter one plane deeper, same three-plane depth below it plus the surface plane
        cl = hemispherical_cluster(Ag, diameter=20, emitter_plane=1)
        cl = cut_plane(cl, z=-4.8)
    if site in ('c', 'b'):
        cl.emitter = get_atom_index(cl, 0, 0, 0)
        cl[cl.emitter].symbol = 'Sb'
        return cl
    # a: fcc hollow = above a third-plane atom, close to the centre; height of the bulk spacing
    z = np.round(cl.positions[:, 2], 3); planes = sorted(set(z))[::-1]
    dz = planes[0] - planes[1]
    third = np.where(z == planes[2])[0]
    j = third[np.argmin(np.linalg.norm(cl.positions[third, :2], axis=1))]
    cl.append(Atom('Sb', (cl.positions[j, 0], cl.positions[j, 1], planes[0] + dz)))
    cl.translate(-cl.positions[-1])
    cl.emitter = len(cl) - 1
    return cl

site, method, out = sys.argv[1], sys.argv[2], sys.argv[3]
tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-2
theta = float(sys.argv[5]) if len(sys.argv) > 5 else 40.0   # masterclass: 40 deg (external)
cl = cluster(site)
cl.absorber = int(cl.emitter)   # this MsSpec version reads .absorber (the masterclass version uses .emitter)
folder = str(ROOT / 'platform' / 'work' / 'sbag' / Path(out).stem)
if method == 'rho':
    calc = MSSPEC(spectroscopy='EIG', algorithm='power', folder=folder, txt=None)
    calc.set_atoms(cl); calc.get_eigen_values(kinetic_energy=45)
    rho = float((Path(calc.tmp_folder) / 'output' / 'results.dat').read_text().split()[1])
    print(json.dumps({'site': site, 'natoms': len(cl), 'rho': rho})); sys.exit()
alg = {'lu': 'inversion', 'gmres': 'gmres', 'nopre': 'gmres'}.get(method, 'expansion')
calc = MSSPEC(spectroscopy='PED', algorithm=alg, folder=folder, txt=None)
if alg == 'gmres':
    calc.calculation_parameters.set_parameter('linear_solver_tolerance', tol)
    calc.calculation_parameters.set_parameter('linear_solver_max_iterations', 67)
    calc.calculation_parameters.set_parameter('linear_solver_restart', 6)
if alg == 'expansion':
    calc.calculation_parameters.scattering_order = int(method[6:])
    calc.spec_parameters.calc_npath = 0
# Thermal vibrations as in every other set (Debye model, Debye-Waller factor on the outgoing amplitude, IDWSPH = 0):
# room temperature and the Debye temperature of Ag; added 2026-12-04 (the first Sb/Ag runs had no damping).
calc.calculation_parameters.use_debye_model = True
calc.calculation_parameters.vibrational_damping = 'debye_waller'
calc.calculation_parameters.temperature = 300.0
calc.calculation_parameters.debye_temperature = 225.0
calc.set_atoms(cl)
calc.source_parameters.theta = 0
calc.source_parameters.phi = 0
calc.detector_parameters.angular_acceptance = 1
calc.detector_parameters.average_sampling = 'low'
calc.muffintin_parameters.interstitial_potential = 0
data = calc.get_phi_scan(level='4d', theta=theta, phi=np.linspace(0, 240, 121), kinetic_energy=45)
ds = data[0]
np.savez(out, cross_section=np.asarray(ds.cross_section, float), phi=np.asarray(ds.phi, float), natoms=len(cl))
print('SBAG_RUN site %s method %s natoms %d' % (site, method, len(cl)))
