"""Hemispherical fcc(001) clusters for the cluster-size series (B1).
build(elem, a, diameter, emitter_plane) -> ASE Atoms with .absorber set, MsSpec's hemispherical_cluster."""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'code' / 'msspec_gmres' / 'src'))
from ase.build import bulk
from msspec.utils import hemispherical_cluster, get_atom_index

def build(elem, a, diameter, emitter_plane):
    prim = bulk(elem, a=a, cubic=True)
    cl = hemispherical_cluster(prim, diameter=diameter, emitter_plane=emitter_plane)
    cl.absorber = get_atom_index(cl, 0, 0, 0)
    return cl

if __name__ == '__main__':
    elem, a, ep = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    for d in map(float, sys.argv[4:]):
        cl = build(elem, a, d, ep)
        print('diameter %.1f A: %d atoms, absorber %d, %d planes' % (d, len(cl), cl.absorber, len(set(round(z, 3) for z in cl.positions[:, 2]))))
