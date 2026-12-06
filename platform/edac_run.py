"""EDAC baseline for the solver comparison (plan step P3b, CPC_REVIEW_AND_PLAN.md S3).
Runs EDAC (F. J. Garcia de Abajo, M. A. Van Hove, C. S. Fadley, Phys. Rev. B 63, 075404 (2001)) on the same
Ag(001) hemispherical clusters as the B1 size series (platform/size_cluster.py, emitter at the origin), Ag 3d,
50 eV, lmax 8, Debye model (300 K, Debye temperature 225 K), polar scan theta 0..89 deg at phi 0 and 180 deg.
Each EDAC solver ('exact' inversion, the 'recursion' method, 'Jacobi', 'Gauss' (Gauss-Seidel)) is compared with
EDAC's own exact inversion on the same input, so that differences between the EDAC and MsSpec physical models
do not enter the comparison of solvers.
python platform/edac_run.py <diameter> <method> <n_iter> <out.npz>
Binary: EDAC_BIN (default the copy compiled in MsSpec_SE_fast/review/work/edac/edac_fast, g++ -O2, one thread).
Timed end to end with /usr/bin/time -v (process start to output written); writes <out>.json with wall and RSS."""
import json, os, re, subprocess, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'platform'))
from size_cluster import build
BIN = os.environ.get('EDAC_BIN', '/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/edac/edac_fast')
d, method, n, out = float(sys.argv[1]), sys.argv[2], int(sys.argv[3]), Path(sys.argv[4])
work = ROOT / 'platform' / 'work' / 'edac' / out.stem
work.mkdir(parents=True, exist_ok=True)
print('work folder', work)
cl = build('Ag', 4.09, d, 2)
X = cl.positions; i0 = cl.absorber; assert np.linalg.norm(X[i0]) < 1e-6
X = np.vstack([X[i0:i0 + 1], np.delete(X, i0, axis=0)])
ms = work / 'in.ms'
lines = ['verbose off', 'cluster surface off', 'cluster reference-point l(A) 0 0 0', 'cluster Rmax l(A) 60']
lines += ['add cluster atom Ag l(A) %.6f %.6f %.6f' % tuple(x) for x in X]
lines += ['cluster natoms %d' % len(X), 'emitters 1 l(A)', '       0 0 0 0', 'initial state 3d', 'polarization LPx',
          'movable cluster', 'beta 45', 'emission energy E(eV) 50 50 1', 'emission angle theta 0 89 90',
          'emission angle phi 0 180 2', 'lmax 8', 'iteration %s' % method, 'orders 1 %d' % n, 'muffin-tin',
          'temperature 300 225', 'emission angle window 0', 'scan pd %s' % (work / 'scan.out'), 'end']
ms.write_text('\n'.join(lines) + '\n')
r = subprocess.run(['/usr/bin/time', '-v', BIN, str(ms)], cwd=work, capture_output=True, text=True,
                   env={**os.environ, 'TMPDIR': str(ROOT / 'platform' / 'work'), 'OMP_NUM_THREADS': '1'})
(work / 'run.log').write_text(r.stdout + '\n' + r.stderr)
wall = re.search(r'Elapsed \(wall clock\) time .*?: (?:(\d+):)?(\d+):([\d.]+)', r.stderr)
wall_s = (int(wall.group(1) or 0) * 3600 + int(wall.group(2)) * 60 + float(wall.group(3))) if wall else None
rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', r.stderr)
v = np.array([[float(t) for t in l.split()] for l in (work / 'scan.out').read_text().splitlines()
              if re.match(r'^\s*[\d.]+\s+[\d.]+\s+(?:[-\d.eE+]+|[-+]?inf|[-+]?nan)\s*$', l, re.I)])
theta = np.where(v[:, 1] < 90, v[:, 0], -v[:, 0]); o = np.argsort(theta, kind='stable')
theta, I = theta[o], v[o, 2]
keep = np.r_[True, np.diff(theta) != 0]      # theta = 0 appears at phi 0 and 180
np.savez(out, theta=theta[keep], cross_section=I[keep], natoms=len(X))
row = dict(diameter=d, natoms=len(X), method=method, n_iter=n, rc=r.returncode, wall_s=wall_s,
           rss_mib=int(rss.group(1)) / 1024 if rss else None, n_dir=int(keep.sum()), binary=BIN)
Path(str(out) + '.json').write_text(json.dumps(row))
print(json.dumps(row))
