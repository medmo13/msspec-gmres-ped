"""Errors of the stereographic maps against dense LU (runs/maps_e16, runs/maps_e16_tol3). Writes analysis/out/maps_e16.csv:
eps2 and eps_inf in percent and the Pearson correlation r over all directions, for GMRES after 1 to 3 steps (G1-G3), at tolerance 1e-2
(Gtol2) and 1e-3 (Gtol3), and for the series of order 1 to 3 (S1-S3)."""
import csv, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
from evaluate import metrics
CASES = ['H11', 'H10', 'H08', 'L14', 'H01', 'L22']
SRC = {'G1': ('maps_e16', 'k1_0'), 'G2': ('maps_e16', 'k2_0'), 'G3': ('maps_e16', 'k3_0'), 'Gtol2': ('maps_e16', 'gmres_0'),
       'Gtol3': ('maps_e16_tol3', 'gmres_0'), 'S1': ('maps_e16', 'series1_0'), 'S2': ('maps_e16', 'series2_0'), 'S3': ('maps_e16', 'series3_0')}
rows = []
for c in CASES:
    ref = np.load(ROOT / 'runs/maps_e16' / c / 'lu_0/result.npz')['cross_section']
    for k, (s, m) in SRC.items():
        a = np.load(ROOT / 'runs' / s / c / m / 'result.npz')['cross_section']
        e = metrics(a, ref)
        rows.append(dict(case=c, method=k, n_dir=len(ref), eps2_pct=100 * e['eps_2'], epsinf_pct=100 * e['eps_inf'],
                         pearson=float(np.corrcoef(a, ref)[0, 1])))
with open(ROOT / 'analysis/out/maps_e16.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('wrote', len(rows), 'rows; columns', list(rows[0]))
