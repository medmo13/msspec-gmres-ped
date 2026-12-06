"""Resumable EDAC comparison driver on Ag(001) hemispherical clusters (54, 103, 183, 260 atoms, 50 eV, lmax 8).

Copies any completed d=15 results from runs/edac_test/ into runs/edac/, skips any already-completed
jobs with rc==0, and runs only the remaining targeted jobs sequentially (1 thread):
- d=22 (183 atoms): recursion n=160 (to check consecutive change between n=120 and n=160)
- d=18 (103 atoms): exact inversion (matching the existing d=15 54-atom exact reference)
Writes runs/edac/driver.log and runs/edac/done on completion.
"""
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = str(ROOT / 'code' / '_venv' / 'bin' / 'python')
RUNNER = str(ROOT / 'platform' / 'edac_run.py')
TEST_DIR = ROOT / 'runs' / 'edac_test'
OUT_DIR = ROOT / 'runs' / 'edac'
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG = OUT_DIR / 'driver.log'
DONE = OUT_DIR / 'done'


def log(msg):
    line = '[%s] %s' % (time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), msg)
    print(line, flush=True)
    with open(LOG, 'a') as fh:
        fh.write(line + '\n')


def main():
    if DONE.exists():
        DONE.unlink()

    if TEST_DIR.exists():
        for src in sorted(TEST_DIR.glob('Ag_d15_*.npz*')):
            dst = OUT_DIR / src.name
            if not dst.exists():
                shutil.copy2(src, dst)

    jobs = [
        (22, 'recursion', 160),
        (18, 'exact', 1),
    ]

    env = {**os.environ, 'TMPDIR': str(ROOT / 'platform' / 'work'), 'OMP_NUM_THREADS': '1'}
    for d, method, n in jobs:
        stem = 'Ag_d%d_exact' % d if method == 'exact' else 'Ag_d%d_%s_n%d' % (d, method, n)
        npz = OUT_DIR / (stem + '.npz')
        jsn = OUT_DIR / (stem + '.npz.json')
        if npz.exists() and jsn.exists():
            try:
                if json.loads(jsn.read_text()).get('rc') == 0:
                    continue
            except Exception:
                pass
        log('START %s' % stem)
        r = subprocess.run([PY, RUNNER, str(d), method, str(n), str(npz)], env=env, capture_output=True, text=True)
        if r.returncode != 0:
            log('FAIL %s rc=%d stderr=%s' % (stem, r.returncode, r.stderr[-500:]))
            sys.exit(r.returncode)
        meta = json.loads(jsn.read_text())
        log('OK %s wall=%.2fs rss=%.1fMiB' % (stem, meta['wall_s'], meta['rss_mib']))

    DONE.write_text('done %s\n' % time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    log('ALL DONE')


if __name__ == '__main__':
    main()
