"""B1 full run: cluster-size scaling and thread scaling of GMRES (with and without the tree) and dense LU,
Ag(001) hemispherical clusters, Ag 3d5/2 at 50 eV, lmax 8, theta scan -90..89 at phi 0 (platform/size_run.py).
python platform/b1_driver.py [--dry]
- Every job runs in its own process, timed end to end with /usr/bin/time -v (process start to result written).
- Threads are always set explicitly: GMRES/no-tree use OMP_NUM_THREADS = MSSPEC_TREE_ACTION_THREADS = t and
  OPENBLAS_NUM_THREADS = 1; dense LU uses OPENBLAS_NUM_THREADS = t and OMP_NUM_THREADS = 1.
- One untimed warm-up of each method first; then 3 repetitions, each with the job order shuffled (fixed seed).
- Quiet-machine gate: before each job, the CPU busy fraction over 3 s (all cores, from /proc/stat) must be below
  0.10; otherwise wait (logged). Busy fraction and load average are recorded on every row.
- Resumable: a job whose result.npz exists is skipped. Rows go to runs/b1/b1_runs.csv."""
import csv, os, random, re, subprocess, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'runs' / 'b1'
WORK = ROOT / 'platform' / 'work'
PY = str(ROOT / 'code' / '_venv' / 'bin' / 'python')
SIZES = {15: 54, 18: 103, 22: 183, 25: 260, 28: 372, 30: 440, 35: 701, 40: 1053}   # diameter (A): atoms
LU_MAX_D = 28            # dense LU up to 372 atoms (about 14 GiB); 440 atoms would need about 20 GiB
T_SIZE = 8               # threads of the size series
THREADS = [1, 2, 4, 8, 14]
REPS = 3

def jobs():
    js = []
    for d in SIZES:
        js += [(d, 'gmres', T_SIZE), (d, 'nopre', T_SIZE)]
        if d <= LU_MAX_D:
            js.append((d, 'lu', T_SIZE))
    for t in THREADS:
        if t == T_SIZE:
            continue
        js += [(25, 'gmres', t), (35, 'gmres', t), (25, 'lu', t)]
    return js

def env_for(method, t):
    e = dict(os.environ, TMPDIR=str(WORK), PYTHONPATH='')
    for v in ('MSSPEC_TREE_NOPRECOND', 'MSSPEC_TREE_STOP_AFTER', 'MSSPEC_FALLBACK_DENSE', 'MSSPEC_DEBYE_QD'):
        e.pop(v, None)
    if method == 'lu':
        e.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS=str(t))
    else:
        e.update(OMP_NUM_THREADS=str(t), MSSPEC_TREE_ACTION_THREADS=str(t), OPENBLAS_NUM_THREADS='1')
        if method == 'nopre':
            e['MSSPEC_TREE_NOPRECOND'] = '1'
    return e

def cpu_busy(dt=3.0):
    def rd():
        v = list(map(int, open('/proc/stat').readline().split()[1:]))
        return sum(v), v[3] + v[4]
    a, ia = rd(); time.sleep(dt); b, ib = rd()
    return 1.0 - (ib - ia) / max(1, b - a)

def gate(log):
    t0 = time.time()
    while True:
        busy = cpu_busy()
        if busy < 0.10:
            return busy, time.time() - t0
        print('gate: busy %.2f, waiting' % busy, file=log, flush=True)
        time.sleep(30)

def run(d, method, t, tag, log, writer, fcsv):
    name = 'Ag_d%d_%s_t%d_%s' % (d, method, t, tag)
    npz = OUT / (name + '.npz')
    if npz.exists():
        return
    busy, waited = gate(log)
    load0 = os.getloadavg()[0]
    cmd = ['/usr/bin/time', '-v', PY, str(ROOT / 'platform' / 'size_run.py'), 'Ag', '4.09', '2', str(d), '50', '3d5/2',
           method, str(npz)]
    with open(OUT / (name + '.log'), 'w') as fl:
        rc = subprocess.call(cmd, env=env_for(method, t), stdout=fl, stderr=subprocess.STDOUT, cwd=str(ROOT))
    txt = (OUT / (name + '.log')).read_text(errors='replace')
    wall = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', txt)
    rss = re.search(r'Maximum resident set size \(kbytes\): (\d+)', txt)
    steps = re.findall(r'TREE_GMRES iterations,rhs=\s*(\d+)', txt)
    def secs(s):
        p = [float(x) for x in s.split(':')]
        return sum(v * 60 ** i for i, v in enumerate(reversed(p)))
    row = dict(name=name, diameter=d, natoms=SIZES[d], method=method, threads=t, tag=tag, rc=rc,
               wall_s=secs(wall.group(1)) if wall else '', rss_mib=int(rss.group(1)) / 1024 if rss else '',
               gmres_steps_max=max(map(int, steps)) if steps else '', busy_before=round(busy, 3),
               gate_wait_s=round(waited, 1), load_start=load0, load_end=os.getloadavg()[0],
               utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    writer.writerow(row); fcsv.flush()
    print('%s rc=%d wall=%s rss=%s' % (name, rc, row['wall_s'], row['rss_mib']), file=log, flush=True)

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    js = jobs()
    if '--dry' in sys.argv:
        for j in js: print(j)
        print(len(js), 'jobs x', REPS, 'reps + warm-up'); return
    fields = ['name', 'diameter', 'natoms', 'method', 'threads', 'tag', 'rc', 'wall_s', 'rss_mib', 'gmres_steps_max',
              'busy_before', 'gate_wait_s', 'load_start', 'load_end', 'utc']
    path = OUT / 'b1_runs.csv'
    new = not path.exists()
    with open(path, 'a', newline='') as fcsv, open(OUT / 'driver.log', 'a') as log:
        w = csv.DictWriter(fcsv, fieldnames=fields)
        if new:
            w.writeheader()
        print('start %s, %d jobs x %d reps, TMPDIR %s' % (time.strftime('%FT%TZ', time.gmtime()), len(js), REPS, WORK),
              file=log, flush=True)
        for m in ('gmres', 'nopre', 'lu'):            # untimed warm-up of each method (rows tagged warmup)
            run(15, m, T_SIZE, 'warmup', log, w, fcsv)
        rng = random.Random(20261204)
        for r in range(REPS):
            order = js[:]; rng.shuffle(order)
            for d, m, t in order:
                run(d, m, t, 'r%d' % r, log, w, fcsv)
        print('done %s' % time.strftime('%FT%TZ', time.gmtime()), file=log, flush=True)
    (OUT / 'b1.done').touch()

if __name__ == '__main__':
    main()
