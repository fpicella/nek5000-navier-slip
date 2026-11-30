#!/usr/bin/env python3
"""run_tests.py [--quick | --full] -- automated tests of nek5000-navier-slip.

Level 0 (always, no Nek5000 needed, a few seconds):
  - the slip module and patch script in cylinder2d/ and nekstab_cylinder/ are
    the same files as in src/;
  - the Robin patch applies to a pristine core/subs1.f and is idempotent
    (only if NEK5000 is set);
  - the shipped verification data reproduce verif_results.txt.
Level 1 (default; needs NEK5000, gfortran, MPI; about 10 minutes on 4 cores):
  builds verif.usr at N = 7 and N = 9 against $NEK5000 (patched in place,
  idempotent) and runs six cases of the exact-solution suite on the annulus:
    p1_kn0.1_N7, p1_kn-1_N7   Stokes, slip and shear-free walls (force on the wall)
    c3_kn1_N7, c3_kn0.03_N7   circular slip Couette (curvature term, torque)
    t2_bdf2_dt2, t2_bdf2_dt3  decaying mode: decay rate and second-order time accuracy
  Each error must be within a factor 2 of the shipped value in verification/data
  and below an absolute bound.
Level 2 (--full; about 10 more minutes on 4 cores): the 2D cylinder of
  cylinder2d/ (Re = 20, Kn = 0.1) must reach Cd = 1.9201 +- 1e-4, the value
  behind the comparison with Legendre, Lauga & Magnaudet (2009, fig. 2a).

NPROCS (default 4) sets the number of concurrent serial runs in level 1 and the
MPI ranks of level 2; it must not exceed the physical cores unless Open MPI is
told to oversubscribe.  Exit status 0 if all tests pass.  NEK5000 must point to a Nek5000 tree with
bin/genmap and bin/gencon built (cd tools && ./maketools genmap gencon).
"""
import os, sys, shutil, subprocess, filecmp, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
VER = os.path.join(ROOT, 'verification')
NP = int(os.environ.get('NPROCS', '4'))
COLS = ('case N nel Kn dt nsteps err_inf err_L2 err_wall relQ res_navier '
        'sigma sigma_exact').split()

# run name -> {column: absolute upper bound}; the shipped value times 2 is the
# other bound.  Columns as in verif_summary.dat (see verif.usr).
CASES = {
    'p1_kn0.1_N7': {'err_inf': 3e-5, 'err_wall': 1.5e-5, 'relQ': 4e-5, 'res_navier': 2e-4},
    'p1_kn-1_N7':  {'err_inf': 1.2e-5, 'err_wall': 1.2e-5, 'relQ': 1.2e-4, 'res_navier': 4e-4},
    'c3_kn1_N7':   {'err_inf': 5e-8, 'err_wall': 3e-8},
    'c3_kn0.03_N7': {'err_inf': 1.5e-7, 'err_wall': 1e-8},
    't2_bdf2_dt2': {'err_inf': 5e-6},
    't2_bdf2_dt3': {'err_inf': 1.2e-6},
}

failures = []
def check(ok, msg):
    print(('  PASS  ' if ok else '  FAIL  ') + msg)
    if not ok:
        failures.append(msg)

def summary(path):
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
    return dict(zip(COLS, map(float, rows[-1])))

def level0(nek):
    print('Level 0: files, patch, shipped data')
    for d in ('cylinder2d', 'nekstab_cylinder'):
        for f in ('navier_slip.f', 'apply_robin_patch.py'):
            p = os.path.join(ROOT, d, f)
            check(os.path.exists(p) and filecmp.cmp(p, os.path.join(ROOT, 'src', f), shallow=False),
                  '%s/%s identical to src/%s' % (d, f, f))
    if nek:
        tmp = tempfile.mkdtemp()
        sub = os.path.join(tmp, 'subs1.f')
        r = subprocess.run(['git', '-C', nek, 'show', 'HEAD:core/subs1.f'],
                           capture_output=True, text=True)
        if r.returncode == 0:
            open(sub, 'w').write(r.stdout)
            patch = [sys.executable, os.path.join(ROOT, 'src', 'apply_robin_patch.py'), sub]
            out1 = subprocess.run(patch, capture_output=True, text=True).stdout
            s1 = open(sub).read()
            out2 = subprocess.run(patch, capture_output=True, text=True).stdout
            check('patched' in out1 and s1.count('subroutine axhm_robin') == 1,
                  'patch applies to pristine core/subs1.f')
            check('already patched' in out2 and open(sub).read() == s1, 'patch is idempotent')
        else:
            print('  SKIP  patch test ($NEK5000 is not a git clone)')
        shutil.rmtree(tmp)
    tmp = tempfile.mkdtemp()
    shutil.copy(os.path.join(VER, 'plot_verif.py'), tmp)
    r = subprocess.run([sys.executable, 'plot_verif.py', os.path.join(VER, 'data')],
                       cwd=tmp, capture_output=True, text=True,
                       env=dict(os.environ, MPLBACKEND='Agg'))
    new = os.path.join(tmp, 'verif_results.txt')
    # the shipped table predates the p1tight_* runs: drop their block (7 lines)
    lines = open(new).read().split('\n') if os.path.exists(new) else []
    i = next((k for k, l in enumerate(lines) if l.startswith('case 1 with solver tol')), None)
    if i is not None:
        del lines[i:i + 7]
    check(r.returncode == 0 and
          '\n'.join(lines) == open(os.path.join(VER, 'verif_results.txt')).read(),
          'plot_verif.py reproduces verif_results.txt from verification/data')
    shutil.rmtree(tmp)

def level1(nek):
    print('Level 1: exact solutions on the annulus (N = 7, 9)')
    env = dict(os.environ, NEK5000=nek)
    for N in (7, 9):
        r = subprocess.run([os.path.join(VER, 'build_verif.sh'), str(N)], env=env,
                           capture_output=True, text=True)
        check(r.returncode == 0, 'build verif.usr at N = %d' % N)
        if r.returncode:
            print(r.stdout[-2000:], r.stderr[-2000:]); return
    subprocess.run([sys.executable, os.path.join(VER, 'make_runs.py')] + list(CASES),
                   env=env, check=True)
    jobs = [l for l in open(os.path.join(VER, 'jobs.txt')) if l.strip()]
    assert len(jobs) == len(CASES), 'make_runs.py set up %d runs' % len(jobs)
    # all runs are serial: NP of them at a time
    subprocess.run(['xargs', '-P', str(NP), '-I{}', 'bash', '-c', '{}'],
                   input=''.join(jobs), text=True)
    got = {}
    for name, bounds in CASES.items():
        p = os.path.join(VER, 'runs', name, 'verif_summary.dat')
        if not os.path.exists(p):
            check(False, '%s: no verif_summary.dat (see runs/%s/run.log)' % (name, name))
            continue
        new, ref = summary(p), summary(os.path.join(VER, 'data', name, 'verif_summary.dat'))
        got[name] = new
        for col, bound in bounds.items():
            ok = new[col] <= min(bound, 2*ref[col]) or new[col] < 1e-12
            check(ok, '%-13s %-10s = %.3e (shipped %.3e, bound %.1e)'
                  % (name, col, new[col], ref[col], bound))
    if 't2_bdf2_dt2' in got and 't2_bdf2_dt3' in got:
        a, b = got['t2_bdf2_dt2'], got['t2_bdf2_dt3']
        order = __import__('math').log2(a['err_inf']/b['err_inf'])
        check(1.8 < order < 2.2, 'BDF2 observed order %.3f' % order)
        check(abs(b['sigma']/b['sigma_exact'] - 1) < 1e-4,
              'decay rate sigma = %.6f (exact %.6f)' % (b['sigma'], b['sigma_exact']))

def level2(nek):
    print('Level 2: 2D cylinder, Re = 20, Kn = 0.1')
    cyl = os.path.join(ROOT, 'cylinder2d')
    r = subprocess.run([os.path.join(cyl, 'build.sh'), nek], capture_output=True, text=True)
    check(r.returncode == 0, 'build cylinder2d')
    if r.returncode:
        print(r.stdout[-2000:]); return
    subprocess.run([os.path.join(cyl, 'run.sh'), str(NP)])
    if not os.path.exists(os.path.join(cyl, 'cyl_drag.dat')):
        check(False, 'cylinder run produced no cyl_drag.dat (see cylinder2d/logfile)')
        return
    rows = [l.split() for l in open(os.path.join(cyl, 'cyl_drag.dat'))
            if l.strip() and not l.startswith('#')]
    cd = float(rows[-1][2])
    check(abs(cd - 1.9201) < 1e-4, 'Cd = %.5f (expected 1.9201)' % cd)

if __name__ == '__main__':
    quick, full = '--quick' in sys.argv, '--full' in sys.argv
    nek = os.environ.get('NEK5000')
    nek = os.path.abspath(nek) if nek else None
    level0(nek)
    if not quick:
        if not nek:
            sys.exit('set NEK5000=/path/to/Nek5000 (or use --quick)')
        level1(nek)
        if full:
            level2(nek)
    print('\n%s' % ('all tests passed' if not failures else '%d test(s) FAILED' % len(failures)))
    sys.exit(1 if failures else 0)
