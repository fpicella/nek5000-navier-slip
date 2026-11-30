# Automated tests

```bash
export NEK5000=/path/to/Nek5000          # git clone; core/subs1.f is patched (idempotent)
(cd $NEK5000/tools && ./maketools genmap gencon)
python3 tests/run_tests.py --quick       # level 0, seconds, no compiler needed
python3 tests/run_tests.py               # levels 0 and 1, about 10 minutes on 4 cores
python3 tests/run_tests.py --full        # also level 2, about 10 more minutes
```

| level | what is checked |
|---|---|
| 0 | the copies of `navier_slip.f` and `apply_robin_patch.py` in `cylinder2d/` and `nekstab_cylinder/` equal those in `src/`; the patch applies to the unmodified `core/subs1.f` of `$NEK5000` and is idempotent; `verification/plot_verif.py` reproduces `verification/verif_results.txt` from the shipped data |
| 1 | `verif.usr` is built at N = 7 and 9 and six exact-solution cases are run on the annulus: Stokes flow with slip (Kn = 0.1) and shear-free walls, the circular slip Couette flow at Kn = 1 and 0.03 (curvature term, torque), and the decaying mode at two time steps (decay rate, second-order accuracy of BDF2). Each error must lie within a factor 2 of the value in `verification/data/` and below a fixed bound |
| 2 | the 2D cylinder of `cylinder2d/` (Re = 20, Kn = 0.1) reaches Cd = 1.9201 ± 1e−4 |

`NPROCS` (default 4) sets the number of concurrent runs in level 1 and the MPI ranks of level 2;
keep it at or below the number of physical cores. Levels 0 and 1 run on every push in GitHub
Actions (`.github/workflows/tests.yml`, Ubuntu 22.04, gfortran, Open MPI, Nek5000 commit ff73775).
Level 1 writes to `verification/build_N*/` and `verification/runs/`, level 2 to `cylinder2d/`;
all are ignored by git.
