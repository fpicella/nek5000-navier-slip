# Contributing

Contributions, bug reports and questions are welcome.

## Reporting a problem or asking for help

Open an issue at <https://github.com/fpicella/nek5000-navier-slip/issues>. Please give the Nek5000
commit you compiled against (`git -C $NEK5000 log -1 --oneline`), the compiler and MPI library, the
case (`.par`, `SIZE` and, if possible, a reduced `.usr`), and the end of `logfile`. For a
wrong result, say which reference you compare with.

## Proposing a change

1. Fork the repository and create a branch from `main`.
2. Keep the core patch minimal: anything that can live in `src/navier_slip.f` or in the user file
   should not go into `src/apply_robin_patch.py`. The patch must stay idempotent and inactive for
   cases that do not use it.
3. `cylinder2d/` and `nekstab_cylinder/` carry copies of `src/navier_slip.f` and
   `src/apply_robin_patch.py` so that each case is self-contained; edit `src/` and copy the files.
4. Run the tests (see [`tests/README.md`](tests/README.md)): `--quick` at least, and the default
   level for any change to the Fortran sources. If a change alters a reference value, update
   `verification/data/` and say why in the pull request.
5. Open a pull request describing the change and how it was tested.

## Code of conduct

This project follows the [Contributor Covenant](CODE_OF_CONDUCT.md). By taking part you agree to
abide by it.
