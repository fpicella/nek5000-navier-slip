# Navier slip in nekStab: the cylinder tutorial with a slipping wall

The nekStab cylinder tutorial (Re = 100, mesh `1cyl`, 1996 elements, N = 5) with a Navier slip length on
the cylinder. The same three steps as the original tutorial run unchanged: Newton base flow, leading
eigenvalues of the linearised operator, and DNS. nekStab's linearised and adjoint solvers use the same
velocity operator as the DNS, so base flow and perturbations obey the same Navier condition.

The slip length is λ = Kn·a, with a = D/2 = 0.5; `userParam16` in `1cyl.par` sets Kn
(Kn > 0 slip, Kn = 0 no slip, Kn < 0 shear free).

## Files

| file | content |
|---|---|
| `navier_slip.f` | the slip module (same as for plain Nek5000), included at the end of `1cyl.usr` |
| `apply_robin_patch.py` | adds the implicit Robin term to `core/subs1.f` of the Nek5000 used by nekStab (about 30 lines, idempotent) |
| `1cyl.usr` | the tutorial's user file; lines marked `slip`: `usrdat2` turns the cylinder faces into `shl`, `usrdat3` sets the Robin coefficient, `userbc` imposes zero traction, `slip_report` prints Cd, Cl and the Navier residual |
| `1cyl.par` | `stressFormulation = yes`, `userParam16 = Kn` |
| `SIZE` | `lx1m = lx1` (stress formulation), `maxobj = 2` |
| `reference_kn0.2_modes.png` | base-flow vorticity and leading direct mode at Kn = 0.2 |

## Use

Tested with nekStab commit 1087559 (July 2026) on Nek5000 commit ff73775 (August 2026).


1. Patch the Nek5000 that nekStab compiles against, once:
   `python3 apply_robin_patch.py $NEK_SOURCE_ROOT/core/subs1.f`.
2. Copy into this folder, from `nekStab/tutorials/cylinder/`, the mesh `1cyl.re2`, `1cyl.ma2` and the seed
   field `BFRe40_1cyl0.f00001`.
3. Compile with nekStab's usual build (`makeneks 1cyl`, or `mks 1cyl`).
4. Run the three steps by editing `userParam01` and `startFrom` in `1cyl.par`:
   - `userParam01 = 2`, `startFrom = BFRe40_1cyl0.f00001`: Newton base flow, written to `BF_1cyl0.f00001`;
   - `userParam01 = 3.1`, `startFrom = BF_1cyl0.f00001`: leading eigenvalues, in `Spectre_NSd.dat`;
   - `userParam01 = 0`, `endTime = 500`: DNS.

## Reference results (Re = 100, leading eigenvalue σ + iω)

| case | σ | ω | St = ω/2π |
|---|---|---|---|
| original tutorial, no slip (Laplacian form) | 0.127548 | 0.744723 | 0.11853 |
| this case, Kn = 0 (no slip, stress formulation) | 0.127544 | 0.744706 | 0.11852 |
| this case, Kn = 0.2 | 0.078127 | 1.033703 | 0.16452 |

At Kn = 0 the difference with the Laplacian-form tutorial, 4 × 10⁻⁵, comes from the traction-free outflow
of the stress formulation. At Kn = 0.2 slip lowers the growth rate by 39 % and raises the frequency by 39 %.
