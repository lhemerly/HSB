# Local velocity reconstruction at pressure ghosts

The manufactured ghost-velocity experiment reduced timestep sensitivity but
requires an unavailable exact solution. Test a generalizable, research-only
local velocity reconstruction using only current fluid populations and known
planar boundary geometry. Keep cap pressures, fractions, cap-first pull links,
collision, copied nonequilibrium populations and initial state unchanged.

For each pressure ghost, select at most twelve original fluid centers within
3 grid spacings, sorted by squared distance then dense index; require at least
six. Fit all three velocity components by weighted least squares with weight
`1/(1+distance_in_grid_units^2)` in local axial/transverse coordinates. Test
(a) affine fit `[1, delta_s, delta_r]` evaluated at the ghost and (b) the
same affine fit except for ghosts within one grid spacing of either wall,
where the basis is `[d, delta_s*d]`, with d the signed distance from the
nearest wall in grid units. The latter basis enforces zero on that planar wall
but is not a general anatomical boundary method. Require full design rank and
condition number <=1e6; fail rather than change the stencil or regularize.
Check the fit reproduces its basis functions and the wall basis vanishes on
the wall. Preserve stencil indices, coefficients, ranks and conditions.

Run unchanged, affine, and wall-constrained modes on saved oblique N=8 1x and
N=16 1x, 2x and 4x cases. Check finite positive populations and Mach <=0.15
after every step and stop at the first violation. Save first, preceding and
terminal populations and the full port/collision ledger. Independently rebuild
the stencil and fit, reconstruct first and terminal steps in full 3D, verify
ghost pressure and velocity, last ledger, and total mass. Compare unchanged
endpoints to the archived f64 runs. Use the prior frozen gates: velocity <=5%,
pressure <=10%, each cap flow <=10%, transverse <=1%, mass residual <=1e-8,
and N=16 successive velocity differences <=2% and nonincreasing. Retain all
failures. If either reconstruction passes this oblique stage, it must also
pass the earlier N=32 cases and the nine aligned phase/timestep controls before
it can be considered a candidate. Otherwise do not claim a boundary fix.

This is a research-stage 2D-plane reconstruction on reused synthetic data,
not a general 3D or clinical boundary implementation. Use one BLAS thread,
<=180 s and <=2 GiB RSS per process, <=10 MiB retained output, and at least
8 MiB free in the workspace. Assemble in tmpfs and preserve all hashes.
