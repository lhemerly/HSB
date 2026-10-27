# Manufactured pressure-ghost velocity diagnostic

The prior pressure-center oracle did not explain the oblique velocity failure,
and suppressing outside-wall nonequilibrium stress did not resolve accuracy.
Test whether the velocity assigned at pressure ghosts is a sufficient source
of error on the existing oblique manufactured channel. This is an oracle: the
exact transient velocity is unknown in a general flow and prescribing it at a
pressure boundary can overspecify the physical problem. It must never be
promoted as a generic pressure condition or clinical solver.

Use archived N=8 original-step and N=16 1x, 2x, and 4x cases. Compare unchanged
fractional-pressure ghosts (copy adjacent velocity) with an oracle prescribing
the known analytical transient axial velocity at every pressure-ghost center.
For ghost transverse coordinates outside [0,H], use the odd reflected solution
about the nearest wall; assert all reflected coordinates are within [0,H]. The
oracle refers to the new step time `(step * dt)` and converts m/s to lattice
units. Preserve cap pressure targets and fractional interpolation, all source
links, the copied nonequilibrium part, collision, initial state, and numerical
constants. Linear interpolation of two exact velocities across a wall need
not be exactly zero for a curved profile; report that proxy rather than
pretending it is an exact no-slip discretization.

Require exact z-invariance of the four saved planes, every-step finite positive
populations and Mach <=0.15, and independently audit the first and terminal
steps in full 3D, the oracle time/profile/units, pressure interpolation, last
ledger and total mass balance. Compare unchanged endpoints to archived f64
runs. Report all previous oblique limits unchanged: velocity <=5%, pressure
<=10%, each cap flow <=10%, transverse <=1%, mass residual <=1e-8, and N=16
successive velocity differences <=2% and nonincreasing. Separately compare
oracle against unchanged error; never treat passing as a general boundary
validation. If the oracle stage passes, extend the same test to N=32 and the
aligned phase fixtures before drawing broader conclusions; otherwise do not run
those follow-ups solely to seek a pass. The original failed gates remain failed.

Save code snapshots, first/preceding/terminal populations, complete ledgers,
inputs' hashes, logs and audits. Use <=180 s and 2 GiB RSS per process, one
BLAS thread, <=10 MiB retained output, and at least 8 MiB free on the workspace;
assemble temporarily in tmpfs. This reuses development cases and does not
validate anatomy, GPU performance, patient behavior or clinical use.
