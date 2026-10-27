# Pressure-ghost nonequilibrium diagnostic

On the archived oblique channel, test a targeted, research-only change to the
outside-wall pressure ghosts. Keep the previous signed-distance velocity ratio,
pressure targets, fractional interpolation, all cap-first links, collision,
other pressure ghosts, and initial states. Write the ghost distribution as
`eq(ghost_density, wall_extrapolated_velocity) + beta * (adjacent - eq(adjacent_density, adjacent_velocity))`,
using beta in {0, 0.5, 1} only at outside-wall ghosts; beta is 1 for all other
ghosts. Beta 1 reproduces the earlier wall-aware update. Scaling this residual
changes stress and is an exploratory closure, not a validated wall condition.

Use the saved oblique N=8 original-step and N=16 1x, 2x and 4x cases, checking
the four z planes for exact mask, source, node, fraction and initial-state
invariance. Check finite positive populations and Mach <=0.15 every step; stop
on the first violation. Save first, preceding and terminal populations and a
complete per-step port/collision ledger. Independently reconstruct the first
and terminal step in full 3D, wall geometry, ghost pressure and wall velocity,
and the last ledger entry. Compare beta-1 endpoints against the archived
wall-aware run, including the known N=16 first Mach crossings. Require step
population discrepancy <=1e-12, wall velocity <=1e-9 lattice units, ghost
pressure discrepancy <=1e-4 Pa, and ledger relative residual <=1e-8.

For each beta, report velocity <=5%, pressure <=10%, each flow <=10%, transverse
velocity <=1%, positive populations and Mach <=0.15 for all four runs; require
N=16 successive velocity changes <=2% and nonincreasing. These are the
previous frozen gates, not new clinical criteria. N=32 has no outside ghosts,
so this treatment is a no-op and its existing pressure failures stay open. If
any beta passes the oblique stage, retest it on the nine previously passed
aligned phase/timestep cases with those same frozen gates before considering a
candidate; otherwise do not present it as a fix. This is reused development
data, not an independent holdout, and this stage cannot establish general
boundary accuracy, GPU or clinical validation.

Use one BLAS thread, at most 2 GiB RSS and 180 s per process, and retain code,
source hashes, results, logs and compressed states in at most 12 MiB, with at
least 8 MiB free in the workspace. Assemble temporarily in tmpfs.
