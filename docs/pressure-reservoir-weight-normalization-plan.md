# Rounded-weight collision mass diagnostic

Predeclare this follow-up after observing cumulative collision mass gain in the
saved f64 channel/reservoir trajectories. The f32 lattice weights have a
positive sum offset, and the implemented equilibrium uses those rounded
weights. At zero velocity the collision equilibrium sum implies an approximate
per-node mass increment omega*(sum(weights)-1)*rho_lattice. This is a numerical
source, separately recorded in the conservation ledger; collision-adjusted
balance alone does not demonstrate source-free mass conservation.

Use the same separate f64 implementation, input populations, gauge,
parameters, f32-rounded relaxation and pressure target conversions as the
previous precision diagnostic, but normalize all stored f32 weights by their
f64 sum. Translate the centered seed by old_weight minus normalized_weight so
that every initial physical population is unchanged. Keep the same three N=16
cases and compare all common 363-step physical times and four frozen phases to
the archived f64 histories. Record per-step collision mass and closed-system
mass residual, final pressure, both flows, total collision source, raw final
populations, hashes, resource use and failures. Require initial physical
population difference <=1e-15, relative cumulative collision change <=1e-10
of initial total mass, per-step collision-adjusted mass residual <=1e-9,
positive finite populations and volume, Mach <=0.15. Report signed pressure
sensitivity and compare without changing the original failed criterion. Do not
claim the source is the sole cause from a correlation; changing weights also
changes equilibrium moments and boundary reconstruction. This is CPU-only,
synthetic research, not a production fix or clinical result. Retain all prior
results. Bound each process to 120 s and 2 GiB, total 1800 s and 1 GiB output.
