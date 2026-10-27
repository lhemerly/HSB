# Sign-resolved transport under constant physical face flux

For the existing linearly moving tetrahedral faces and a caller-prescribed
constant physical volume flux on each face, integrate the positive and negative
parts of the quadratic relative flux separately. Use the old owner scalar for
positive transport and the old neighbour or boundary-inflow scalar for negative
transport. This is a first-order frozen-concentration step: it does not resolve
concentration evolution inside a step or substitute for temporal refinement.
Unlike the prior guard, it can represent a face whose relative flow reverses.
The original net-only and guarded paths remain available and unchanged.

Use finite-checked quadratic extrema and monotonic partitions, bounded
bisection for sign changes, bounded total root evaluations, explicit input
volume tolerances and a check that positive minus negative gross volume matches
the existing integrated relative volume. Report root-bracket uncertainty as a
floating-point estimate, not a rigorous interval certificate. Reject invalid
inputs, work exhaustion, missing inflow on any negative interval, excess gross
outgoing-volume CFL, negative updated scalar and conservation failure. Never
mutate caller inputs or commit partial output. Do not assume integrated net flux
proves that the physical rate was constant. The caller chooses the time step and
must validate first-order temporal accuracy for the intended problem.

Before execution, test exact constant and linear fluxes, zero and tangent roots,
one and two reversals, numerical work limits, nonfinite inputs, cancellation,
CFL and boundary requirements. On the previously observed two-cell deforming
fixture, independently integrate the positive and negative portions from the
geometrically reconstructed quadratic, compare all face volumes and donor-based
scalar transfers within 1e-12, and verify cell and global conservation. Check a
uniform scalar on the same changing mesh remains uniform when boundary inflow
matches, verify fixed nonreversing cases against the existing step, and keep the
prior fixtures bitwise unchanged. Use Rust 1.88 and default tests and strict
Clippy for fields and coupling and a workspace check. Keep the results synthetic;
this does not establish moving-wall momentum, dynamic FSI, clinical applicability
or solve the existing lattice pressure failure.
