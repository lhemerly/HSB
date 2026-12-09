# Experimental tetrahedral 0D–1D–3D coupling

The optional `tetra-rcr` feature exposes `tetra_multiscale`, which binds every
selected 3D traction face to a compartment of an existing closed 0D–1D
`Circulation`. Remaining 3D exterior velocities are zero; the fluid densities
must match. Port flow is positive out of the 3D domain and enters its mapped
compartment. All three domains advance as a single trial and commit together.

For one interval the adapter probes the affine 3D endpoint pressure/flow
response. It integrates cloned 1D and circuit states with each candidate 3D
flow held constant over that interval, then uses a bounded Newton solve to
match endpoint compartment and applied traction pressures. Finally it repeats
the fluid solve at the selected pressures and advances the 1D/circuit from the
original state using the actual returned port flows. It checks endpoint
pressure, clock agreement, source accounting and total circulation volume.
All network evaluations, steps and attempts use caller-supplied work limits;
cancellation and failures leave the original joint state unchanged.

The [test plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-multiscale-plan.md) is exercised on a synthetic vessel,
two compliant compartments, and a small rigid tetrahedral mesh. Tests cover
both flow directions, changes in all three domains, direct 3D traction replay,
and a separately constructed 1D/circuit replay with the final per-port
sources. They also check that removing the 3D exchange changes the circulation,
and reject density mismatches, missing ports, exhausted budgets and
cancellation. Against a 16-step numerical reference, endpoint compartment
volume differences for 1, 2 and 4 coupling steps over 0.0004 s were
2.82e-10, 1.35e-10 and 5.87e-11 m³. This is a numerical refinement check of
one synthetic setup, not independent physical or clinical validation.

The 3D source is constant over each 1D interval while the network and circuit
use their own stage integration; this is a partitioned, first-order coupling,
not stage-matched implicit coupling. The adapter has not been integrated into
the service, persisted as a checkpoint, or validated on patient geometry. It
does not add moving walls or a converged nonlinear fluid solve. The earlier
failed 3D accuracy gates remain failed.
