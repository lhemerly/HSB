# Tetrahedral 0D–1D–3D step plan

Bind all 3D traction faces to compartments of an existing closed 0D–1D
`Circulation`, with the remaining rigid 3D boundary fixed to zero velocity and
matching fluid density. For one interval, construct the affine 3D endpoint
pressure/flow response. For a candidate endpoint pressure, integrate the
network and circuit from the same old state with the corresponding 3D flow
held constant as a compartment source. Solve the endpoint pressure mismatch
with bounded finite-difference Newton iterations and line search. Re-run the
3D solver and network using actual final flows; require matching endpoint
pressures, matching clocks, source volume, closed total volume and finite
fields before joint commit. Count every network evaluation and step against
explicit budgets and preserve all old states on failure.

This is a partitioned first-order time coupling: the 1D/circuit solver uses its
own stage integration while the 3D source is constant over the interval. Test
nonzero feedback and flow reversal, every domain's state change, direct
traction replay, independent source and volume accounting, timestep
refinement, density and mapping rejection, resource exhaustion, cancellation
and rollback. Do not claim a fully implicit stage-matched, nonlinear,
anatomical or clinical model. Preserve previous failed accuracy gates.
