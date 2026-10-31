# Closed tetrahedral and circuit coupling plan

Bind every tetrahedral pressure-traction face to a 0D closed-circuit
compartment. Require zero velocity on the remaining rigid exterior boundary.
Use endpoint backward Euler for compartment volumes, circuit connections and
fluid exchange. Reuse the affine fluid pressure response and solve the
piecewise-linear circuit equations with bounded damped Newton iterations; use
the direction-dependent resistance of each connection. Include vascular and
time-varying chamber pressure slopes. Re-evaluate the final fluid state and
independently check every endpoint volume equation, total volume and fluid
flux before joint commit. Reject nonpositive volumes, bad mappings, exhausted
iterations, nonfinite values and cancellation.

Exercise two compartments with different pressure laws and asymmetric valve
resistances, forward and reverse flow, multi-step conservation, pressure
feedback, timestep refinement and independent direct fluid replay. Compare
dense and sparse fluid modes and test rejection and rollback. This is a
synthetic rigid 3D-to-0D coupling, not integration with the existing 1D
network, moving geometry, a complete nonlinear fluid solve or clinical proof.
