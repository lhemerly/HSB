# Dynamic small-strain tetrahedral mechanics

Extend the existing P1 isotropic linear elastic solid with consistent
reference-geometry stiffness and positive row-sum lumped mass, a constant
material density and fixed zero-displacement constraints. Integrate
`M a + K u = f` with the average-acceleration Newmark method (`beta=1/4`,
`gamma=1/2`). Accept endpoint nodal forces, including caller-assembled surface
loads. Solve the effective acceleration system by bounded preconditioned CG,
check its true force residual and the existing strain limit, and return a
trial that cannot mutate committed state before acceptance. Track strain and
kinetic energy and the trapezoidal endpoint-force work, including fixed-DOF
reactions, with an explicit energy residual. Reject invalid or nonfinite data,
bad density, invalid constraints, time overflow, exhausted iterations or work,
and cancellation without modifying committed state. This is a fixed-reference,
undamped small-strain structural model, not moving-mesh FSI.

Before implementing results, require a one-tetrahedron single-free-degree
oscillator to converge at second order in time against its closed-form
solution, with error ratios above 3.5 for two successive halvings and a fine
displacement error below 1e-4 relative to amplitude. Require relative unforced
energy drift below 1e-9 over 400 steps, and a loaded endpoint-work balance
within 1e-9 of a meaningful energy scale. Verify free rigid translation,
zero-load equilibrium, force reactions, nonzero initial velocity, rejected
inputs, cancellation, exhausted work, constraints and split/replay behavior.
Compare a genuinely coupled multi-degree synthetic tetrahedral mesh against an
independently assembled dense finite-element system and independently solved
Newmark trajectories. Use the declared two-tetrahedron, five-vertex fixture
with stationary constraints, nonzero initial fields and 50 linearly varying
endpoint loads at 0.001 s. Reconstruct each element from its affine shape
functions and isotropic strain tensor, assemble dense mass and stiffness, and
solve each Newmark effective matrix with NumPy's dense solver. Compare every
saved displacement, velocity, acceleration, reaction and work value: absolute
component errors must be <=1e-10 m, 1e-9 m/s, 1e-7 m/s², 1e-7 N and 1e-10 J,
respectively. Independently check the true residual and cumulative energy
identity to <=1e-9 J. Save all steps and hashes. Use 120 s and 2 GiB RSS per process, <=256 MiB retained
outputs and >=2 GiB free disk. These checks do not establish dynamic FSI,
anatomical material properties or clinical suitability.

Compose the existing work-conjugate surface transfer with the dynamic body on
a tetrahedral fixture. Prescribe varying sample-point forces, map each endpoint
force to the solid, and compare the accumulated sample-space trapezoidal work
with the solver's structural endpoint work and energy change. This verifies an
interface operation with prescribed loads; it does not close a fluid loop.
