# Closed compliant fluid and inertial solid: bounded coupling

Couple the existing dynamic small-strain tetrahedral solid to a sealed,
spatially uniform compressible fluid chamber. The caller chooses solid boundary
faces in the reference mesh; on each, positive fluid gauge pressure loads the
solid inward, `-p n_solid`. Integrate the P1 face normals to a nodal vector
`S` in m², so the linearized fluid volume is `V = Vref + S·u` and pressure
work is exactly `p S·du`. The initial sealed fluid inventory is represented
by `V + C p`, where `C > 0` is a caller-supplied constant fluid compliance in
m³/Pa; its stored energy is `C p²/2` relative to zero gauge. This is a lumped
compressible chamber, not 3D fluid momentum, physiological blood
compressibility or a moving-mesh CFD boundary.

At each step, solve `p_next - p_old + (S·(u_next-u_old))/C = 0` against the
dynamic solid's endpoint-pressure Newmark response. Use a bounded secant solve
from the old pressure and one caller-declared pressure perturbation, check
positive finite response slope, pressure bounds and convergence, and use the
actual accepted candidate without mutating the original state. Check linearized
volume positivity, per-step fluid-inventory and combined solid-plus-fluid
energy balance. Apply separate bounded solid trial acceptance on every
candidate, and limit total worst-case cell applications over all pressure
evaluations. Failed iterations, invalid geometry, cancellation, residual or
energy rejection and work exhaustion must return no committed state. Expose
iteration count, pressure, volume and energy/work residuals. Solid-body and
fluid commit are a single transaction.

Before seeing results, use a one-tetrahedron solid with one free x degree of
freedom, a face-pressure coupling and a sealed chamber. Verify the independently
derived closed-form coupled oscillator in displacement and pressure over 0.05 s,
at 100, 200 and 400 steps. Require displacement and pressure temporal errors to
decrease by factors >=3.5 under successive timestep halvings; fine relative
displacement error <=1e-4, relative combined-energy drift <=1e-8 and per-step
inventory residual <=1e-12 m³. Test independent solid stiffness, mass, face
area and normal, positive- and negative-pressure cases, arbitrary initial
velocity, split replay, invalid inputs, unconverged iteration, cancellation,
structural failure and work limits. Verify each accepted step's pressure work
against the structural work and fluid-energy change. Require exact zero-force
and equilibrium controls. A separate dense-matrix/Newmark audit must reproduce
all saved pressure, volume, structural states and energy balances. Use two
tetrahedra and five vertices, two explicit solid boundary faces, 50 steps of
0.001 s, and nonzero initial displacement, velocity and pressure. Independently
construct face normals, stiffness and lumped mass, then solve the coupled
rank-one Newmark system directly. Require maximum absolute differences <=1e-9
Pa in pressure, <=1e-12 m³ in volume, <=1e-10 m in displacement, <=1e-9 m/s
in velocity, <=1e-7 m/s² in acceleration, and <=1e-10 J in energy and work.
Check each step's inventory and combined energy residual <=1e-12 m³ and
<=1e-10 J. Limit each
process to 120 s, 2 GiB RSS, 256 MiB retained output and >=2 GiB disk headroom.
No anatomical, moving-mesh, full FSI, GPU or clinical validity follows.
