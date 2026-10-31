# Tetrahedral multiport RCR coupling plan

Connect all selected natural-traction faces to explicit, nonoverlapping RCR
ports. A port applies uniform `-p n` traction; outward 3D flow feeds its RCR.
For endpoint backward Euler, `C(Pc1-Pc0)/dt = Q1-(Pc1-Pv)/Rd` and
`P1 = Pc1 + Rp Q1`. The fluid step is affine in pressure because its old
velocity, including lagged advection, is fixed. Probe each port's pressure
response, solve the bounded dense Schur system, then re-solve the fluid and
check pressure, RCR storage, flux, finite values and cancellation. Do not
commit either domain on failure. Bound port count and probe work explicitly.

Test two independently driven outlet ports, reverse flow, a prescribed inlet,
zero-flow equilibrium, one and multiple steps, pressure/flow sign and storage
identities, response against direct fluid re-evaluation, failure and rollback,
and timestep refinement against a finer reference. This is a rigid, fixed-mesh,
single-backward-Euler research coupling; it is not 0D/1D closed-loop coupling,
a nonlinear Navier–Stokes solver, physiological validation or a replacement
for the earlier failed 3D accuracy gates. The fixed venous pressure is an
external reservoir; account for its flow rather than claiming closed volume.
