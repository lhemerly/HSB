# Semi-implicit tetrahedral convection experiment

Extend the opt-in MINI solver with a separately selected semi-implicit Oseen
step: rho * (u_old dot grad) u_new, using the full prior P1-plus-bubble
velocity. Integrate the elementwise polynomial exactly, including bubble
couplings, condense the nonsymmetric scalar bubble block and recover its state.
Retain both Stokes paths unchanged and replay the prior MINI and equal-order
controls. This is a single lagged-advection solve, not a converged implicit
Navier–Stokes step or a proof of energy stability. Report divergence and algebraic
residuals with the existing transaction and resource checks.

Before running, use the unit cube and U = (sin(pi*x) cos(pi*y) sin(pi*z),
-cos(pi*x) sin(pi*y) sin(pi*z), 0), with u_old = 0.1 U, u_new = 0.11 U,
p = 0.4x - 0.2y + 0.1z, rho=2, mu=0.3, dt=0.1. Supply nodal samples of
rho*(u_new-u_old)/dt + rho*(u_old dot grad)u_new - mu*laplacian(u_new) +
grad(p), and exact endpoint boundary velocities, with origin pressure gauge.
The forcing includes the analytical convection. Initial bubble coefficients are
zero, so the discrete previous field is its P1 interpolant. Compare 2/3/4
subdivisions using normalized nodal L2 errors. Fixed gates: strictly
decreasing velocity and pressure errors, finest velocity <=0.30, pressure
<=0.50, weak divergence <=1e-10 m³/s, algebraic residual <=1e-10 and an
independent *uncondensed* assembly agrees to 1e-8 absolute. Also test a
nonzero affine manufactured convection, reversed/bad inputs, conservation,
state rollback, nonzero prior-bubble influence and exact prior Stokes replay.
Preserve all results, including failures; per-process bounds 120 s, 2 GiB RSS,
256 MiB output and 2 GiB free disk. This synthetic single Oseen step cannot
validate general Navier–Stokes, physiological flow, anatomical geometry,
open-boundary treatment, moving walls or clinical use.

Before running, also audit a second N=2 step using the first recovered nodal and
bubble velocity as the new advecting field; require the full uncondensed
solution difference <=1e-8 and weak divergence <=1e-10 m³/s. This is a
state/assembly check, not a second-step analytical accuracy gate.
