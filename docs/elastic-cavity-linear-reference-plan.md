# Linearized independent vessel/cavity reference: fixed plan

Test the archived synthetic vessel-grid trajectories against an independently
implemented linearized pressure/flow model, not against another production
solver run. Linearize the vessel about area 9e-6 m², pressure 0.3 Pa, and zero
flow. The equations are `p_t = -q_x/C'` and
`q_t = -p_x/L' - gamma*q`, with `C'=2*A0/K`, `L'=rho/A0`, and
`gamma=8*pi*mu/(rho*A0)`. The endpoint resistor flows connect to the same two
linear vascular compliances and direct resistor. Add the independent slab
compliance `Cw=(1+nu)*(1-2*nu)/(E*(1-nu))` and a continuous resistor flow
between compartment 1 and the cavity. Start at the archived pressures and
zero vessel flow. This is a small-perturbation reference: it omits nonlinear
advection and nonlinear tube behavior and treats the cavity exchange as
continuous rather than the production solver's piecewise-constant source.

Discretize pressure at finite-volume cell centers and flow on interior faces;
use endpoint resistance flows from the adjacent pressure cell. Evolve the
entire independent linear ODE by classical RK4 at a fixed CFL ratio 0.25 for
256, 512, 1024, and 2048 cells. Use matching physical phases 0.02, 0.04, 0.06,
0.08 s; linearly interpolate each staggered midpoint flow directly at the
center face and use the exact sample time. Do not sample a different location
or compare an interval average. Choose steps per 0.02 s as the next multiple of
four above the nominal CFL, so all samples are actual RK4 endpoints.

Before drawing accuracy conclusions, require the finest adjacent pair to
differ by less than 0.002 on the 0.5 Pa pressure scale and 0.002 on the
1e-7 m³/s midpoint-flow scale, and not exceed the preceding pair on either
scale. Require conservation drift below 1e-12 m³ on each run. Independently
check that the ODE derivative conserves combined linearized storage to
1e-18 m³/s, that a constant common-pressure equilibrium is stationary, and
that fixed-grid halving of the finest timestep changes the four-phase results
by less than 1e-5 of either scale. If any reference gate fails, retain results
but do not use the reference to claim production accuracy.

For a qualified reference, compare the pre-existing archived 16, 32, 64 and
128 cell results at the four frozen phases with the 2048-cell reference. Require
all maximum normalized errors below 0.05 and 128-cell errors lower than
16-cell errors for both pressure and midpoint flow. Report all per-grid errors,
individual phases and nonmonotonic trends; do not change these gates after
observation. Verify the archived trajectory SHA against its original audit and
verify its source hash list against the existing validation record before
comparison. This comparison is approximate, is not independent nonlinear
validation, and cannot undo any earlier failed gate. Record program and plan
hashes, package/runtime versions, wall time and process RSS; no external service
or patient data is involved.
