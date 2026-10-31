# Prescribed active-fiber dynamics

The experimental finite-strain Newmark solver has a separate active state.
The caller supplies reference fibers and an initial stress coefficient per
tetrahedron; the state owns copies. Each trial specifies the next endpoint
coefficients and nodal loads. The nonlinear solve includes the fixed-endpoint
active tangent. Failed trials and rejected commits leave the old state intact.
This state cannot be stepped or checkpointed through the passive-only API.

The solver reports passive strain energy separately from active work.
For a step, `active_work = -0.5 * (f_active_old + f_active_new) · Δu`,
where active forces are reassembled directly rather than subtracted from
larger passive forces. The sign is work supplied to the body. External work
uses the analogous positive trapezoidal nodal-force work. The acceptance
residual is the change in kinetic plus passive strain energy minus external
and active work. These are endpoint trapezoidal approximations, not exact
continuous-time energy integrals; each trial must pass the caller's explicit
energy limit before commit. Initialization and trials reserve their extra
cellwise validation and force-assembly work, and retain cancellation checks.

Synthetic tests compare a single free degree of freedom under a smooth,
time-varying tension with a much finer RK4 integration of the same
constitutive equation. The 160-to-320-step error decreases and the finer
maximum endpoint displacement/velocity error is below `1e-5` in the test's
units. The test also checks active force and work against the analytical
one-element formula, zero-activation parity with passive dynamics, copied
fiber data, invalid inputs, rejected commits and work limits. The test uses
an absolute nonlinear residual limit of `1e-9 N`. A preliminary 320-step
attempt using `1e-11 N` stopped at the line search; the passing run does not
show tolerance independence or general stability.

The separate active state supports a bounded [matching-interface FSI step](active-fiber-fsi.md)
and a [circulation trial](active-fiber-circulation.md). It has no checkpoint/restart yet.
Activation is externally prescribed; electrophysiology,
physiological calibration, fiber generation, multi-element convergence,
anatomical heart simulation and clinical validation remain open.
