# Grad-div tetrahedral Oseen experiment

The exact-source counterfactual barely changed the large pressure error. Test a
separately selectable consistent grad-div term, gamma * integral(div u div v),
in the MINI lagged-convection method, including the full bubble gradient and
the resulting 3-by-3 bubble block. The option is in Pa s and is not enabled
by default. Solve the nonsymmetric bubble block without omitting cross-component
terms, retain bubble history, reject singular blocks, and preserve both original
Stokes and Oseen modes. This term can reduce discrete divergence; it does not
establish pressure robustness or enforce pointwise incompressibility.

Before seeing results use the exact original synthetic Oseen case, grids,
source interpolation, fixed gamma=3 Pa s, gauges and time step. Keep its
original nodal gates: strictly decreasing nodal velocity and pressure errors,
finest nodal velocity <=0.30 and pressure <=0.50; do not hide any failure.
For a separately reported volume comparison, require strictly decreasing
full-field velocity and pressure L2 errors, finest velocity <=0.30, finest
pressure <=0.50 and finest actual divergence L2 <=0.10 s^-1. Use 8/12-point
per-axis quadrature agreement <=1e-8. Require weak divergence <=1e-10 m³/s,
algebraic residual <=1e-10, independently assembled uncondensed first and
second steps <=1e-8 absolute, and exact old Oseen and Stokes controls.
Preserve all results and failed gates. Per-process limits are 120 s, 2 GiB RSS,
256 MiB output and 2 GiB free disk. This is a reused synthetic case, not a
clinical, anatomical, open-boundary or general Navier–Stokes validation.
