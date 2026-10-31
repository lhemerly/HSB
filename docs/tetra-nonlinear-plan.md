# Nonlinear tetrahedral step plan

Add an opt-in bounded Picard solve for the MINI convection term. Keep the
committed old velocity and bubbles fixed in the backward-Euler time derivative;
update the advecting full MINI field separately. Support velocity-prescribed
and mixed traction boundaries, dense and sparse backends, and optional
grad-div. Retain the existing lagged Oseen API. Require a checked nonlinear
convection defect on all unconstrained nodal and bubble momentum equations,
alongside each linear solve's existing residual, flux and finite-value checks.
Limit solve count, support relaxation and cancellation, and never commit a
failed iteration.

Check a divergence-free affine manufactured transient solution with analytic
nonlinear forcing, both boundary modes and dense/sparse backends. Exercise
nonzero recovered bubbles, multiple steps, insufficient iterations, invalid
options, cancellation and rollback. Compare the converged result against a
separately reassembled Oseen solve using the returned velocity as advector.
Retain all earlier failed manufactured accuracy gates. This is a bounded
fixed-point solver, not a guarantee of convergence, energy stability,
anatomical accuracy or nonlinear 0D–1D–3D integration.

For a separate reused non-affine manufactured case, set the exact nonlinear
forcing with the new-time velocity in both convection factors. On grids
4/5/6, require velocity and pressure full-volume relative errors to decrease,
the finest pressure error to be at most 0.50, 8/12-point volume quadrature
agreement at most 1e-8, independent uncondensed nonlinear momentum residual at
most 1e-9 relative, and weak divergence at most 1e-10 m³/s on both steps. Use
the saved numerical first-step bubbles in the second-step time derivative.
Each process is bounded to 120 s, 2 GiB RSS and 256 MiB output, with 2 GiB
disk headroom. The previous Oseen gates remain failed regardless of outcome.
