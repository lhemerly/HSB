# Experimental nonlinear tetrahedral step

The opt-in `trial_nonlinear` method uses bounded, optionally relaxed Picard
iterations of the existing MINI convection assembly. The backward-Euler
time derivative always uses the committed old nodal and bubble velocities;
the advecting full velocity is updated separately. Each linear solve retains
the existing algebraic, boundary-flux and finite-value checks. The iteration
also computes the difference between nonlinear and solved Oseen convection
actions on every free nodal and bubble momentum equation, with explicit
absolute and relative tolerances. A failed solve, exhausted iteration limit
or cancellation returns no committed state. The MINI-based multiscale adapter
retains its lagged solver; the separate P2 solver has an experimental
[nonlinear multiscale option](tetra-p2-nonlinear-multiscale.md).

Dense and sparse synthetic affine solutions pass for fully prescribed and
mixed traction boundaries. Additional tests cover nonzero bubbles, grad-div,
multiple steps, reassembly with the returned advector, invalid options and
rollback. These tests do not prove general nonlinear convergence or energy
stability.

The [predeclared non-affine comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-nonlinear-plan.md) **fails its
scientific acceptance gate**: finest full-volume relative pressure error is
0.534852, above the 0.50 limit. Relative volume errors were:

| Subdivisions | Velocity | Pressure |
| --- | ---: | ---: |
| 4 | 0.204895 | 1.065191 |
| 5 | 0.136824 | 0.742521 |
| 6 | 0.096556 | 0.534852 |

An independent quadrature audit reconstructs the uncondensed nonlinear
momentum and weak-continuity equations on both steps, including the previous
step's bubbles. The worst normalized momentum residual is 7.27e-12 and the
worst weak divergence residual is 1.66e-13 m³/s; all fixed residual,
quadrature and refinement checks pass except the finest pressure gate. The
[run](../../validation/tetra-nonlinear-v2/run.json),
[audit](../../validation/tetra-nonlinear-v2/audit.json),
and [verification](../../validation/tetra-nonlinear-verification-v2/verification.json)
retain the failed verdict and selected source snapshots. Verification of
artifact integrity does not change the scientific result. The snapshots are
not a complete dependency closure.

This reuses an observed synthetic fixture, with prescribed exterior velocity.
It does not establish open-boundary accuracy, anatomical or clinical validity,
moving-wall behavior, or general nonlinear 0D–1D–3D accuracy. The earlier Oseen and
grad-div failures remain unchanged.
