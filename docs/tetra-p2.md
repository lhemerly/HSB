# Experimental quadratic tetrahedral flow

The separate `tetra_p2` solver uses continuous quadratic velocity with shared
edge nodes and linear pressure. It supports transient Stokes, lagged
convection, and a bounded nonlinear Picard step. The original fully prescribed
boundary uses one P1 pressure gauge; an experimental
[mixed-traction path](tetra-p2-traction.md) is also available. Assembly uses tetrahedral
quadrature and a bounded sparse solve. Boundary flux compatibility, algebraic
residual, weak continuity, cancellation and transactional failure checks are
included. `velocity_m_s()` contains vertex and edge values; barycentric
sampling evaluates the quadratic field. Body force is interpolated in the P2
space. The default maximum remains 40,000 velocity nodes; callers may opt in
to at most 65,536 velocity nodes and 100,000 cells. These are resource
ceilings, not demonstrated usable mesh sizes.

The [predeclared reused manufactured comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-p2-plan.md) **passes its
fixed gates**. Full-volume errors were:

| Subdivisions | Velocity | Pressure | Divergence L2 (s⁻¹) |
| --- | ---: | ---: | ---: |
| 4 | 1.532% | 1.152% | 0.01507 |
| 5 | 0.785% | 0.513% | 0.00992 |
| 6 | 0.456% | 0.261% | 0.00703 |

The fixed finest-pressure limit was 50%. Independent 8-point quadrature
reconstructs all free nonlinear momentum equations and weak continuity on both
steps; the maximum normalized momentum residual is 2.04e-11 and the maximum
weak divergence residual is 2.88e-14 m³/s. Eight- and twelve-point volume
metrics agree within 1.1e-16. These are weak conservation checks, not
pointwise incompressibility. Analytic quadratic Stokes and affine nonlinear
tests, multiple steps, sparse budget failure and rollback also pass.

The earlier MINI nonlinear pressure failure remains failed. P2 also samples
the supplied force and initial velocity at edge nodes, so the comparison
changes both the velocity space and the representation of the input fields;
it does not isolate their individual contributions. The [run](../../validation/tetra-p2-v2/run.json),
[audit](../../validation/tetra-p2-v2/audit.json), and
[verification](../../validation/tetra-p2-verification-v2/verification.json)
retain the source snapshots and result. An initial v1 audit used an incorrect
factor in absolute volume integrals; v2 corrects it and checks the analytic
inputs and edge-node geometry. Source snapshots are selected, not a complete
build dependency closure.

This is a previously observed synthetic unit-cube case. The separate
[P2 multiscale adapter](tetra-p2-multiscale.md) has synthetic checks but is
still partitioned; its [nonlinear option](tetra-p2-nonlinear-multiscale.md)
has separate synthetic checks. [Prescribed mesh motion](tetra-ale.md) has
synthetic ALE checks, while two-way moving walls, general nonlinear
convergence, GPU execution, anatomy and clinical validation remain open. The
passing case is not acceptance of the complete 3D system.
