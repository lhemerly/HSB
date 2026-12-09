# Experimental quadratic mixed traction boundaries

`tetra_p2::Model::with_traction_faces` selects exterior faces for constant
natural traction `(mu grad u - p I)n`. Nodes shared with any other exterior
face remain velocity constrained. For a constant face traction the P2
vertex basis integrals vanish and each edge basis integrates to one third of
the face area. The mixed solve retains all continuity equations, uses
absolute pressure instead of a gauge, and checks solved net boundary flux.
Selections that cannot anchor constant pressure, invalid inputs, cancellation
and numerical failures reject the trial without committing it.

Uniform pressure at rest, an exact quadratic channel and an affine nonlinear
field with tangential traction pass synthetic tests. A separate no-slip square
duct comparison uses pressure tractions at both ends, zero velocity on the
walls, an analytical-profile initial state and one 1000-second Stokes step.
Against the longer 481-term analytical flow reference:

| Subdivisions | Outlet-flow error | Nodal pressure error |
| --- | ---: | ---: |
| 2 | 4.979% | 3.731% |
| 3 | 1.255% | 1.554% |
| 4 | 0.456% | 0.857% |

The flow-refinement and finest-flow/pressure checks pass. Independent
quadrature reconstructs momentum including the face loads, and all continuity
equations: the worst normalized momentum residual is 3.73e-12 and worst weak
divergence residual is 7.34e-14 m³/s. The longer 321/481-term flow estimates
agree within 8.18e-9 relative.

**The original audit verdict is failed:** its separately specified 81/121-term
agreement limit was 1e-7 relative, but the observed difference was 4.88e-7.
The longer-series follow-up passes and gives the flow errors above; it does not
replace that failed check. The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-p2-traction-plan.md),
[run](../../validation/tetra-p2-duct-v1/run.json),
[audit](../../validation/tetra-p2-duct-v1/audit.json) and
[verification](../../validation/tetra-p2-duct-verification-v1/verification.json)
retain both verdicts. The prior fully prescribed P2 manufactured cases were
replayed byte-for-byte and [verified](../../validation/tetra-p2-verification-v3/verification.json).
Selected source snapshots are not a complete dependency closure.

This is a synthetic straight duct and the pressure-driven test is a Stokes
step. The experimental [P2 multiscale adapter](tetra-p2-multiscale.md) uses
these boundaries in synthetic coupled cases. Moving walls, general nonlinear
flow, anatomical and clinical validation remain open.
