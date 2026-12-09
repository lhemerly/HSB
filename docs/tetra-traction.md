# Experimental mixed traction boundary

`Model::with_traction_faces` selects exterior faces by index into
`mesh().boundary_faces()`. Each remaining exterior face prescribes velocity;
vertices shared with those faces remain prescribed. `trial_with_traction`
accepts a constant vector in pascals per selected face, in the selected order.
The vector is the outward natural traction
`(mu grad u - p I + gamma div(u) I)n` of the implemented vector-Laplacian
model, with gamma zero when grad-div is disabled. It is not the symmetric
Cauchy stress.
The MINI bubble vanishes on each face; its traction load is therefore zero.

Unlike a fully velocity-prescribed boundary, a nondegenerate traction boundary
anchors absolute pressure. The mixed path retains every continuity equation,
does not pin pressure, and rejects selections that cannot anchor it. Net
boundary flux is computed from the solved field and checked against the
configured absolute and relative tolerances before a trial can be committed.
The fully prescribed path retains its existing pre-solve compatibility check
and pressure gauge. Failures and cancellation leave the old state unchanged.

The [fixed test plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-traction-plan.md) covers absolute pressure under
uniform loading and an affine transient field with exact mixed traction, both
on the dense and sparse MINI solvers. Both pass; uniform pressure also passes
the equal-order, lagged-convection, and grad-div dense modes. Invalid face
selections, traction values, and cancellation are rejected. An additional
exploratory channel test uses `u = (y(1-y), 0, 0)` and `p = 0.2(1-x)` with
`mu = 0.1`, exact velocity on the side faces, and pressure traction on both
ends. Starting from the nodal interpolant, it takes one 1000-second step toward
steady state. On 2/4/6 subdivisions, relative nodal velocity errors are
1.18%, 0.210%, and 0.0795%; relative nodal pressure errors are 23.6%, 6.36%,
and 3.19%; outlet flow errors against `1/6 m³/s` are 24.2%, 6.00%, and
2.66%. These are exploratory metrics of one synthetic case, not a replacement
for the prior failed Oseen gates or a general accuracy result.

The separate experimental [RCR adapter](tetra-rcr.md) couples these faces to
fixed-venous-pressure reservoirs; it is not a closed circulation. The API does
not yet provide spatially varying traction within a face, backflow
stabilization, moving walls, nonlinear convergence, patient validation, or GPU
execution. The pressure-driven test prescribes an analytic profile on the side
faces, so it is not a no-slip duct benchmark.
