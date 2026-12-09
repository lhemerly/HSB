# Conservative tetrahedral velocity reconstruction

`hemo_fields::rt_face_velocity::RtFaceVelocity` reconstructs a lowest-order
Raviart–Thomas velocity from the existing tetrahedral topology and one signed
volume flow per face. It can take an existing conservative projection or
caller-provided flows. The field borrows the exact topology, copies the flows
and samples velocity by cell and barycentric coordinates. Each cell's outward
face-flow sum must meet caller-set absolute and relative limits; the result
reports the actual imbalance, divergence and acceptance tolerance. Invalid
shapes, nonfinite values, resource limits and cancellation are rejected.

For cell volume `V`, outward face flows `q_i` and opposite vertices `p_i`, the
reconstruction is `u(x) = sum_i q_i (x - p_i) / (3V)`. Each face's normal
velocity integrates to its original flow, and both sides of an interior face
share the same normal trace. Its divergence is the cell's outward flow sum
divided by `V`: acceptance within a tolerance is not a claim of exact zero.
The input flows and projection are unchanged.

Tests cover constant and affine RT0 fields, reversed cell winding, both sides
and vertices of shared faces, projected fields, unbalanced disconnected
components, input errors and cancellation. A separate audit solved the four
face-normal equations as a dense linear system on each of 72 tetrahedra in a
synthetic projected fixture. Its maximum differences were `8.33e-17 m/s` in
velocity, `1.06e-22 m³/s` in face flow and `1.46e-14 s⁻¹` in divergence.
The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/rt-face-velocity-plan.md), [audit](../../validation/rt-face-velocity-v2/audit.json),
[run manifest](../../validation/rt-face-velocity-v2/run.json) and
[verification](../../validation/rt-face-velocity-verification-v2/verification.json)
record the checks, selected source hashes and bounded processes. A retained v1
and the final v2 fixture and audit are byte-identical after a lint-only source
refactor; the selected source snapshots are not complete build dependency closure.

This is a kinematic reconstruction, not a 3D flow or pressure solver. An
exactly divergence-free RT0 field is piecewise constant, its tangential velocity
can jump across cells, and it cannot enforce no-slip or provide a reliable wall
shear field. It does not validate fluid–structure coupling, patient anatomy or
clinical predictions.
