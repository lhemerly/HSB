# Independent pipe continuity check

The existing [momentum audit](svmultiphysics-pipe-momentum-audit-plan.md)
reports P1 weak divergence for coupled steps but does not gate it. This
separate check integrates all P1 pressure-test rows against the recorded P2
endpoint velocity on the recorded tetrahedral mesh. The analytic integrator
uses exact barycentric moments, independently of the momentum audit's
Gauss quadrature. Natural traction boundaries retain all pressure rows; this
check does not exclude a pressure gauge row.

For each row, its declared limit is `1e-10 + 1e-7 * scale`, where `scale` is
the sum of absolute individual element contributions before assembly. These
are numerical research tolerances in the probe's unverified source-unit
mapping, not a physiological accuracy standard. Every row must pass. Invalid
meshes, nonfinite fields, missing boundary coverage and incorrect field sizes
are rejected; output must be new. Independent affine and random quadratic
fixtures check the integral against analytic divergence and Gauss integration;
the tests also verify that divergent flow and a failure at pressure node zero
are rejected.

This protocol and its tolerances are fixed before applying it to the archived
pipe traces. A failure remains a failure; no earlier accepted or rejected
coupled-step outcome is changed. This check does not establish momentum
balance, FSI convergence, source units, external agreement or clinical
validity.

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/test_svmultiphysics_pipe_fsi_continuity.py
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_svmultiphysics_pipe_fsi_continuity.py \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-pipe-fsi-sequence/step-001.json /tmp/heart-pipe-step-001-continuity.json
```
