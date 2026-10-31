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

## Observed results

Both archived Stokes sequence steps failed the declared check. In [step one](evidence/svmultiphysics-pipe-sequence-step-001-continuity-failure.json),
3,372 of 8,509 rows exceeded their limits, with a maximum row-to-limit ratio of
5.59. In [step two](evidence/svmultiphysics-pipe-sequence-step-002-continuity-failure.json),
2,578 rows exceeded their limits, with a maximum ratio of 2.86. The analytic
maximum weak divergence differs from the earlier independent Gauss integration
by `1.05e-17` and `1.57e-17`, respectively. The earlier momentum and boundary
flux checks remain as recorded; they did not gate these individual continuity
rows. This additional research gate fails for both steps and does not by itself
establish the cause or physical significance of the residuals.

After observing the failures, the auditor was changed only to retain a
structured failed report before exiting nonzero; its formula and limits were
not changed. Reruns retained [step one](evidence/svmultiphysics-pipe-sequence-step-001-continuity-audit.json)
and [step two](evidence/svmultiphysics-pipe-sequence-step-002-continuity-audit.json)
reports with the same failing counts and ratios. Existing reports are not
overwritten.

The solver subsequently accepted a third Stokes step. Its [continuity audit](evidence/svmultiphysics-pipe-sequence-step-003-continuity-audit.json)
also failed: 3,459 of 8,509 rows exceeded the same limits, with a maximum
row-to-limit ratio of 4.71.

The solver accepted a fourth step, whose [continuity audit](evidence/svmultiphysics-pipe-sequence-step-004-continuity-audit.json)
failed for 1,562 of 8,509 rows, with a maximum row-to-limit ratio of 2.22.
The fifth step's [continuity audit](evidence/svmultiphysics-pipe-sequence-step-005-continuity-audit.json)
failed for 2,034 rows, with maximum ratio 3.18. All five solver-accepted steps
failed this separately declared check.

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/test_svmultiphysics_pipe_fsi_continuity.py
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_svmultiphysics_pipe_fsi_continuity.py \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-pipe-fsi-sequence/step-001.json /tmp/heart-pipe-step-001-continuity.json
```
