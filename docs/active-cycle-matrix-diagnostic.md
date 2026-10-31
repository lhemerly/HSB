# Active-cycle fluid matrix diagnostic

The one-cell matching-interface cycle fixture failed both
[GMRES](active-matching-cycle-plan.md#observed-first-attempt) and the
[dense fallback](active-matching-cycle-fallback-plan.md#observed-result)
before accepting a step. To investigate, an isolated build of source commit
`7521f1631e0e4cbf57f2df0186ca4c0eba2e98ad` added only the
[matrix-capture instrumentation](evidence/active-cycle-matrix-instrumentation.patch)
to the sparse solver. The [capture receipt](evidence/active-cycle-matrix-capture.json)
records the instrumented binary hash and source comparison. Its replayed
initial trace exactly matched the saved failed attempt, and the replay ended
with the same dense-residual failure. The capture is from the instrumented
replay, not the original process.

The captured [89-by-89 row-scaled constrained system](evidence/active-cycle-matrix-v2.txt.gz)
has 81 velocity and eight pressure unknowns. An independent
[SVD analysis](evidence/active-cycle-matrix-analysis.json) found numerical
rank 88 at the reported floating-point threshold. The smallest right
singular vector lies entirely in pressure, and the right-hand side has a
`9.52e-6` relative projection on the corresponding left null space. The
least-squares residual is also `9.52e-6` relative to the right-hand side,
well above the configured `1e-11` solver target. This explains the observed
failure of this captured system; the diagnosis does not establish the rank or
accuracy of other meshes. Arbitrarily dropping a pressure equation would also
require separate conservation validation.

Reproduce the numerical analysis and its small input guards with:

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_active_cycle_matrix.py \
  docs/evidence/active-cycle-matrix-v2.txt.gz 81 /tmp/heart-active-matrix-report.json
OPENBLAS_NUM_THREADS=1 python3 scripts/test_audit_active_cycle_matrix.py
```

The diagnosis is a property of one synthetic, row-scaled linear system. It is
not a completed active cycle, spatial convergence study, external-solver
comparison or clinical validation.
