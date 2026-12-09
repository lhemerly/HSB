# Sparse tetrahedral Oseen experiment

The [fixed refinement experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-oseen-sparse-plan.md) **fails its
scientific acceptance gate**: the finest full-volume relative pressure error
is 0.534847, above the predeclared limit of 0.50. The earlier Oseen and
grad-div failures remain unchanged. Completing the run and verifying its
artifacts do not change that verdict.

The opt-in `Model::new_sparse` path assembles the same condensed tetrahedral
equations as the existing dense model, with a CSR matrix, row scaling,
restarted GMRES and ILU(0). It checks pivots and finite values, independently
checks the final algebraic residual, and rejects exhausted iteration or work
budgets and cancellation without committing a trial. The dense solver remains
the default and is limited to 192 vertices. Sparse use requires explicitly
raising `Options.maximum_vertices`; it is capped at 20,000 vertices and
100,000 tetrahedra. The default sparse nonzero budget is 3,000,000, with a
hard maximum of 20,000,000. These are resource ceilings, not demonstrated
performance or accuracy at those sizes. ILU(0) can reject an inadequate pivot
and GMRES need not converge within the configured bounds.

For the reused manufactured case, relative full-volume errors are:

| Subdivisions | Velocity | Pressure | Divergence L2 (s⁻¹) |
| --- | ---: | ---: | ---: |
| 2 | 0.531843 | 2.184329 | 0.205716 |
| 3 | 0.332022 | 1.568145 | 0.152071 |
| 4 | 0.204895 | 1.065181 | 0.112361 |
| 5 | 0.136824 | 0.742509 | 0.086981 |
| 6 | 0.096556 | 0.534847 | 0.070356 |

The sparse and dense solutions agree within 5.34e-10 absolute on the 2/3/4
grids. The 4/5/6 volume errors decrease, and the checks for algebraic
residual, independent uncondensed local residual, weak continuity and
quadrature agreement pass. The largest normalized uncondensed momentum
residual is 3.83e-12 and the largest weak divergence residual is 1.45e-13
m³/s. The independent audit reconstructs the local equations; it does not
independently solve the full systems on the 5/6 grids. The finest case took
0.38 seconds on this machine in the recorded run; this single measurement is
not a scalability claim.

The [run record](../../validation/tetra-oseen-sparse-v3/run.json),
[audit](../../validation/tetra-oseen-sparse-v3/audit.json), and
[verification](../../validation/tetra-oseen-sparse-verification-v3/verification.json)
retain the inputs, output hashes and scientific verdict. Verification passed
artifact integrity while reporting the failed pressure gate. The source
snapshot is selected, not a complete dependency closure.

This is one already observed synthetic case with prescribed exterior velocity.
Weak continuity does not imply pointwise zero divergence. Pressure or traction
outlets, converged nonlinear Navier–Stokes, moving walls, anatomical models,
GPU execution and clinical validity remain unvalidated.
