# Finite-strain solid patch on the prepared pipe

This fixed verification uses the converted solid pipe geometry from
[geometry preparation](svmultiphysics-pipe-conversion.md). It tests an
affine Dirichlet problem, not the upstream pressure-driven FSI run. Treat one
source coordinate unit as one metre **only for this synthetic probe**; the
upstream case's physical units remain unresolved.

Use the neo-Hookean/Miehe material with `E = 1e6 Pa`, `nu = 0.3` and no
external nodal force. Prescribe `u = (F - I) X` on every boundary vertex with

```text
F = [[1.02, 0.01, 0], [0, 0.985, 0.005], [0, 0, 1.01]].
```

Initialize all interior degrees of freedom to zero. The exact P1 solution is
the same affine displacement throughout: the first Piola stress is constant,
so its interior residual vanishes. Use Newton-CG, absolute free-residual
tolerance `1e-6 N`, linear relative tolerance `1e-7`, at most 20 Newton
iterations, 1,000 linear iterations per Newton step, 20 backtracks and a
200,000,000-cell-application admission budget. Stop on a failed solve; do not
change the physics or tolerances after observing results.

Require maximum nodal displacement error below `1e-7 m`, reported free
residual below `1e-5 N`, and relative energy difference from direct evaluation
of the prescribed affine field below `1e-8`. Report iteration counts,
residual, displacement and energy differences. The direct field check uses
the same constitutive implementation, so it is a structural patch check, not an
independent constitutive or external-solver validation. Element derivative and
objectivity checks are separate. Mesh admission does not certify nonadjacent
cell nonintersection.
