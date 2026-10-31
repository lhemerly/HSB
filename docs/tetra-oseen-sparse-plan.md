# Sparse tetrahedral velocity–pressure solve

The dense 192-vertex limit prevents meaningful refinement of the fixed Oseen
case. Add an opt-in bounded sparse assembled backend for the existing tetrahedral
model. Preserve the dense backend and its exact default behavior. Construct the
cell-induced sparsity pattern, impose the same velocity and gauge constraints,
apply row scaling, and solve the same condensed nonsymmetric system with
restarted GMRES and an explicitly checked ILU(0) preconditioner. Reject bad
pivots, nonfinite arithmetic, exhausted iterations/work, invalid resource
limits or failed true algebraic residual. Expose limits for nonzeros, Krylov
iterations and work; check cancellation in bounded passes. Retain bubble
recovery and transaction semantics. A sparse solve is not a scientific
accuracy or clinical acceptance claim.

Before observing results, compare sparse and dense MINI Oseen outputs on the
unchanged 2/3/4 grids: nodal velocity, pressure and recovered bubbles must agree
within 1e-8 absolute, true residual <=1e-10 and weak divergence <=1e-10 m³/s.
Also run sparse 5/6-subdivision cases under 120 s, 2 GiB RSS and 256 MiB output
per process, with 2 GiB free disk. On the same manufactured exact field, report
both nodal and full MINI volume velocity/pressure errors and divergence; require
velocity and pressure volume errors strictly decrease from 4 to 5 to 6, and the
finest pressure volume error <=0.50. Keep the previous failed nodal gates and
grad-div failure unchanged. Check 8/12 quadrature agreement <=1e-8 and sample
independent uncondensed residuals; do not call this an independent physical
validation. Test failure limits, cancellation, rollback and small reference
matrices. This is a reused synthetic case; no open boundaries, moving walls,
clinical validation, GPU use or general nonlinear acceptance follows.

For the independent uncondensed residual audit, integrate each local momentum
and continuity equation with the prior quadrature implementation. Check all
free nodal and bubble equations and normalize maximum momentum residual by the
maximum accumulated absolute element contribution; require <=1e-9. Check all
weak pressure equations <=1e-10 m³/s, the pinned gauge and prescribed boundary
values. This audits residuals, not an independent full large-system solve.
