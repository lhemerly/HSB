# Finer manufactured-elasticity follow-up

The frozen first experiment failed its displacement-order gate on 2-to-4
subdivisions; its finer 4-to-8 interval passed. Do not change or reclassify
that result. Before running a new case, extend the same manufactured problem
to 16 subdivisions and independently compare it against the archived 8-grid
result. Require the 8-to-16 observed displacement order >= 1.5 and stress
order >= 0.8, finest relative displacement <= 0.05 and stress <= 0.2, and
the same geometry, load, reaction, support, residual, force and strain checks
as the initial plan. Replay all three initial meshes and check their L2 error
norms agree with the archived values to within 1e-9 relative.

Limit the iterative solver to 500 iterations for all four cases. This permits
the new mesh under the existing 20-million-cell-application cap; the earlier
cases used at most 132 iterations. Leave tolerances and physical inputs
unchanged. Retain the exact source and binary, all cases, hashes, wall and RSS
records. Bound each process to 120 s and 2 GiB. A successful new interval
would support only the observed fine-grid trend, not a pass of the frozen first
gate or validation of the mechanics beyond this manufactured solution.
