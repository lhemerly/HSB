# Wavefront-resolved linear reference follow-up

The fixed staggered reference failed its long-horizon midpoint-flow spatial
gate: the 1024-to-2048-cell difference was 0.00581 on the `1e-7 m³/s` scale,
above the unchanged 0.002 limit. Preserve that failure. Before comparing any
production result, independently derive the same constant-coefficient 0D,
inertial-wall and linearized 1D system in the Laplace domain. Use the exact
distributed-vessel admittance with resistive endpoints and a three-variable
compartment/chamber solve; reconstruct the center flow from the two actual
vessel-end pressures. Remove the known first midpoint and endpoint wavefront
jumps before Euler inversion, then add them back after their physical arrival.
The reference remains linearized and is not a nonlinear clinical solver.

At 0.015, 0.030, 0.045 and 0.060 s, compare inversion settings
`(18.4,128,64)`, `(22,256,128)` and `(22,512,256)` with the same pressure,
flow and displacement scales and original scientific thresholds. Require the
last inversion difference <=1e-5 for pressure, both port flows, midpoint flow
and wall displacement, and no larger than the preceding difference. Require
storage drift <=1e-12 m³. Check constant, exponential and sinusoidal inverse
transforms, plus delayed step and delayed exponential at the half- and full-
vessel travel times; require absolute errors <=1e-5 at all four phases. Check
the pre- and post-midpoint wave transition. Independently rebuild the 3-by-3
endpoint equations and wave-jump formulas in a separate scalar audit and
recompute the fine inversion; require agreement <=1e-6 on the same scales.
If any reference gate fails, retain the failure and withhold the production
comparison.

Only after qualification, compare the frozen 16, 32, 64 and 128 cell
production cases against the new reference using every original long-horizon
accuracy, strict flow-refinement, fine-grid sensitivity, mass and interface
energy gate. Do not alter those thresholds or the failed staggered verdict.
Preserve both references, all inputs and outputs, process records, source and
executable hashes. Use <=120 s and 2 GiB RSS per process, <=256 MiB retained
output and >=2 GiB disk headroom. No complete 1D wave, nonlinear, 3D fluid,
anatomical or clinical acceptance follows from one synthetic comparison.
