# Periodic wall control at the holdout angle

The [fixed control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/angle-wall-timestep-control-plan.md) tests a periodic
body-force channel at the atan(2/3) holdout angle and the same N=16 time-step
settings used in the failed pressure-ended study. It removes pressure ends and
uses a periodic stripe. Although the coordinate shift parameters, width, fluid
properties and physical duration match, the forcing, end treatment, periodic
topology and effective wall phase differ. It is therefore a diagnostic
comparison, not an exact one-variable isolation.

Both aligned and oblique controls passed the predeclared velocity-sensitivity,
velocity/flow, transverse-velocity, mass and Mach gates on CPU and Vulkan. On
the oblique CPU case, successive velocity differences were **0.91%** and
**0.36%** of the analytical velocity norm, compared with **3.25%** and **4.47%**
in the archived fractional pressure-ended case. The periodic control's
individual velocity errors were 2.92%, 3.72% and 4.05%; the 4x transverse
fraction was 0.997%, close to its 1% limit. The normalized comparisons sample
different fluid regions, so they should not be treated as an exact subtraction.

Pressure remains unresolved. The periodic oblique control's maximum
mean-centered discrepancy from its hydrostatic pressure reference was
approximately 0.070, 0.085 and 0.091 Pa at 1x, 2x and 4x. Its successive
mean-free pressure changes were 9.45% and 3.99% of its hydrostatic-reference
norm; these were explanatory metrics without an accuracy gate. This pressure
norm is different from the axial-reference norm in the pressure-ended study.
The velocity control supports investigating the pressure-ended setup as a
contributor, but it neither proves that conclusion nor validates pressure.

The independent audit reconstructed periodic masks and pull sources,
hydrostatic seed, forced f64 first step, final fields, closed mass and the
analytical reference. CPU–Vulkan parity passed for all six paired cases. The
[run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/angle-wall-timestep-control-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/angle-wall-timestep-control-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/angle-wall-timestep-control-reports.json) preserve results
and hashes. Twelve processes took 1.42 s; the audit took 1.89 s and about
672 MiB peak RSS. Raw arrays, executable, snapshots and logs remain local.
The frozen pressure-end failures remain unchanged, and no anatomical or
clinical pressure result follows.
