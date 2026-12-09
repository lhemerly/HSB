# Compact 3D/0D/1D reference check

The fixed [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/sparse-multiscale-reference-plan.md) tested the compact CPU
coupling on the previously observed aligned channel, two-compartment circuit
and 16-cell 1D vessel family. Initial populations were regenerated from the
current analytic initializer; unavailable archived populations were not used.
Before the compact runs, the saved wavefront-corrected linear reference was
rechecked against the separately assembled endpoint calculation. Its maximum
normalized discrepancy was `7.39e-12` against the `1e-6` recheck limit.

All four cases completed under the stated resource and collision-source limits.
The independent audit computed the following maximum quarter-phase errors,
normalizing pressure by each case's initial pressure difference and flows by
`1e-7 m³/s`:

| Grid / steps over 0.12 s | Pressure error | Channel-flow error | 1D port-flow error |
| --- | ---: | ---: | ---: |
| 12³ / 123 | 0.000204 | 0.003499 | 0.02614 |
| 24³ / 492 | 0.0000872 | 0.000812 | 0.02708 |
| 24³ / 984 | 0.0000824 | 0.000941 | 0.02708 |
| 24³ / 1968 | 0.0000864 | 0.001145 | 0.02732 |

The fixed per-case accuracy, joint-refinement and timestep-sensitivity gates
passed. At 24³, the normalized final pressure-difference changes were
`1.947e-5` and `1.372e-5`, and outlet-flow changes were `1.602e-4` and
`1.177e-4`. The 1D vessel remains at 16 cells and the reference is linearized;
the port result does not establish 1D mesh convergence. The 24³/1968 process
took 25.51 s and peaked at 28,668 KiB RSS on this machine.

The [audit](../../validation/sparse-multiscale-reference-campaign-v1/audit.json)
recomputes phase metrics, per-step interior and combined mass ledgers, source
volumes, port resistance, pressure and initial/final fluid masses. It also
checks final vessel volume from the saved cell areas. Four deliberately
corrupted artifacts were rejected. The
[verification record](../../validation/sparse-multiscale-reference-verification-v1.json)
binds the saved reference, selected sources, executable, outputs, logs and
resource observations. It does not independently reconstruct every
intermediate fluid population or integrate the nonlinear 1D network; selected
source snapshots do not cover the full dependency closure.

The first reference recheck numerically matched the saved values but failed
while serializing a NumPy boolean; that attempt is preserved in
`../../validation/sparse-multiscale-reference-v1`. The corrected serialization
was rerun before the solver campaign, with the same calculations and limits.
The prior failed finite-volume and uncorrected inversion reference gates, the
Beltrami pressure-refinement failure, and the legacy collision failure remain
unchanged. These results are not independent nonlinear, general anatomical,
GPU, physiological or clinical validation.
