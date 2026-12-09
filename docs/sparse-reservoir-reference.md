# Compact channel–reservoir reference check

The fixed [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/sparse-reservoir-reference-plan.md) evaluated the opt-in
rest-mass-corrected compact CPU coupling on the previously studied aligned
channel and two-reservoir family. Initial populations were regenerated from
the current analytic initializer; unavailable historical arrays were not used.
An incompressible modal reference was frozen before the solver runs. Its
32/64-mode comparison and a separately coded 64-mode RK4 calculation passed the
declared convergence bounds.

All five cases completed under the fixed resource and collision-source limits.
The independently recomputed maximum quarter-phase errors, normalized by the
initial pressure difference and peak reference phase flow, were:

| Grid / steps over 0.2 s | Pressure error | Flow error |
| --- | ---: | ---: |
| 8³ / 91 | 0.2115% | 0.6274% |
| 16³ / 363 | 0.04815% | 0.1439% |
| 32³ / 1450 | 0.01141% | 0.03447% |
| 16³ / 726 | 0.05301% | 0.1579% |
| 16³ / 1452 | 0.05779% | 0.1767% |

The fixed fine-accuracy, joint-refinement and timestep-sensitivity gates passed.
The normalized pressure differences for 363→726 and 726→1452 steps were
`4.85644e-5` and `4.78387e-5`; the required decreasing trend has a narrow
`7.26e-7` margin. Changing the timestep also changes lattice relaxation, so
this is not a pure temporal-order measurement. The 32³ process took 41.31 s
and peaked at 20,796 KiB RSS on this machine; this is one synthetic CPU run.

The [audit](../../validation/sparse-reservoir-campaign-v1/audit.json) checks
the independent reference again, reconstructs initial/final interior mass
from saved populations, verifies every reported reservoir update and pressure,
recomputes the source and collision-adjusted mass ledger, and independently
calculates the phase metrics and gates. Four corrupted artifacts were rejected.
The [verification record](../../validation/sparse-reservoir-verification-v1.json)
checks selected source snapshots, reference, binary, case files, logs and
resource observations. It does not independently reconstruct every intermediate
fluid population; selected sources do not cover the full dependency closure.

These cases were already used during development and represent a simple aligned
rigid channel with two compliant reservoirs. The reference is a mathematical
incompressible model, not an independent physical experiment. This result does
not establish general 3D geometry, coupled 1D network accuracy, GPU execution,
coronary behavior or clinical validity. The original legacy and Beltrami
failures remain unchanged, and the rest-mass correction remains opt-in.
