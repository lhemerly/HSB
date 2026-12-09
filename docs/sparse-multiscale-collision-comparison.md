# Synthetic three-port collision-source comparison

The fixed [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/sparse-multiscale-collision-comparison-plan.md) compared the
existing legacy and opt-in rest-mass-corrected collision modes on the previously
observed three-port shared-compartment fixture. Both began from identical
reimported populations and the same synthetic 0D/1D circulation. Each completed
four uncapped CPU steps with exact split-step replay.

| Mode | Sum of absolute per-step aggregate collision mass / initial interior mass | Original `1e-8` limit |
| --- | ---: | --- |
| Legacy | `1.064335e-7` | Failed on first step |
| Rest-mass corrected | `1.041280e-11` | Passed four steps |

The [independent scalar audit](../../validation/sparse-multiscale-collision-v1/audit.json)
reconstructed every interior/port link, port transfer, aggregate collision mass,
interior mass and pressure-node value from all saved populations and the fixed
analytic voxel mask. It also checked the reported coupled mass and circulation
source ledgers. Four deliberately corrupted inputs were rejected. The
[verification record](../../validation/sparse-multiscale-collision-verification-v1.json)
checks selected source and output hashes, process logs and resource limits. The
selected source snapshots do not cover the complete build dependency closure.

The corrected mode's lower aggregate collision source is an observation on one
previously examined synthetic case; it does not resolve the earlier legacy
failure or justify changing the default. The audit uses the solver-reported
circulation total volumes and does not independently integrate the 0D/1D
system. It does not establish pressure or flow accuracy, timestep convergence,
arbitrary or coronary geometry, GPU behavior, physiological validity or
clinical acceptance.
