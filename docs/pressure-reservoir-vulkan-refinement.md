# Vulkan reservoir coupling: reversed-flow refinement

The [predeclared follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-vulkan-refinement-plan.md) replays
the exact saved 12³ and 24³ reversed-flow CPU initial states against two
asymmetric compliant reservoirs. The same staggered channel/reservoir transaction,
collision correction and `1e-8` accumulated source budget run on CPU and
explicit hardware Vulkan. These are matched backend checks on synthetic cases;
the CPU holdout was already observed and this is not independent physical data.

All four cases passed their per-step pressure, mass, source and reverse-flow
checks. Each backend passed the frozen pressure and flow spatial-refinement
checks and both timestep-sensitivity checks. The CPU reproduced the frozen
holdout's full step histories and initial and final population hashes exactly.
The maximum relative pressure and flow errors against the converged synthetic
reference include both reservoirs and both ports:

| Grid / steps | CPU pressure error | Vulkan pressure error | CPU flow error | Vulkan flow error | CPU wall | Vulkan wall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 12³ / 123 | 0.04303% | 0.04303% | 0.4576% | 0.4575% | 0.224 s | 0.461 s |
| 24³ / 492 | 0.01026% | 0.01024% | 0.1127% | 0.1126% | 4.908 s | 6.739 s |
| 24³ / 984 | 0.01078% | 0.01079% | 0.1007% | 0.1009% | 9.758 s | 13.610 s |
| 24³ / 1968 | 0.01123% | 0.01126% | 0.1033% | 0.1039% | 19.547 s | 26.854 s |

Pressure is normalized by the initial pressure difference and flow by the
maximum reference phase flow. On Vulkan the 24³ normalized final pressure
change was `5.459e-6` from nominal to 2x steps and `4.723e-6` from 2x to 4x;
the corresponding outlet-flow changes were `3.068e-4` and `1.101e-4`. Both
satisfy the fixed absolute and non-increasing checks. The lattice relaxation
also changes with timestep, so these do not establish temporal order.

Across all cases the largest CPU/Vulkan differences were `3.59e-7` for phase
pressure, `6.65e-6` for phase flow, `5.27e-5` for final pressure and `6.53e-6`
for final velocity L2, all below the declared `0.01` normalized parity limit.
The largest absolute sum of per-step aggregate collision sources was
`7.23e-10` of initial channel mass. CPU and GPU source ledgers are different:
for 24³/1968 their absolute sums were `4.89e-15` and `9.85e-15` kg,
respectively. This budget still permits cancellation among cells within a step.

The hardware was an AMD Radeon RX 6600 XT using the recorded Vulkan driver.
Vulkan was slower at each measured size. The 24³/1968 GPU run made 3,936
separate channel trials, with 0.528 s of GPU device timestamps and 12.28 s
of reported readback interval. That interval includes host decoding and full
population validation as well as transfer and mapping; it is not a pure transfer
measurement. Host setup, submission, synchronization and other work also
contribute to wall time. Maximum allocated GPU buffers
were 3,158,904 bytes per trial, maximum process RSS was 50,812 KiB CPU and
51,068 KiB Vulkan, and sampled device-wide VRAM peaked at 771,420,160 bytes
of 8,573,157,376 bytes. The runner checks headroom during the GPU process and
kills it if the available sampled VRAM drops below 1 GiB. The full campaign
took 93.82 s including its release build. These measurements do not establish
performance on other hardware or geometries.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-vulkan-refinement-audit.json)
reconstructs pressure, volumes, signed transfers, collision-adjusted mass and
saved fields; recomputes parity and all refinement/sensitivity outcomes; and
checks the reference via a separate matrix eigensystem. Maximum normalized
reference disagreement was `6.64e-13` for pressure and `9.50e-13` for flow.
The [campaign summary](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-vulkan-refinement.json) and
[build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-vulkan-refinement-build.json) retain
source and binary hashes and resource measurements. Scoped CPU and hardware
GPU tests, strict Clippy, default dependency checks and workspace checks passed
on the recorded Rust toolchains. Full trajectories, fields, source snapshots,
logs and executable are local in
`data/direct-flow-validation/pressure-reservoir-vulkan-refinement-v1`.

This is a narrow, aligned-channel synthetic result. It does not establish
persistent device-resident coupling, general 3D/0D/1D integration, anatomical
boundaries, moving walls or clinical accuracy. The original legacy coupling
and Beltrami pressure-refinement failures remain recorded and unresolved.
