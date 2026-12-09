# Synthetic channel, circuit and vessel: hardware Vulkan checkpoint

The explicit hardware Vulkan backend shares the rollback-safe 3D pressure-channel,
0D circuit and 1D vessel transaction with the CPU backend. A separately planned
24³, 492-step synthetic study with 128- and 512-cell vessels passed its fixed
CPU/Vulkan parity, independent linear-reference, conservation, collision-source,
resource and identical-substep gates. The independent audit reproduced these
checks. The CPU runs also reproduced the frozen prior histories and final field.
See the [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-vulkan-plan.md),
[results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-vulkan.json) and
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-vulkan-audit.json).

The hardware was an AMD Radeon RX 6600 XT using RADV Vulkan. One process per
configuration took 4.74 s CPU and 5.46 s Vulkan for 128 cells, and 4.68 s CPU
and 5.55 s Vulkan for 512 cells. These are individual measurements, not a
performance distribution; Vulkan was slower in this experiment. Each GPU run
performed 984 channel trials, with repeated host transfers. The worst normalized
CPU/GPU discrepancy in the checked final channel pressure was 5.67e-6, and in
phase channel flow was 3.88e-6. Both are within the predeclared 0.01 parity
limit. The comparison is scaled as described in the plan and is not a claim
about percent error for individual near-zero values.

The separate hardware transaction test checks split restart, staging,
cancellation, budget rejection and rollback. Backend-error propagation is tested
with an injected failure, not an actual hardware loss. A 128/256/512 vessel
follow-up passed its own checks, but the earlier 64-to-128 phase-sensitivity
gate and the unrelated Beltrami pressure-refinement gate remain failed. This is
an idealized rectangular channel and linear reference, not accepted general 3D,
patient-specific or clinical validation. Full anatomy, general boundaries,
fluid–structure interaction and complete twin/API integration remain open.
