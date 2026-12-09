# Inertial network wave-transit comparison

**The original wave-transit comparison failed its fixed scientific gates.**
The 64-to-128-cell phase changes in endpoint and midpoint flow were 0.01231
and 0.01494, respectively, on the `1e-7 m³/s` scale; each exceeded the
predeclared 0.01 limit. Individual accuracy and the conservation/interface
checks passed, but those do not override the failed spatial-sensitivity gates.
The 0.060 s experiment spans the approximately 0.0230 s midpoint and
0.0460 s one-way wave travel times. The original experiment and gates are in
[the plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/inertial-network-wavefront-plan.md).

| Vessel cells | Maximum pressure error | Maximum endpoint flow error | Maximum wall error | Maximum midpoint flow error |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 0.000322 | 0.04003 | 0.000964 | 0.01392 |
| 32 | 0.000322 | 0.03503 | 0.000964 | 0.03140 |
| 64 | 0.000322 | 0.02885 | 0.000964 | 0.00924 |
| 128 | 0.000322 | 0.02046 | 0.000964 | 0.00569 |

These are maximum normalized phase errors on the scales defined in the plan.
The 16→32, 32→64 and 64→128 endpoint differences were 0.03622, 0.01783
and 0.01231; midpoint differences were 0.03283, 0.04064 and 0.01494.
See the [full recorded comparison](../../validation/inertial-network-wavefront-campaign-v1/comparison.json)
and [run manifest](../../validation/inertial-network-wavefront-campaign-v1/run.json).

The first independently discretized staggered reference **failed** its own
qualification: the 1024-to-2048-cell midpoint difference was 0.00581 against
0.002. Its [failure record](../../validation/inertial-network-wavefront-reference-v1/reference.json)
is retained. A separately derived linearized distributed-vessel Laplace
reference, with analytical wavefront subtraction, subsequently qualified;
an independently assembled five-variable endpoint system passed its audit.
Its worst inversion-function error was 2.536e-6 against a 1e-5 limit, so that
check has limited margin. The [reference plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/inertial-network-wavefront-laplace-plan.md),
[reference](../../validation/inertial-network-wavefront-campaign-v1/reference.json)
and [independent audit](../../validation/inertial-network-wavefront-campaign-v1/reference-audit.json)
contain the derivation and results.

## Separate finer-grid follow-up

The [predeclared follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/inertial-network-wavefront-fine-plan.md) used
128, 256 and 512 cells with a fivefold smaller maximum network substep and
replayed the original 128-cell configuration exactly. **It also failed**:
the 128-to-256 midpoint phase difference was 0.02114, above 0.01. The
256-to-512 midpoint difference decreased to 0.00568; endpoint differences
were 0.00883 and 0.00796. Both flow errors decreased across the three grids,
and the remaining follow-up checks passed. The old-to-smaller-substep
128-cell differences were 0.00652 for endpoint flow and 0.00955 for midpoint
flow, the latter close to its 0.01 limit.

| Vessel cells | Maximum pressure error | Maximum endpoint flow error | Maximum wall error | Maximum midpoint flow error |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 0.000322 | 0.02098 | 0.000964 | 0.01524 |
| 256 | 0.000322 | 0.01214 | 0.000964 | 0.00590 |
| 512 | 0.000322 | 0.00418 | 0.000964 | 0.000213 |

The follow-up [audit](../../validation/inertial-network-wavefront-fine-campaign-v1/audit.json)
and [manifest](../../validation/inertial-network-wavefront-fine-campaign-v1/run.json)
retain inputs, source snapshots, process limits, hashes and verdict. A separate
[verification](../../validation/inertial-network-wavefront-fine-verification-v1/verification.json)
reconciled those records and reproduced the audit byte-for-byte; its passed
integrity status does not change the failed scientific status. Process limits
were 120 s, 2 GiB RSS and 256 MiB output, with 2 GiB disk headroom.

These results cover one synthetic, linearized-reference fixture. The audit
reconstructs the solid, port, volume and interface accounting from saved
histories but does not independently re-integrate nonlinear vessel stages or
the recorded stage-source work. The selected source snapshot is not a full
dependency closure. Full vessel energy accounting, nonlinear generality,
resolved 3D fluid–structure interaction, anatomical data, GPU execution and
clinical validation remain open.

The saved campaigns above predate the standalone vessel predictor-CFL fix in
`crates/hemo-solver-1d/src/lib.rs`; their source snapshots remain the authoritative
inputs for those results. The fix affects the standalone `Vessel::advance`
path, while these coupled experiments use the network advance path, which
already rechecked predictor-stage stability. The scientific verdicts have not
been revised.
