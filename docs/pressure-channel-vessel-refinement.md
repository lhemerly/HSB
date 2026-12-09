# 1D vessel refinement in the synthetic multiscale model

The [first fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-vessel-refinement-plan.md)
held the 24³ channel, circuit and initial state fixed while refining the nonlinear
1D vessel from 16 to 128 cells. Each run passed its individual reference and
conservation checks, and maximum port-flow error against the previously frozen
linear reference fell from 0.02708 to 0.00836 on the `1e-7 m³/s` scale. The
campaign **failed** its predeclared phase-sensitivity gate: the maximum
64-to-128-cell port-flow change was 0.01315, above the 0.01 limit. The
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vessel-refinement-audit.json)
reproduced that failure and the mass and field ledgers. The failed
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vessel-refinement.json) is retained.

| 1D cells | Maximum normalized port-flow reference error | CPU process wall |
| --- | ---: | ---: |
| 16 | 0.02708 | 4.586 s |
| 32 | 0.02430 | 4.579 s |
| 64 | 0.01520 | 4.668 s |
| 128 | 0.00836 | 4.658 s |

A [separately specified finer follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-vessel-fine-plan.md)
used the same channel and physics with 128, 256 and 512 vessel cells and a
smaller `0.000025 s` maximum 1D/circuit step. The prior 128-cell case at
`0.000125 s` was replayed exactly as a time-control case. The finer study met
its own fixed checks; it does **not** change the earlier failed verdict.

| 1D cells | Maximum normalized port-flow reference error | CPU process wall |
| --- | ---: | ---: |
| 128 | 0.009296 | 4.709 s |
| 256 | 0.003259 | 4.569 s |
| 512 | 0.000721 | 4.678 s |

For the finer cases, the maximum four-phase port-flow changes were 0.007156
from 128 to 256 cells and 0.003057 from 256 to 512 cells, both normalized by
`1e-7 m³/s`. The 128-cell time-control difference was 0.006695 on that same
scale: it is below the declared 0.01 bound but is material relative to the
spatial differences. The finest reference discrepancy is about
`7.21e-11 m³/s` on the prescribed phases. The reference is linearized and its
wavefront-inversion check has limited margin; these figures do not isolate
nonlinear model error or establish convergence for other configurations.

The initial finer run recorded equal substep *counts*, which alone could not
prove equal durations. A [separate trace plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-substep-trace-plan.md)
added a bounded observation to `NetworkAdvance`: advances of at most 64 steps
expose their complete accepted durations; longer advances report no trace.
A replay matched all four earlier histories and final channel fields exactly.
The 128/256/512-cell small-step runs each recorded ten steps per lattice
interval, and their duration arrays matched bit-for-bit at all 492 intervals.
The [independent trace audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vessel-trace-audit.json)
reconstructs the schedules, fields, circuit and network ledgers, reference
metrics and gates. It verifies the earlier failed campaign remains failed. The
[trace campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vessel-trace.json) records the
source and binary hashes and resource measurements; raw fields, full histories
and traces are local in
`data/direct-flow-validation/pressure-channel-vessel-trace-v1`. The pre-trace
[finer campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vessel-fine-pretrace.json) remains
available with its original evidence.

Network and coupling tests, including the bounded trace behavior, and strict
Clippy passed on Rust 1.88 and 1.99; workspace and formatting checks passed on
Rust 1.99. Commands and source hashes are in the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vessel-trace-build.json).
The maximum recorded RSS in the traced campaign was 30,484 KiB; the campaign
took 23.39 s including build. This is one synthetic CPU configuration with an
approximate linear reference. It does not validate general anatomy, nonlinear
physical accuracy, GPU execution, moving walls or clinical use. The original
Beltrami pressure-refinement and legacy coupling failures remain unresolved.
