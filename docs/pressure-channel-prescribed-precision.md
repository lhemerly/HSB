# Prescribed-pressure channel precision diagnostic

The [predeclared diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-exchange-prescribed-precision-plan.md)
replays the saved 512-cell joint-circulation experiment's channel using its
exact initial f32 populations and recorded compartment pressures as prescribed
boundary conditions. Each f32 replay reproduced the original channel's complete
transfer, collision-source and mass histories and its final field exactly. A
separate f64 channel implementation then used the same pressure history,
f32-rounded weights, relaxation and pressure targets. The f64 rest-population
correction uses compensated f64 arithmetic. The [campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-prescribed-precision.json),
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-prescribed-precision-audit.json)
and [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-prescribed-precision-build.json)
record inputs, sources, checks, timing and results.

| Steps | Maximum f32 flow error | Maximum f64 flow error | Maximum f32–f64 flow difference, all steps | Final pressure difference | Final velocity difference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 492 | 0.000812 | 0.000812 | 1.04e-6 | 3.37e-6 | 6.15e-7 |
| 984 | 0.000933 | 0.000934 | 2.08e-6 | 9.48e-6 | 1.33e-6 |
| 1968 | 0.001144 | 0.001148 | 4.47e-6 | 3.30e-5 | 2.76e-6 |

The two flow-error columns are maxima over four phase samples against the
previous linear reference. Flow values use the prescribed `1e-7 m³/s` scale;
final pressure is the maximum interior difference normalized by the initial
pressure difference, and final velocity is relative L2. Flow differences are
small compared with the reference errors, and the f64 channel preserves the
increasing reference-error trend under these **fixed** pressure histories.
This argues that f32 population evolution alone does not explain the channel
flow trend in this replay. It does not isolate the source of the pressure
trend: the circuit was not re-evolved, and the final spatial pressure
comparison is a different observable from compartment-pressure sensitivity.
The pressure-field discrepancy itself grows with the step count.

All cases met the predeclared f32/f64 consistency, population, Mach and
channel-mass checks. The independent audit reconstructed every population and
both transfers for the first f64 step, checked the complete saved channel mass
ledgers and final fields, and recomputed the comparisons. The maximum
first-step population discrepancy was `2.17e-19`; the maximum independently
reconstructed final channel-mass discrepancy was `1.86e-18 kg`. The f64
collision correction's absolute aggregate source was about `1.5e-23` to
`3.3e-23 kg`, while the f32 totals were `4.9e-15` to `1.7e-14 kg`. These
are aggregate-per-step ledgers, not per-cell bounds.

The three single-process runs took 5.03, 9.87 and 19.39 s, with peak process RSS
79,396 KiB. Rust 1.88 and 1.99 passed the scoped solver tests and strict Clippy;
formatting also passed. This is a CPU prescribed-boundary diagnostic, not an
independent nonlinear reference or a fully coupled f64 simulation. The original
failed vessel and Beltrami gates remain unchanged, and no anatomical or clinical
validation follows. Raw trajectories, first and final fields, executable and
source snapshots are local in
`data/direct-flow-validation/pressure-channel-prescribed-precision-v1`.

A subsequent [f64 feedback experiment](pressure-channel-circulation-f64.md)
also re-evolves the existing circuit and vessel using f64 channel transfers;
it preserves the increasing pressure and flow reference-error trends.
