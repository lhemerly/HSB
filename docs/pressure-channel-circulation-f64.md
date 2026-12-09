# F64 channel feedback in the synthetic circulation

The [predeclared experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-f64-feedback-plan.md)
repeats the 24³ channel, 0D circuit and 512-cell 1D vessel study with an f64
channel. At each lattice step, its signed link transfers feed the existing
f64 0D/1D integrator; the resulting circuit pressures set the next channel
boundary. The channel starts from the archived f32 populations and retains
f32-rounded weights, relaxation and pressure-target conversions. Its
rest-population correction uses compensated f64 arithmetic. This is a
separate CPU research implementation, not a production solver or independent
physical reference.

All three runs passed their fixed conservation, source, reference, f32/f64
parity and identical-substep checks. The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-f64.json)
contains the source hashes and phase results, and an [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-f64-audit-v2.json)
reconstructed the first channel step, mass ledgers, pressure laws, ports, final
fields and reference metrics.

| Steps | f32 pressure error | f64 pressure error | f32 channel-flow error | f64 channel-flow error |
| ---: | ---: | ---: | ---: | ---: |
| 492 | 0.0000550 | 0.0000551 | 0.000812 | 0.000812 |
| 984 | 0.0000745 | 0.0000746 | 0.000933 | 0.000934 |
| 1968 | 0.0000884 | 0.0000886 | 0.001144 | 0.001148 |

Each error is the maximum over the four frozen phases against the existing
linearized continuum reference. Pressure is normalized by the initial pressure
difference and flow by `1e-7 m³/s`. **Both pressure and channel-flow errors
increase as the exchange interval shrinks in f64 as well as f32.** The
largest f32/f64 phase difference was `1.79e-7` for compartment pressure and
`3.98e-6` for channel flow on those scales. The largest final interior channel
pressure-field difference was `3.30e-5` of the pressure scale, and the largest
final velocity relative L2 difference was `2.71e-6`.

These observations argue against f32 population arithmetic alone causing the
observed circuit-pressure or channel-flow trend in this case. They do not
isolate the cause: f32-rounded weights, relaxation and target conversions are
shared, the channel timestep changes relaxation and lattice sound speed, and
the reference is linearized. The earlier sampling diagnostic also showed that
channel-flow midpoint times differ across step sizes. The results are not proof
of temporal convergence, nonlinear accuracy or a causal mechanism.

The 492/984/1968 runs took 2.74/5.22/10.28 s in single CPU processes, with peak
RSS 79,348 KiB. Scoped coupling and network tests, hardware GPU regressions
and strict Clippy passed on Rust 1.88 and 1.99; the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-f64-build.json)
contains the commands and source hashes. The largest accumulated absolute per-step aggregate f64
collision source was `7.23e-19` of initial channel mass; this does not bound
per-cell cancellation. Each run used the same bitwise 1D substep durations as
its f32 counterpart. The independent first-step population discrepancy was
at most `2.17e-19`, and final field mass reconstruction differed by at most
`5.15e-18 kg`.

This remains one fixed, aligned synthetic channel, and no general geometry,
FSI, patient or clinical acceptance follows. The original failed vessel and
Beltrami gates remain unchanged. Full trajectories, first and final f64
fields, executable, logs and source snapshots are local in
`data/direct-flow-validation/pressure-channel-circulation-f64-v2`.

The first run passed its scientific checks and audit, but its subsequent strict
Clippy validation failed on a loop-style warning. After the style correction,
the independently audited rerun produced identical step histories and first
and final fields; the [rerun record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-f64-rerun.json)
and [original failed build](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-f64-build-v1.json)
preserve that history.

A later [rounded-input isolation study](pressure-channel-circulation-rounding.md)
tested pressure conversion, relaxation rounding and normalized weights one at a
time; the increasing reference-error trend remained in all three cases.
