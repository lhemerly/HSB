# Objective cycle tolerance experiment

The `objective_active_cycle` research fixture accepts two optional environment
variables: `HEART_OBJECTIVE_STEP_VELOCITY_TOLERANCE` sets the objective
step's absolute L2 velocity mismatch tolerance (default 1e-12 m/s), and
`HEART_OBJECTIVE_DISPLACEMENT_TOLERANCE` sets the FSI displacement tolerance
(default 1e-14 m). The output records both values. For example:

```sh
HEART_OBJECTIVE_STEP_VELOCITY_TOLERANCE=5e-9 \
HEART_OBJECTIVE_DISPLACEMENT_TOLERANCE=1e-15 \
cargo +1.88.0 run --release -p hemo-coupling --features p2-fsi-circulation \
  --example objective_active_cycle -- /tmp/heart-cycle.json 128
```

The fixture writes endpoint observations and a completion or failure marker
to a separate JSONL file. Its output also records each accepted FSI diagnostic,
the objective correction state and mismatch, interface face nodes and initial
solid force so that interface work can be reconstructed. The settings only
change this fixture; the ordinary FSI acceptance rules remain in force.

With the original 1e-12 m/s mismatch bound, the 32-step run stopped after
2 ms. Allowing 2e-10 m/s completed the 8 ms synthetic period at 32 steps; a
1e-10 m/s bound still failed at the ninth step. At a common 5e-9 m/s bound,
32-, 64-, 128- and 256-step runs completed both with the original 1e-14 m
and the tighter 1e-15 m displacement tolerance. All accepted steps in these
runs used the uncorrected objective transfer. This does not resolve the
fixed-point failure with stricter transfer tolerances.

Independent scripts reconstruct 3D momentum, solid dynamics, port flux and
volume, pressure, wall-velocity history and fluid/solid interface work. For
the 32-step, 2e-10 m/s case, the largest per-step fluid/solid temporal work
difference was 7.45e-19 J, compared with peak solid interface work of
2.99e-18 J. At 256 steps, the 5e-9 m/s, 1e-14 m case reached a maximum
endpoint wall mismatch of 9.99e-10 m/s against the separate 1e-9 m/s wall
gate; tightening the displacement tolerance to 1e-15 m reduced that maximum
to 2.31e-10 m/s. These are absolute numerical checks, not established
acceptable errors for a physiological application.

For the tighter displacement runs at common shared times, the maximum
fluid-velocity differences normalized by the larger sampled peak were 3.09%,
1.57% and 0.79% for 32-to-64, 64-to-128 and 128-to-256 steps. Corresponding
solid-velocity differences were 4.34%, 4.19% and 2.43%. This comparison does
not establish an error bound or convergence order. The accelerated fixture is
not anatomical or clinical validation, and its work and tolerance sensitivity
remain limitations.

The [validation record](../../validation/objective-cycle-tolerance-v1/run.json)
contains the inputs, traces, source snapshots, independent audits, failed
runs and shared-time comparisons. The [earlier diagnostic](objective-fsi-diagnostic.md)
records the strict-tolerance failure and rejected solver experiments.

The fixture now permits up to 1024 steps. At the same 5e-9 m/s transfer and
1e-15 m displacement tolerances, both 512- and 1024-step runs completed.
Their maximum shared-time differences relative to the sampled peak were 0.198%
for fluid velocity and 1.29% for solid velocity. The 1024-step wall mismatch
reached 9.82e-10 m/s against its 1e-9 m/s gate, so it should not be treated as
a tolerance-insensitive solution.

At the same 5e-9 m/s transfer bound, reducing the displacement tolerance from
1e-15 m to 1e-16 m at 512 steps reduced maximum wall mismatch from
9.51e-10 to 1.03e-10 m/s. The maximum shared-time differences between those
runs were 0.095% of sampled peak solid velocity and 0.95% of sampled peak
wall velocity. [Refinement evidence](../../validation/objective-cycle-refinement-v1/run.json)
records the exact traces and independent audits. This sensitivity still
requires consideration alongside time-step differences and interface work.

At 1024 steps, tightening displacement tolerance from 1e-15 to 1e-16 m
reduced maximum endpoint wall mismatch from 9.82e-10 to 1.51e-10 m/s. The
two same-grid runs differed by 0.316% of sampled peak solid velocity and
1.14% of sampled peak wall velocity. With the tighter displacement setting at
both resolutions, the 512-to-1024 differences were 0.198% for fluid velocity,
1.32% for solid velocity and 1.29% for wall velocity. The difference between
tolerance settings is therefore material when interpreting the wall result.

A separate [0D/1D discrete replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/objective-network-replay.md) now checks
the accepted vessel and compartment updates for the 32-, 128- and 256-step
fixture runs. It does not replace continuum or physiological validation.
