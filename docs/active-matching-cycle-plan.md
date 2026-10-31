# Synthetic active-wall circulation cycle protocol

This prospective experiment runs one complete prescribed activation period
with both finite-strain 3D fiber stress and a time-varying 0D chamber, linked
through matching-interface FSI and an eight-cell 1D vessel. The `0.008 s`
period and `0.5 Pa` peak fiber coefficient are accelerated synthetic inputs,
not physiological parameters or anatomical cardiac geometry. It is a
coupling test and does not replace comparison against another solver,
refinement, periodic steady-state checks or clinical validation.

Before running, commit the implementation, record its source commit and
release executable hash, and verify the compiled sources against that commit.
Run 16 equal steps with the MacCormack vessel scheme, fixed `1e-15 m` FSI
displacement tolerance, and the example's other committed defaults. Prescribed
cellwise tension is `0.5 sin²(πt/0.008)` Pa at each endpoint; the initial
solid and fluid come from the zero-activation hydrostatic initializer.
Preserve the append-only partial event stream on failure. Limit wall time to
7200 seconds; incomplete output is not a passing cycle. Other simulations
share this machine, so elapsed time is not a speed comparison.

```sh
cargo build --release --locked -p hemo-coupling --features p2-fsi-circulation --example active_matching_cycle
sha256sum target/release/examples/active_matching_cycle
HEART_OBJECTIVE_VESSEL_CELLS=8 HEART_OBJECTIVE_VESSEL_SCHEME=maccormack \
HEART_OBJECTIVE_DISPLACEMENT_TOLERANCE=1e-15 \
timeout --signal=INT --kill-after=30s 7200s \
  target/release/examples/active_matching_cycle /tmp/heart-active-matching-cycle.json 16
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_hyperelastic_objective_active_cycle.py \
  /tmp/heart-active-matching-cycle.json /tmp/heart-active-matching-cycle-physics-audit.json
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_objective_network_replay.py \
  /tmp/heart-active-matching-cycle.json /tmp/heart-active-matching-cycle-network-audit.json
OPENBLAS_NUM_THREADS=1 python3 scripts/test_active_matching_cycle_audits.py /tmp/heart-active-matching-cycle.json
```

Acceptance requires all 16 solver steps, independent reconstruction of 3D
Stokes momentum, finite-strain and active forces/work, port flux, pressure and
volume, an independent discrete 0D/1D replay, and the stated audit guard tests.
The network replay uses the recorded substep durations and source waveform;
it is not an independent continuum solution. If the solver stops after one or
more accepted steps, retain and audit the `.partial.jsonl` prefix with the
physics auditor, but do not report a completed cycle. Failure of any declared
gate remains a failure; do not loosen its threshold after seeing results.

## Observed first attempt

The [predeclared attempt](evidence/active-matching-cycle-v1-predeclared.json)
used source commit `7bd073f759d23655c5962fbd9c43f653480c39d3` and the
recorded release binary. It stopped before the first accepted step with
`tetra GMRES iterations`; its [partial event stream](evidence/active-matching-cycle-v1-partial.jsonl)
contains an initial state and the failure. The [receipt](evidence/active-matching-cycle-v1-result.json)
records the exit and trace hash. With no accepted step, neither the cycle
physics audit nor the network replay can validate an endpoint. This attempt
failed; no completed cycle or accuracy claim follows from it.
