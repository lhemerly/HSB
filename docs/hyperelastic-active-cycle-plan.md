# Finite-strain synthetic activated-cycle protocol

This prospective run exercises the finite-strain hydrostatic initializer,
objective interface, Stokes FSI and 0D/1D circulation together. The small
synthetic fixture uses a deliberately accelerated `0.008 s` activation period;
it is neither anatomical nor a physiological cardiac cycle. It is an integration
test, not the matched external comparison described in the
[suite review](external-fsi-comparison.md#additional-cardiac-suite-reference-ambit).

Before running, freeze the source commit and release executable hash. Run 32
steps, eight 1D cells with MacCormack fluxes, displacement tolerance `1e-15 m`
and objective velocity tolerance `5e-9 m/s`. Preserve both the complete trace
and the append-only partial trace, including failures. Use a fresh output path
and at most 7200 seconds of wall time; timeouts are incomplete runs, not passed
cycles. Other experiments share this machine, so elapsed time is not a speed
comparison.

```sh
cargo build --release --locked -p hemo-coupling --features p2-fsi-circulation --example hyperelastic_objective_active_cycle
sha256sum target/release/examples/hyperelastic_objective_active_cycle
HEART_OBJECTIVE_VESSEL_CELLS=8 HEART_OBJECTIVE_VESSEL_SCHEME=maccormack \
HEART_OBJECTIVE_STEP_VELOCITY_TOLERANCE=5e-9 HEART_OBJECTIVE_DISPLACEMENT_TOLERANCE=1e-15 \
timeout --signal=INT --kill-after=30s 7200s \
  target/release/examples/hyperelastic_objective_active_cycle /tmp/heart-finite-active-cycle.json 32
python3 scripts/audit_hyperelastic_objective_active_cycle.py /tmp/heart-finite-active-cycle.json /tmp/heart-finite-active-cycle-audit.json
python3 scripts/audit_objective_network_replay.py /tmp/heart-finite-active-cycle.json /tmp/heart-finite-active-cycle-network-audit.json
```

Acceptance requires all 32 solver steps and both independent checks: the
finite-strain solid, 3D Stokes momentum, port/volume and pressure reconstruction,
and the separate discrete 0D/1D replay. The latter reuses recorded substeps and
sources and is not a continuum reference. If the solver fails after an accepted
prefix, retain and audit that prefix using the finite-strain auditor with the
`.partial.jsonl` path; this does not constitute completion. No tolerance will
be loosened after observing a result. Even a pass will not establish mesh/time
convergence, periodic steady state, physiological accuracy or clinical validity.
