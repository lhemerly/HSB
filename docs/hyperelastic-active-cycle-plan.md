# Finite-strain synthetic activated-cycle protocol

This prospective run exercises the finite-strain hydrostatic initializer,
objective interface, Stokes FSI and 0D/1D circulation together. The small
synthetic fixture uses a deliberately accelerated `0.008 s` activation period;
it is neither anatomical nor a physiological cardiac cycle. It is an integration
test, not the matched external comparison described in the
[suite review](external-fsi-comparison.md#additional-cardiac-suite-reference-ambit).
Activation here is the prescribed time-varying elastance of a 0D chamber;
the finite-strain 3D solid is passive and receives no active myocardial stress.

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

## Observed result

The predeclared run used source commit `918a432fdcfce58298bdd62fb2a2434f73ba108c`;
the [frozen record](evidence/hyperelastic-active-cycle-predeclared.json)
includes the release executable hash and parameters. Before execution, 1,000
Rust, Cargo and audit files matched their committed Git blobs. The solver
completed 32 steps, with 128 FSI probes. Both the independent
[finite-strain/flow audit](evidence/hyperelastic-active-cycle-audit.json) and
[0D/1D discrete replay](evidence/hyperelastic-active-cycle-network-audit.json)
passed. The largest reconstructed free solid residual was `2.47e-16 N`,
largest 3D momentum reassembly error was `1.28e-22 N`, and largest reconstructed
total volume deviation was `1.66e-24 m³`. These numbers measure the stated
discrete checks on this fixture, not physical accuracy.

The [compressed trace](evidence/hyperelastic-active-cycle-trace.json.gz) and
[partial event stream](evidence/hyperelastic-active-cycle-partial.jsonl.gz)
were checked for gzip integrity, raw SHA-256 and matching accepted states.
The raw trace SHA-256 is
`a8427111787c20a3f29556959d97377e38c094b9aa4666d4bf6f2596cdd93fad`.
The finite-strain audit accepted the original and rejected altered force,
displacement, fluid velocity, port volume, pressure and total volume in
[guard tests](evidence/hyperelastic-active-cycle-audit-guards.txt). The
[network replay guards](evidence/hyperelastic-active-cycle-network-guards.json)
rejected altered area, flow, volume and substep duration. The comparison with
an external suite, spatial and time refinement, and convergence across
repeated cycles remain open.
