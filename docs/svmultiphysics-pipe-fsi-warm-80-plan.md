# Eighty-iteration multisecant pipe experiment

The [50-iteration warm-start trial](svmultiphysics-pipe-fsi-warm-50-plan.md#observed-result)
reached displacement residual `1.048345056e-9 m` at iteration 49 but did not
meet the `1e-9 m` tolerance in 50 iterations. This post-observation experiment
uses the [extended standalone entry point](hyperelastic-fsi-extended-iterations.md)
with a maximum of 80 iterations, the same `0.5`-cap regularized multisecant
settings, initial state and physical inputs. Increase aggregate work
reservations in proportion to the iteration allowance, while preserving every
per-solve limit and physical and convergence acceptance gate.

Record update sizes and set a two-hour wall-clock limit. If a step is accepted,
apply the unchanged independent reassembly audit. Failure or timeout does not
constitute a completed simulation. Even one accepted step would not establish
physical units, upstream equivalence or clinical validity. The source was
rebuilt to call the explicit extended entry point.

After preparing the meshes as in the [conversion guide](svmultiphysics-pipe-conversion.md),
run with a new output path:

```sh
cargo build --release -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe --locked
timeout --signal=INT --kill-after=30s 7200s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_warm_80 /tmp/heart-pipe-fsi-80.json \
  2> /tmp/heart-pipe-fsi-80.log
```

The probe writes a result only after accepting the step. If it succeeds, run
`python3 scripts/audit_svmultiphysics_pipe_fsi_probe.py /tmp/heart-pipe-fsi-80.json /tmp/heart-pipe-fsi-80-audit.json`
with a new audit output path. Preserve stderr and the exit status on failure.

## Observed result

The solver accepted one coupled step at iteration 51, with displacement
residual `6.9185e-10` against `1e-9` and pressure change `0.01443` against
`5` in the probe numerical units. The independent
[solid and interface audit](evidence/svmultiphysics-pipe-fsi-warm-80-audit.json)
passed its declared checks. The audit explicitly requires the reported displacement residual to be at
most `1e-9` and checks residual magnitudes for nonnegative values. The
[receipt](evidence/svmultiphysics-pipe-fsi-warm-80-result.json) records
solver diagnostics and digests; the complete
[compressed trace](evidence/svmultiphysics-pipe-fsi-warm-80-trace.json.gz)
can be audited with the command above after decompression. This is one
converted-pipe step, without established source units, mesh/time refinement,
an upstream solver comparison or clinical validation.
