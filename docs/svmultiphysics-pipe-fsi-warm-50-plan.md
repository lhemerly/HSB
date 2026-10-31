# Fifty-iteration multisecant pipe experiment

The [30-iteration warm-start trial](svmultiphysics-pipe-fsi-warm-fast-plan.md#observed-result)
reduced displacement residual to `6.952220299e-8 m` but missed the `1e-9 m`
absolute tolerance. This post-observation experiment repeats its `0.5`-cap
regularized multisecant settings, initial state and physical inputs with at
most 50 iterations. Aggregate sparse, structural, harmonic and Jacobian work
reservations are increased in proportion to the iteration allowance; individual
solve limits and every physical and convergence acceptance gate remain intact.

The rebuilt probe adds [actual update-size diagnostics](svmultiphysics-pipe-fsi-update-observation.md)
and includes the separate filtered-history option, but this run selects the
regularized normal-equation path. The builds are not byte-identical. Limit wall
clock to two hours. If a step is accepted, apply the unchanged independent
reassembly audit. A failed or timed-out run is not a completed simulation; a
successful step still would not verify physical units or upstream equivalence.

After preparing the converted meshes as described in the [conversion guide](svmultiphysics-pipe-conversion.md),
run the probe with a new output path:

```sh
cargo build --release -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe --locked
timeout --signal=INT --kill-after=30s 7200s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_warm_50 /tmp/heart-pipe-fsi-50.json \
  2> /tmp/heart-pipe-fsi-50.log
```

The probe writes a result only after accepting the step. If it succeeds, run
`python3 scripts/audit_svmultiphysics_pipe_fsi_probe.py /tmp/heart-pipe-fsi-50.json /tmp/heart-pipe-fsi-50-audit.json`
with a new audit output path. Preserve stderr and the exit status on failure.

## Observed result

The run exited without convergence after 50 iterations. All 50 structural
trials passed their energy gate. The final pressure change was `0.0380 Pa`,
below `5 Pa`, but the displacement residual was `1.260938089e-9 m`, above
`1e-9 m`. At iteration 49 the residual was `1.048345056e-9 m`, still above the
limit. No step was accepted. The
[receipt](evidence/svmultiphysics-pipe-fsi-warm-50-result.json) records the
log digest and limitations.
