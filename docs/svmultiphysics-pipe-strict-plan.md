# Strict-tolerance converted-pipe sequence

The [earlier Stokes sequence](svmultiphysics-pipe-fsi-sequence-plan.md#observed-second-step)
accepted its second step in the solver but failed the predeclared independent
`1e-9` displacement residual gate. The solver used the maximum of an absolute
and a relative tolerance; its relative term was larger than `1e-9` at that
step. This separate prospective configuration sets the relative displacement
tolerance to zero and retains the absolute `1e-9` limit. It does not change the
earlier trace, audit result or declared acceptance criteria.

The strict mode retains the Stokes fluid, warm start, multisecant update,
80-iteration budget, time step, mesh, material and loads of that sequence.
Its traces and completion manifest identify both displacement tolerances. Each
accepted strict trace also records the final coupling guess; the independent
auditor recomputes the maximum difference from the accepted structural
displacement, checks it against `1e-9` and compares it with the solver-reported
residual. It checks configuration and state continuity as well. Existing legacy
and nonlinear modes are unchanged.
The Python audit fixture covers strict valid and changed tolerances, altered
warm start and step limit, missing or altered final guesses, inconsistent
reported residuals, the previously observed failing residual, and manifest
mismatches. A bounded coupled Rust fixture checks the actual solver's
observed tolerance and accepted residual under zero relative tolerance.

After preparing the meshes as in the [conversion guide](svmultiphysics-pipe-conversion.md),
use a new preflight output and sequence directory:

```sh
cargo build --release --locked -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe
target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  preflight_strict /tmp/heart-pipe-strict-preflight.json
timeout --signal=INT --kill-after=30s 14400s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_strict_80_sequence /tmp/heart-pipe-strict-sequence \
  2> /tmp/heart-pipe-strict-sequence.log &&
python3 scripts/audit_svmultiphysics_pipe_fsi_sequence.py \
  /tmp/heart-pipe-strict-sequence /tmp/heart-pipe-strict-sequence-audit
```

The [preflight receipt](evidence/svmultiphysics-pipe-strict-preflight.json)
confirms the strict configuration on the full converted mesh; an existing
output was rejected without modification. The [predeclared protocol](evidence/svmultiphysics-pipe-strict-predeclared.json)
pins the input hashes and full-sequence acceptance checks. The bounded strict
sequence has started using frozen source, inputs and binary ([run receipt](evidence/svmultiphysics-pipe-strict-run-start.json)); no step has yet
been accepted. Even a completed and audited
sequence would not establish physical units, matching upstream physics,
refinement, cross-solver agreement or clinical accuracy.
