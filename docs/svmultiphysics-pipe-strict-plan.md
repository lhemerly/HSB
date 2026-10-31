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
sequence started using frozen source, inputs and binary ([run receipt](evidence/svmultiphysics-pipe-strict-run-start.json)).

## Observed first step

The solver accepted step one at iteration 51. The independent [solid and
interface audit](evidence/pipe-strict-step-001-solid-audit.json) reconstructed
a displacement residual of `6.9185e-10`, below the declared `1e-9` limit.
The separate [flux](evidence/pipe-strict-step-001-flux.json) and
[momentum](evidence/pipe-strict-step-001-momentum.json) checks passed. The
separately declared [row-wise continuity check](evidence/pipe-strict-step-001-continuity.json)
failed for 3,372 of 8,509 pressure rows, with a maximum row limit ratio of
`5.5863`. The solver accepted the step, but it did not pass all independent
checks. The [result receipt](evidence/pipe-strict-step-001-result.json) hashes
the [compressed trace](evidence/pipe-strict-step-001-trace.json.gz) and audit
reports. The solver later accepted step four, which passed independent solid, flux and momentum checks but failed continuity in 2,060 rows. The sequence was interrupted; the [audit receipt](evidence/interrupted-pipe-audits.json) preserves the results. The separate
[continuity-gated sequence](pipe-fsi-continuity-plan.md) tests a tighter fluid
solve on moving geometry.

## Observed second step

The solver accepted step two at iteration 47. Its [solid and interface audit](evidence/pipe-strict-step-002-solid-audit.json)
reconstructed a displacement residual of `7.7552e-10`, below `1e-9`. The
[flux](evidence/pipe-strict-step-002-flux-audit.json) and
[momentum](evidence/pipe-strict-step-002-momentum-audit.json) checks passed;
the momentum audit used recorded mesh velocities. The independently declared
[continuity audit](evidence/pipe-strict-step-002-continuity-audit.json) failed
in 1,020 of 8,509 pressure rows, with a maximum row-to-limit ratio of `2.168`.
The [result receipt](evidence/pipe-strict-step-002-result.json) binds the
[compressed trace](evidence/pipe-strict-step-002-trace.json.gz) and reports.
This step is not accepted by all independent checks.

## Observed third step

The solver accepted step three at iteration 51. The [solid and interface audit](evidence/pipe-strict-step-003-solid-audit.json)
reconstructed a displacement residual of `7.1178e-10`, below `1e-9`. The
[flux](evidence/pipe-strict-step-003-flux-audit.json) and
[momentum](evidence/pipe-strict-step-003-momentum-audit.json) checks passed;
the momentum audit used recorded mesh velocities. The independently declared
[continuity audit](evidence/pipe-strict-step-003-continuity-audit.json) failed
in 3,541 of 8,509 pressure rows, with a maximum row-to-limit ratio of `3.687`.
The [result receipt](evidence/pipe-strict-step-003-result.json) binds the
[compressed trace](evidence/pipe-strict-step-003-trace.json.gz), reports and
auditor hashes. This step is not accepted by all independent checks.

Even a completed and audited sequence would not establish physical units,
matching upstream physics, refinement, cross-solver agreement or clinical
accuracy.
