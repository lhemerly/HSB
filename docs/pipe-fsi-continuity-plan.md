# Moving-wall FSI with continuity acceptance

The previously declared [weak continuity check](svmultiphysics-pipe-continuity-plan.md)
failed on the first three saved Stokes FSI steps. The subsequent
[fixed-wall controls](pipe-continuity-control-plan.md) passed the same row
limits with a tighter sparse solve, both with and without the solver gate.
Those controls do not establish the outcome on a moving mesh.

This separate prospective experiment keeps the converted pipe, numerical
loads, material, backward-Euler Stokes fluid, warm-started multisecant
coupling, five `1e-4` steps, 80-iteration limit and resource reservations of
the [strict sequence](svmultiphysics-pipe-strict-plan.md). It changes the
fluid sparse relative tolerance from `1e-9` to `1e-11` and enables the
solver's row-wise continuity acceptance with absolute limit `1e-10` and
relative limit `1e-7`. The strict absolute `1e-9` coupling displacement gate
remains in force. This is a new experiment; previous traces and acceptance
results are not changed.

Before running, require a full-mesh preflight and a new output directory.
The solver checks continuity during every fluid solve, and may reject a
tentative coupling iteration before writing a step. Preserve the error and
partial outputs if that happens. For every accepted step, separately audit
solid/interface consistency and state links, the recorded final coupling
guess, boundary flux, analytic weak continuity and fluid momentum. A full
success requires all five steps and all these independent checks to pass;
the sequence summary alone covers only solid/interface and state links. Keep
the limits and work budgets unchanged on failure. Neither this trial nor a
passing fixed-wall control establishes source units, refinement, matching
upstream physics, external agreement or clinical validity.

```sh
cargo build --release --locked -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe
target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  preflight_continuity /tmp/heart-fsi-continuity-preflight.json
timeout --signal=INT --kill-after=30s 14400s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_continuity_80_sequence /tmp/heart-fsi-continuity-sequence \
  2> /tmp/heart-fsi-continuity-sequence.log
```

Full-mesh [preflight](evidence/pipe-fsi-continuity-preflight.json) passed in
both debug and release builds with matching configuration records; an existing
output was rejected unchanged. The [predeclared protocol](evidence/pipe-fsi-continuity-predeclared.json)
and [run receipt](evidence/pipe-fsi-continuity-start.json) bind the frozen
source, binary and inputs. The bounded sequence was interrupted during step four; see the [partial-run receipt](evidence/interrupted-pipe-sequences.json).

## Observed first step

The solver accepted the first step at iteration 42. The independent [solid
and interface audit](evidence/pipe-fsi-continuity-step-001-solid-audit.json)
reconstructed a displacement residual of `7.6840e-10`, below the declared
`1e-9` limit. The [continuity audit](evidence/pipe-fsi-continuity-step-001-continuity-audit.json)
passed all 8,509 pressure rows, with maximum row-to-limit ratio `0.02521`.
The separate [flux](evidence/pipe-fsi-continuity-step-001-flux-audit.json) and
[momentum](evidence/pipe-fsi-continuity-step-001-momentum-audit.json) checks
passed; the momentum audit used the recorded mesh velocities. The [receipt](evidence/pipe-fsi-continuity-step-001-result.json)
hashes the [compressed trace](evidence/pipe-fsi-continuity-step-001-trace.json.gz)
and reports. This is one checked numerical step, not acceptance of the
five-step sequence, matching upstream physics, refinement or clinical accuracy.

## Observed second step

The solver accepted step two at iteration 47. The independent [solid and
interface audit](evidence/pipe-fsi-continuity-step-002-solid-audit.json)
reconstructed a displacement residual of `9.4815e-10`, below `1e-9`, and
verified the preceding state link. The [continuity audit](evidence/pipe-fsi-continuity-step-002-continuity-audit.json)
passed all 8,509 pressure rows, with maximum row-to-limit ratio `0.01537`.
The [flux](evidence/pipe-fsi-continuity-step-002-flux-audit.json) and
[momentum](evidence/pipe-fsi-continuity-step-002-momentum-audit.json) checks
passed; momentum used the recorded mesh velocities. The [receipt](evidence/pipe-fsi-continuity-step-002-result.json)
hashes the [compressed trace](evidence/pipe-fsi-continuity-step-002-trace.json.gz)
and reports. These are two checked steps, not acceptance of the five-step
sequence, matching upstream physics, refinement or clinical accuracy.

## Observed third step

The solver accepted step three at iteration 39. The independent [solid and
interface audit](evidence/pipe-fsi-continuity-step-003-solid-audit.json)
reconstructed a displacement residual of `8.7476e-10`, below the `1e-9`
limit, and verified the preceding state link. The [continuity audit](evidence/pipe-fsi-continuity-step-003-continuity-audit.json)
passed all 8,509 pressure rows, with maximum row-to-limit ratio `0.07220`.
Separate [flux](evidence/pipe-fsi-continuity-step-003-flux-audit.json) and
[momentum](evidence/pipe-fsi-continuity-step-003-momentum-audit.json) checks
passed, the latter using recorded mesh velocities. The [receipt](evidence/pipe-fsi-continuity-step-003-result.json)
hashes the [compressed trace](evidence/pipe-fsi-continuity-step-003-trace.json.gz)
and reports. These are three checked steps; the five-step sequence, matching
upstream physics, refinement and clinical validation remain open.
