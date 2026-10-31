# Nonlinear-fluid converted-pipe FSI experiment

The [finite-strain nonlinear sequence](hyperelastic-nonlinear-fsi-sequence.md)
passed bounded synthetic checks. This separate experiment applies it to the
converted svMultiPhysics pipe, with the same numerical coordinates, material,
loads and coupling gates as the [Stokes sequence](svmultiphysics-pipe-fsi-sequence-plan.md).
The fluid now includes nonlinear convection, using Picard iterations with at
most ten fluid solves per coupling iteration, absolute defect `1e-15` and
relative defect `1e-6`. There is no coupling-iterate fluid warm start. Each
step allows at most 80 coupling iterations and reserves work for all ten
fluid solves per iteration; individual solve and physical acceptance limits
are unchanged. History is reset at each step.

A [preflight receipt](evidence/svmultiphysics-nonlinear-pipe-preflight.json)
records the full converted mesh, configuration and no-overwrite checks. It
does not run a coupled step or prove that runtime convergence or work
admission will succeed. The auditors distinguish nonlinear and Stokes traces,
check reported nonlinear convergence and require manifest and step modes to
match. A separate momentum auditor can independently reassemble nonlinear
fluid equations and has synthetic tests. The later partial-run audit below
applies it to the first accepted nonlinear step.

The run was later interrupted during its second step, after saving one
solver-accepted step. Its independent solid, flux and momentum checks passed,
but continuity failed for 2,540 of 8,509 rows, with maximum row-to-limit
ratio 2.499. See the [audit results](evidence/interrupted-pipe-audits.json) and
[partial-run receipt](evidence/interrupted-pipe-sequences.json).

After preparing meshes using the [conversion guide](svmultiphysics-pipe-conversion.md),
run this potentially long experiment with a new output directory and a
four-hour wall-clock limit:

```sh
cargo build --release -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe --locked
timeout --signal=INT --kill-after=30s 14400s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_nonlinear_80_sequence /tmp/heart-pipe-nonlinear-sequence \
  2> /tmp/heart-pipe-nonlinear-sequence.log &&
python3 scripts/audit_svmultiphysics_pipe_fsi_sequence.py \
  /tmp/heart-pipe-nonlinear-sequence /tmp/heart-pipe-nonlinear-sequence-audit
```

The output directory can contain incomplete data after failure or timeout;
the completion manifest is written only after five accepted steps. Preserve
the exit status, log and partial outputs. A successful sequence would still
not prove physical units, matching fluid/mesh/time formulations, refinement,
external solver agreement or clinical validity. In particular this probe
does not reproduce the upstream backflow stabilization term.
