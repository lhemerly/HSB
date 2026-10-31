# Continuity-gated nonlinear pipe experiment

The previous [backflow-enabled pipe run](svmultiphysics-pipe-backflow-plan.md)
passed solid, flux and momentum checks on its first saved step but failed the
independently reconstructed weak continuity limit. This experiment combines
the existing row-wise fluid acceptance with nonlinear ALE flow, backflow
stabilization and strict coupling. The gate rejects a trial; it does not
itself improve the linear solve or guarantee convergence.

## Protocol declared before the run

Use the converted svMultiPhysics pipe and the existing numerical units, with
the same nonlinear and backflow settings as the earlier experiment. The
following changes are explicit: fluid sparse relative residual target
`1e-11`, row-wise continuity limits `1e-10 + 1e-7 * row_scale`, and coupling
absolute displacement limit `1e-9` with zero relative term. Use no fluid
warm start, the existing depth-6 multisecant method with step limit `0.5`,
80 coupling iterations, up to 10 fluid solves per iteration, and five steps
of `1e-4`. Retain the original 0.2 backflow coefficient on the inlet.

Allow at most 7,200 seconds for the bounded run, using a fresh output
directory and retaining partial logs and traces. At every solver-accepted
step, independently check solid and interface consistency, the final
displacement iterate, boundary flux, each weak continuity row and nonlinear
fluid momentum including backflow. Preserve every failure and do not adjust
the criteria after seeing the result. A full five-step result also requires
the sequence state-link audit. Passing these checks would not establish a
matched svMultiPhysics comparison, spatial or temporal refinement, physical
units or clinical accuracy.

The [preflight](evidence/backflow-continuity-preflight.json) verified the
combined settings on the full converted mesh, including 320 selected inlet
faces. It did not solve a coupled step. Controlled tests of the auditor passed
valid synthetic traces and rejected missing continuity metadata, loose sparse
tolerance, an incorrect warm-start setting, wrong backflow coefficient, bad
displacement and a mismatched sequence manifest. These tests check the audit
plumbing, not the physical simulation.

The bounded run was [observed live](evidence/backflow-continuity-start.json)
after launch with source commit `83db21a46fda77f5fe04cad56d5b0c449fb5f064`;
the log showed that the coupled sequence had started, with no accepted step
at that observation. This is a timestamped observation, not a result.

The reference run will use this release binary SHA-256:
`6288a4e1f6f20e225654fd0f5c019eb3556f256b5b73ffb1c9c716fa80d54219`.
The source-file hashes and input-mesh hashes are recorded in the
[predeclared receipt](evidence/backflow-continuity-predeclared.json).

## Observed timeout

The 7,200-second run ended with timeout exit code `124` before accepting its
first step. Its final completed coupling iteration was 29, with displacement
change `2.8893e-8` against the declared `1e-9` limit. The output directory
contains no saved step or sequence manifest, so there is no accepted state to
audit independently. The [timeout record](evidence/backflow-continuity-timeout.json)
pins the binary, log, exit code and predeclared protocol. The 80-iteration
limit was not reached; this result does not show that the configuration can
never converge, and it does not establish an FSI solution or accuracy.

## Reproduction

After preparing the inputs using the [conversion guide](svmultiphysics-pipe-conversion.md):

```sh
cargo build --release -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe --locked
timeout --signal=INT --kill-after=30s 7200s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_backflow_continuity_80_sequence /tmp/heart-backflow-continuity-sequence \
  2> /tmp/heart-backflow-continuity-sequence.log
```

The sequence writes a manifest only after all five solver steps are accepted.
Audit the saved steps separately even if the run is interrupted; the sequence
auditor requires the complete manifest.
