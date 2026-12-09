# Spatial response decoder checkpoint

The subsequent [full comparison](coronary-spatial-fit.md) is now complete and
independently audited. The text below preserves the earlier preflight scope.

At the preflight checkpoint, the geometry-only residual decoder was implemented
as a Python research module and its analytic and independent smoke audits passed.
**The planned 3,000-update comparison had not run**, so no accuracy improvement
or accepted model was claimed. That checkpoint preserved the work without opening new
validation or reserved evaluation fields.

## Contract and comparison

The initializer is the frozen [nonlinear refinement](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-feature-refinement.md),
model SHA-256 `9279c4749c67273feb868ef9e8d16f9f738a5379442aa959506b9db20e140d24`.
All 205,028 original parameters remain frozen. Two residual MLPs add 84,516
trainable parameters; their final layers start at zero, reproducing all 54
initializer frames exactly. The existing flow and pressure-history contraction,
ordinary global/regional objective, normalization and acceptance gates remain
unchanged.

Both arms receive the same static raw geometry and frozen geometry latents,
with identical decoder shapes and initial coefficients. The Fourier arm also
receives sine/cosine features at frequencies 1, 2, 4, 8, 16 and 32 for canonical
position, wall distance and inlet distance. The corresponding 60 channels are
zero in the plain control. Interior truth fields, case IDs and boundary histories
do not enter the geometry cache. The implementation preserves the original
pressure-offset invariance and zero-boundary response.

The current runner uses paired case schedules, deterministic CPU PyTorch and
fresh Adam optimizers. Nonlinear prefixes use an initial learning rate of
0.001; final heads use 0.0001. Both decay by cosine to one tenth, with gradient
clipping at 1. Full runs use fixed endpoints, selecting the lowest ordinary
score among training-gate passers. If neither passes, the lowest-score endpoint
is retained only as a rejected diagnostic. Only a frozen training-passing
candidate may open the existing validation case. Reserved evaluation remains
unacquired.

## Evidence at this checkpoint

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-checks.json) pins **343 source
files**, including all preceding 340 unchanged, and three successful commands:
syntax, analytic checks and an independent audit of the current smoke run.
The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-audit.json) verifies 59 spatial checks,
18 original operator checks, 24 reported case trajectories, exact initial and
endpoint replays, frozen-base identity, serialized kernels and independent
float64 contraction. Maximum contraction discrepancy is below `1.48e-6` in
normalized output units. The audit also independently recomputes the descriptor,
geometry stages, losses, regional metrics and selection.

Two separate three-update-per-arm smoke runs are retained:

| Smoke run | Plain worst regional velocity error | Fourier worst regional velocity error | Purpose |
| --- | ---: | ---: | --- |
| Uniform learning rate 0.001 | 120.88% | 141.46% | Initial numerical/export preflight; large first-step overshoot. |
| Grouped learning rates | 41.694% | 41.719% | Current numerical/export preflight with a smaller final-head step. |

Neither reaches the 20% velocity gate. Three updates establish execution and
serialization behavior only; they do not establish convergence or the value
of Fourier features. Both runs preserve their exact source snapshots, initial
coefficients, predictions, logs and audit records. The earlier frozen model's
worst regional error is 40.740%.

Artifacts are under `data/coronary-spatial-validation/` in the private
[checkpoint release](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-2026-10-26).
No Rust sources, native CPU/Vulkan inference or service integration changed.
No new Cargo, hardware, clinical or full-system acceptance is claimed.

## Remaining work

The next step at preflight was the fixed 3,000-update paired comparison and its
independent audit, now recorded in the subsequent report. A passing training candidate
would still require validation, verified physical units and timestamps, full
volume/native inference, intervention generalization and conservative stateful
0D/1D/3D integration. The complete system remains unfinished.
