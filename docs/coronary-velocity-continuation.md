# Velocity continuation and exact optimizer checkpoints

The fixed 5,000-call continuation reduces worst regional training velocity
error from **31.088% to 24.190%**, with pressure fields exactly unchanged.
Four regions still exceed the unchanged 20% limit. The endpoint remains
rejected; validation and reserved evaluation remain closed.

An isolated checkpoint module now preserves the complete L-BFGS state. A real
500-step replay from a saved checkpoint reproduces both model parameters and
optimizer state exactly in the recorded CPU environment.

## Fixed continuation protocol

`continue_coronary_velocity.py` initializes from the preceding
[velocity-refinement endpoint](coronary-velocity-refinement.md), SHA-256
`eedbca7e232bd68c65589f1f605b19b26e3196f0ad3b57073d47d530d79d80af`.
That earlier run did not save optimizer state, so this continuation starts
with **fresh L-BFGS history**. It is a continuation of weights, not an exact
optimizer restart across that initial boundary.

The architecture, frozen reference model and pressure kernels, training data,
normalization, objective and acceptance gates remain unchanged. The objective
penalizes each global/regional squared velocity relative L2 error above
`0.195²`, with the same small ordinary-velocity tie-break. The declared budget
is exactly 5,000 outer calls, with reports every 500 calls and selection of the
fixed final endpoint only. The run performs 10,425 closure evaluations.

The final endpoint SHA-256 is
`fa8e5c9d155594a5d41c065186b73a80772dee6b5616dfc609078ac93cd0f0bb`.

## Results

| Training measurement | Initial endpoint | After 5,000 additional calls |
| --- | ---: | ---: |
| Constraint objective | 0.296343 | 0.0327857 |
| Ordinary four-field objective | 0.0199329 | 0.0271957 |
| 0136 global velocity relative L2 | 15.642% | 19.568% |
| 0140 global velocity relative L2 | 14.421% | 19.536% |
| 0139 global velocity relative L2 | 11.912% | 19.498% |
| Worst regional velocity relative L2 | 31.088% | 24.190% |
| Maximum pressure-difference relative L2 | 4.391% | 4.391% |
| Failing velocity regions | 6 | 4 |
| All training accuracy gates pass | No | No |

The remaining failures are 0140/lad1 (22.939%) and 0139/lca0, rca1 and rca2
(24.190%, 20.435% and 20.229%). All three global velocity errors are below
20%, but their averages have worsened while the constrained regions improve.
The constraint objective continues descending through the last recorded
interval. The run does not establish convergence, a representational lower
bound or scientific acceptance.

The subsequent [exact optimizer resume](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-velocity-resume.md) restores
this final saved state and completes a newly declared 5,000-call budget under
the same gates. Its worst regional training error reaches 20.107%, still
rejected. Neither run changes clinical or native integration status.

## Checkpoint module

`coronary_lbfgs_checkpoint.py` stores typed JSON metadata and numeric NPZ tensor
arrays. It binds the model file SHA-256, parameter names/shapes/dtypes,
optimizer settings, PyTorch version, training-contract hash and normalization
hash. Tensor-file checksums, types and finite values are checked on loading.
Saved payloads are limited to 1,000 tensors and 512 MiB; metadata loading is
limited to 2 MiB. The loader checks exact state equality after restoration.

Each reporting checkpoint contains 83 tensors occupying 14,198,852 bytes before
compression. The trainer reloads every checkpoint into a new model/optimizer
pair and checks the complete state before continuing. All ten roundtrips pass.
The final checkpoint is preserved at
`data/coronary-velocity-continuation-validation/fit/optimizer-5000/`, alongside
its bound `model-5000.json` and training contract. Exact replay is verified in
the pinned four-thread CPU environment, not asserted across hardware or library
changes.

## Verification and artifacts

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-velocity-continuation-checks.json) pins
**356 sources**, with all preceding 353 unchanged. Four commands pass:
syntax, analytic checks, the full continuation and the independent audit.
Checks cover 42 existing velocity-module properties, 24 finite-difference
parameter scalars and **14 checkpoint checks**. Authored float32 and float64
optimization fixtures compare uninterrupted and restored trajectories exactly;
mismatched bindings, models/settings and corrupt tensors are rejected.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-velocity-continuation-audit.json) independently
rebuilds geometry and kernels, recomputes every reported metric and gate, and
exactly replays **33 case trajectories / 594 frames**. All pressure fields,
reference parameters and unused pressure rows remain exact. The full continuation
changes 81,819 trainable scalars. Maximum normalized float64 contraction
discrepancy is `1.51e-6`, and every final numerical realization gate passes.

The auditor additionally reloads the real step-500 checkpoint, executes calls
501 through 1,000 and obtains the archived step-1,000 model **and complete
optimizer state exactly**. Fitting takes 603.99 seconds including interpreter
startup; the audit, including that replay, takes 81.73 seconds. No new Rust,
GPU or full-workspace run is claimed.

The three-step preflight, all model/prediction reports, ten full optimizer
checkpoints, cached contexts, source snapshots, logs and independent audits
are retained under `data/coronary-velocity-continuation-validation/` and in the
private [continuation release](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-continuation-2026-10-26).
The full cardiovascular specification remains incomplete.
