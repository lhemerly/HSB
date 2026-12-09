# Nonlinear velocity refinement with frozen pressure

An isolated velocity-response module now permits nonlinear spatial refinement
without changing the existing pressure response. Its fixed 1,000-call fit
reduces worst regional training velocity error from **34.127% to 31.088%**.
All pressure predictions remain exactly unchanged. **The model still fails
the 20% regional acceptance gate**, so validation and reserved evaluation remain
closed. The full cardiovascular system remains incomplete.

## Module and interfaces

`coronary_velocity_response.py` wraps the existing Fourier spatial model as an
immutable reference. It reuses the same geometry-only contexts, boundary-history
inputs and response contraction. Independent copies of the two spatial MLPs
learn velocity kernels, including their nonlinear prefixes. Pressure kernels
are cached from the reference model and substituted before contraction.

The `context`, `kernels`, `forward`, `export` and strict `load_model` interfaces
remain separate from fitting and transport. The new serialized schema is
`hemo-coronary-velocity-response-v1`. Contexts bind the complete reference-model
fingerprint and enforce the existing 8,192-point / 31-outlet limits.

The original four-output linear layout is retained so initialization reproduces
all fields exactly. Its unused pressure-output rows receive zero gradients and
must stay unchanged. Of 84,516 optimizer parameter scalars, 1,161 are those
unused rows; 83,355 can affect velocity. The complete 289,544-parameter reference
is frozen. No new anatomical labels, CFD field inputs or phase indices enter
inference. This remains a Python research module without native/service wiring.

## Training protocol

`refine_coronary_velocity.py` starts from the preceding Fourier affine-head
selection. It minimizes the mean squared positive excess of each of the three
global and eleven regional **squared velocity relative L2 errors** over
`0.195²`, plus `0.01` times the ordinary velocity-only objective. The stricter
19.5% training target provides margin below the unchanged 20% acceptance gate.
There is no denominator floor in the constraint terms. Training labels define
their denominators and never enter inference features.

The full-batch optimizer uses L-BFGS with learning rate 1, history 20,
`max_iter=1`, `max_eval=8`, strong-Wolfe line search and tolerances `1e-9` /
`1e-12`. It makes exactly 1,000 outer calls and 2,081 closure evaluations.
Reports and serialized models are preserved every 100 calls. Only the fixed
final endpoint is considered, without intermediate validation-driven selection.
All global/regional accuracy gates and exported numerical realization must pass
before any validation field load.

## Results

| Training measurement | Initial shared model | Refined velocity endpoint |
| --- | ---: | ---: |
| Constraint objective | 0.451352 | 0.296343 |
| Ordinary four-field objective | 0.0131125 | 0.0199329 |
| 0136 global velocity relative L2 | 12.559% | 15.642% |
| 0140 global velocity relative L2 | 12.337% | 14.421% |
| 0139 global velocity relative L2 | 8.734% | 11.912% |
| Worst regional velocity relative L2 | 34.127% | 31.088% |
| Maximum pressure-difference relative L2 | 4.391% | 4.391% |
| All training accuracy gates pass | No | No |

The constraint objective improves, but average error worsens. Six regions fail:
0136/rca1 (20.467%), 0140/lad1 (31.088%), and 0139/lca0, rca1, rca2 and rca3
(28.905%, 22.648%, 23.057% and 21.461%). This is not an accepted replacement
for the existing model. The endpoint SHA-256 is
`eedbca7e232bd68c65589f1f605b19b26e3196f0ad3b57073d47d530d79d80af`.

A separate [feature-capacity diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-velocity-feature-capacity.json)
fits only 0140/lad1 over the initial and updated nonlinear features. Its numerical
affine minimum falls from **30.481% to 28.731%**, with all 1,110 nonzero columns
retained in both cases. Three SVD cutoffs yield identical solutions; scaled
condition numbers are 2,933 and 3,093. Independent reversed-row QR / `gelsd`
solves agree within `6.1e-16` in weighted fitted predictions.

Thus the nonlinear features improved their fit capacity, but the updated frozen
space still cannot meet the 20% regional gate in this numerical diagnostic.
Further final-layer reweighting alone is insufficient. The next experiment
needs further nonlinear representation improvement, with any additional fitting
budget or capacity change declared before training. The regional minima are
training-only float64 diagnostics, not transferable models or formal
interval-arithmetic infeasibility proofs.

## Verification and preservation

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-velocity-refinement-checks.json) pins
**353 sources**, with all preceding 350 unchanged. Four commands pass: syntax,
42 module/optimizer checks plus 24 finite-difference parameter scalars,
the full fit, and the independent audit. The largest gradient discrepancy is
`4.16e-8`. Fitting takes 130.21 seconds including interpreter startup; auditing
takes 14.06 seconds. No Rust, GPU or full-workspace rerun is claimed.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-velocity-refinement-audit.json) independently
reconstructs geometry and kernels, checks every model and all metrics, exactly
replays **33 case trajectories / 594 frames**, verifies unchanged pressure
throughout and confirms the final rejection. Maximum independent float64
contraction discrepancy over the complete history is `1.54e-6`; all final
numerical realization gates pass. In total, 81,807 trainable scalars change,
including 78,324 in nonlinear prefixes. All frozen reference parameters and
unused pressure rows remain exact.

Artifacts include the three-step preflight and its audit, every full-fit model
and prediction, cached contexts, source snapshots, logs and the independently
checked feature-capacity comparison. They are retained under
`data/coronary-velocity-refinement-validation/` and backed up in the private
[velocity-refinement release](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-refinement-2026-10-26).
Physical units, timestamps, clinical accuracy, native response integration and
full-system acceptance remain unestablished.

The subsequent [fixed-budget continuation](coronary-velocity-continuation.md)
now runs 5,000 additional calls, reaching 24.190% worst regional error with
pressure unchanged. It adds exact optimizer checkpoints and a real 500-step
resume replay. Four regions still fail; validation and evaluation remain closed.
