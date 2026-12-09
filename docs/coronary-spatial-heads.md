# Frozen-feature spatial residual head solve

Direct QR/SVD fits of the final residual-decoder layers are complete and
independently audited. They improve the ordinary training objective by 2.35%
for the plain arm and 1.41% for Fourier. **Every candidate still fails the
regional velocity gate.** The selected Fourier model has 34.127% worst regional
training velocity error; validation and reserved evaluation remain closed.

## Isolated affine fit

The initializer is the paired [full-batch spatial refinement](coronary-spatial-refinement.md).
The new `coronary_spatial_heads.py` module captures the exact float32 activations
entering each residual decoder's last affine layer. It reuses the existing
coefficient installation and QR/SVD routines, with an explicit bound for
128-wide residual features. The complete original base response and all
nonlinear residual features remain frozen.

There are 129 features per head, including bias, and nine response terms:
six inlet-flow terms and three outlet-pressure lags. The pressure design sums
over outlets before fitting. This gives **1,161 columns per output channel**
and **4,644 mutable coefficient scalars** per arm. The full response is the
unchanged base field plus the affine residual prediction.

Each velocity/pressure factor receives 110,592 weighted rows from three known
geometries, 18 frames and 2,048 sampled interior points. Streaming QR factors
`[design, target - fixed base - initial affine residual]` in float64. Column
scaling uses the existing `1e-6` relative floor. Minimum scaled-norm coefficient
increments are computed at the five predefined SVD cutoffs `1e-2` through
`1e-6`; the final coefficients are exported in float32.

The ordinary equal-case global/regional objective, original spatial weights,
normalization and acceptance gates are unchanged. Both initial models are also
candidates. Selection requires float32 numerical realization first, then all
training accuracy gates. With no accuracy-passing candidate, the lowest-score
numerically passing model is retained only as a rejected diagnostic.

## Results

| Training measurement | Plain initial | Best plain fit | Fourier initial | Best Fourier fit |
| --- | ---: | ---: | ---: | ---: |
| Ordinary objective | 0.0169664 | 0.0165684 | 0.0133003 | 0.0131125 |
| 0136 global velocity relative L2 | 13.799% | 13.676% | 12.605% | 12.559% |
| 0140 global velocity relative L2 | 13.234% | 13.079% | 12.412% | 12.337% |
| 0139 global velocity relative L2 | 9.713% | 9.578% | 8.803% | 8.734% |
| Worst regional velocity relative L2 | 37.001% | 36.877% | 34.143% | 34.127% |
| Maximum global/regional pressure-difference relative L2 | 7.568% | 6.114% | 5.146% | 4.391% |
| All training gates pass | No | No | No | No |

All twelve candidates pass the numerical realization gate. The best plain fit
uses cutoff `1e-4`; cutoffs `1e-4` through `1e-6` export identical models. Its
velocity and pressure ranks are both 1,122 of 1,161 columns. The selected
Fourier fit uses cutoff `1e-3`, retaining all 1,161 columns for both fields, with
scaled design condition numbers 493.18 and 688.02. All four Fourier cutoffs
from `1e-3` through `1e-6` export identical coefficients and predictions.

The selected model SHA-256 is
`4cc5c48360739fefd96631c3f7e28453fc829cd9aa8b521931c81fc402e6e0f7`.
Its five failing source-selected velocity regions are 0140/lad1 (34.127%) and
0139/lca0, rca1, rca2 and rca3 (29.668%, 21.245%, 23.859% and 21.597%). The
global gates and pressure-difference gates pass. These remain training results
on sampled known geometries, not complete-volume or unseen-patient accuracy.

## Independent verification

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-heads-checks.json) pins **348 sources**,
with all preceding 345 unchanged, and four successful commands. It records
169 affine-residual checks, 59 spatial checks and 18 operator checks. The new
checks cover both feature modes at small and full decoder widths, additive
base realization, coefficient roundtrips, rank-deficient weighted solves,
streaming partitions and invalid-input/split rejection.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-heads-audit.json) rebuilds
whole-case QR factors in reverse case/frame order using SciPy, then solves
with its `gelsd` driver. Maximum factor Gram discrepancy is below `1.22e-15`
relative to the recorded scale, and maximum independent coefficient difference
is `6.38e-11`. All **36 candidate case trajectories / 648 frames** replay
exactly. Independent geometry, frozen-prefix, kernel, regional-metric, objective
and selection checks pass.

Maximum normalized discrepancy between exported float32 fields and the full
float64 affine realization is `1.74e-6`, within the unchanged `rtol=3e-5`,
`atol=2e-5` gate. Separate float64 kernel contraction differs by at most
`1.73e-6`. Fitting takes 56.57 seconds and the audit 53.74 seconds on the recorded
four-thread CPU environment; these are workflow times, not inference latency.

Artifacts under `data/coronary-spatial-heads-validation/` include captured
features and base kernels, QR factors, every requested/exported coefficient
array, all candidate models and predictions, exact source snapshots and logs.
They are preserved in the private [affine-head release](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-heads-2026-10-26).

## Interpretation and next work

The Fourier result retains the full affine rank and is stable across the four
finer tested cutoffs. Further iteration of this unconstrained final-layer
least-squares problem therefore offers little benefit under the current
objective. This **does not prove** that the frozen features cannot satisfy all
regional gates: an average-error optimum can trade one region against another.

The subsequent [regional feasibility diagnostic](coronary-velocity-feasibility.md)
now tests that distinction. Even fitting 0140/lad1 alone retains 30.481% velocity
error, with all nonzero feature columns included. Its independently verified
numerical minimum shows that this frozen feature space cannot meet every
regional gate by adjusting only final coefficients. The next experiment needs
to change the nonlinear spatial representation. No validation or reserved
evaluation fields were opened, and no accepted model was produced.
