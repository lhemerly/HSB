# Regional velocity feasibility with frozen features

The five failing training regions were fitted separately using the latest
Fourier model's frozen spatial features. **Even fitting only 0140/lad1 leaves
30.481% velocity relative L2 error**, above the unchanged 20% requirement.
The solve retains all 1,110 nonzero columns; the other 51 columns are exactly
zero on that region. Independent QR/SVD and exported-model audits agree.

This identifies a limitation of the current frozen feature space. Reweighting
regions or solving joint constraints on these same affine coefficients cannot
remove this region's numerical least-squares residual. The next model work
must change the nonlinear spatial features or their representation. This is a
training diagnostic, not a newly selected model or a scientific acceptance.

## Isolated diagnostic

The initializer is the [frozen residual-head selection](coronary-spatial-heads.md),
SHA-256 `4cc5c48360739fefd96631c3f7e28453fc829cd9aa8b521931c81fc402e6e0f7`.
The new `diagnose_coronary_velocity_feasibility.py` module changes only the
three velocity columns of its final affine coefficients. The entire original
base model, nonlinear features, geometry contexts and pressure coefficients
remain frozen. The selected shared model is not replaced.

For each failing training region, the weighted system contains its positive
volume nodes over all 18 training frames. Its squared residual norm equals
that region's existing velocity relative L2 error squared. The normalized
target subtracts both the frozen base field and initial affine velocity field.
Exactly zero design columns are removed; all remaining columns are scaled by
their Euclidean norms. QR followed by SVD solves coefficient increments at the
three predeclared cutoffs `1e-8`, `1e-10` and `1e-12`.

Every exported float32 model is evaluated over all three training geometries,
not just its fitted region. These single-region fits deliberately test a
necessary condition for joint feasibility. They are not a substitute for the
shared global-and-regional accuracy gates. Validation and reserved evaluation
are never loaded, and no candidate is selected.

## Results

All three cutoffs produce the same model bytes within each region.

| Training region | Initial velocity error | Regional numerical minimum | Rank / nonzero columns | Scaled condition | Export numerical gate over all cases |
| --- | ---: | ---: | ---: | ---: | --- |
| 0140 / lad1 | 34.127% | **30.481%** | 1,110 / 1,110 | 2,933 | Pass |
| 0139 / lca0 | 29.668% | 27.008% | 1,119 / 1,125 | 10,883 | Fail |
| 0139 / rca1 | 21.245% | 18.397% | 1,137 / 1,137 | 3,095 | Pass |
| 0139 / rca2 | 23.859% | 18.961% | 1,131 / 1,131 | 1,286 | Pass |
| 0139 / rca3 | 21.597% | 14.950% | 1,080 / 1,080 | 233,077 | Fail |

The full nonzero rank of 0140/lad1 matters: its residual is not caused by the
tested rank cutoffs. Relative normal-equation stationarity is `1.54e-15` or
less, and exported target-region error differs by less than `8.3e-10`.
These are floating-point numerical results, not an interval-arithmetic proof.
For 0139/lca0, six nonzero-column directions are numerically discarded; its
reported minimum is explicitly limited to the retained space.

Fitting the right-coronary regions individually can bring their target errors
below 20%, but severely damages other regions. All fifteen exported models
fail the complete training accuracy gate. The lca0 and rca3 families also fail
the unchanged float32 realization gate (`rtol=3e-5`, `atol=2e-5`) on other cases;
the largest normalized discrepancy is `5.20e-4`. These failures are preserved,
not treated as accepted models. Pressure coefficients remain exactly unchanged,
and maximum pressure-difference error stays at 4.391% for every export.

## Verification and artifacts

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-velocity-feasibility-checks.json) pins
**350 sources**, with all preceding 348 unchanged. Four commands pass:
syntax, 86 authored algebra/guard checks, the diagnostic fit, and an independent
audit. Fitting takes 34.50 seconds including interpreter startup; the audit
takes 42.02 seconds. No native, GPU or full-workspace rerun is claimed.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-velocity-feasibility-audit.json) independently
reconstructs geometry contexts and weighted systems, performs reversed-row
QR plus LAPACK `gelsd` solves, checks factor Gram matrices, verifies every frozen
coefficient and recomputes all metrics and acceptance decisions. It replays all
**45 case trajectories / 810 frames** exactly. Maximum difference between
independent weighted fitted predictions is `3.04e-14`. Independent float64
kernel contraction also records the large-export numerical errors rather than
hiding them.

`data/coronary-velocity-feasibility-validation/` preserves source snapshots,
contracts, all QR factors, singular values, coefficient increments, fifteen
exported models and predictions, successful command logs and analytic checks.
They are backed up in the private
[regional-feasibility release](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-feasibility-2026-10-26).

The latest shared model remains rejected. Physical-unit and timestamp
provenance, independent clinical accuracy, native response integration and
the complete cardiovascular system remain unfinished.

The subsequent [velocity-only nonlinear refinement](coronary-velocity-refinement.md)
now changes those features while keeping pressure exact. Its fixed endpoint
reaches 31.088% worst regional error; the same regional affine diagnostic over
the updated features reaches 28.731%. Both remain above the 20% requirement.
