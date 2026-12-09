# Matched spatial response comparison

The fixed 3,000-update comparison is complete. Multiscale geometry features
improve the training fit over a matched plain decoder, but **both models fail
the unchanged regional accuracy gate**. No validation or reserved evaluation
fields were opened. This remains a Python research prototype, without native
response inference or service integration.

## Frozen protocol

The [preflight contract](coronary-spatial-response.md) is unchanged. Both arms
start from exactly the same zero-residual decoder coefficients over the frozen
nonlinear-refinement model. They share decoder dimensions, raw geometry inputs,
geometry latents, seed, case schedule, ordinary global/regional loss and grouped
Adam learning rates. The Fourier arm supplies 60 sine/cosine channels; those
channels are zero in the plain control. Each arm has 84,516 trainable parameters
and 205,028 frozen base parameters.

Each update uses one complete 18-frame training trajectory. Reports occur every
250 updates, but only the predetermined final endpoints are eligible for
selection. No intermediate checkpoint is selected. There are three training
geometries, each with 2,048 sampled interior points. These results measure fit
to known fields, not accuracy on a new geometry or a complete volume.

The ordinary objective, 10% scale floor, input normalization and training gates
are unchanged. Every global and regional velocity relative L2 must be below
20%, and pressure-difference relative L2 below 30%, before a candidate can open
the existing validation case. The lower-scoring Fourier endpoint is retained
as a rejected diagnostic because neither endpoint passes that prerequisite.

## Results

| Training measurement | Frozen initializer | Plain residual | Fourier residual |
| --- | ---: | ---: | ---: |
| Ordinary objective | 0.0268991 | 0.0172457 | 0.0135365 |
| 0136 global velocity relative L2 | 16.203% | 13.880% | 12.668% |
| 0140 global velocity relative L2 | 15.046% | 13.279% | 12.465% |
| 0139 global velocity relative L2 | 11.242% | 9.777% | 8.877% |
| Worst regional velocity relative L2 | 40.740% | 37.036% | 34.375% |
| Maximum global/regional pressure-difference relative L2 | 13.217% | 7.982% | 5.275% |
| All training gates pass | No | No | No |

The Fourier endpoint lowers the ordinary objective by 21.51% relative to the
matched plain endpoint, and by 49.68% relative to the frozen initializer. All
three global gates and all pressure-difference gates pass, but five regional
velocity gates remain above 20%:

| Case / source-selected region | Fourier velocity relative L2 |
| --- | ---: |
| 0140 / lad1 | 34.375% |
| 0139 / lca0 | 30.094% |
| 0139 / rca1 | 21.731% |
| 0139 / rca2 | 23.862% |
| 0139 / rca3 | 21.134% |

Published region names identify the source selections; they are not newly
validated anatomical labels. Regions can overlap. The cohort's physical units
and timestamp provenance remain unverified, and none of these training results
establish clinical accuracy or intervention generalization.

## Independent verification and artifacts

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-fit-checks.json) pins the same
**343 source files** as the preflight, with no source changes. Four commands
pass: syntax, analytic checks, full training and independent audit. Training
takes 126.61 seconds and the independent audit 8.56 seconds on the recorded
four-thread CPU environment; these are workflow times, not inference latency.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-fit-audit.json) covers 59 spatial checks,
18 operator checks and **78 reported case trajectories**. It independently
recomputes geometry descriptors, frozen geometry stages, regional metrics,
losses and selection. Initial predictions exactly match the frozen initializer.
Both endpoints reload and replay exactly, their original base parameters stay
unchanged, and their response kernels match the independent serialized
interpreter. Separate float64 contraction differs by at most `1.61e-6` in
normalized output units. Validation and reserved evaluation remain closed.

The retained Fourier model SHA-256 is
`e4c672dd68827bafa7d4fdf82db9d1554c51ad519321e7611b5a389e86d884be`.
Models, initial coefficients, every reported prediction, cached geometry,
contracts, schedules, exact source snapshots and logs are under
`data/coronary-spatial-fit-validation/`, preserved in the private
[comparison release](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-fit-2026-10-26).
The two earlier smoke runs remain frozen in the preceding release.

## Remaining work

The comparison supports using multiscale geometry features in further
training-only spatial fitting and optimization work. It does not justify
relaxing the regional gates or selecting on validation fields. A passing
training candidate would still require validation, physical provenance,
full-volume native inference, intervention generalization and conservative
stateful coupling into the twin/API workflow. The complete specification remains
unfinished. No Rust, Cargo, hardware or full-system acceptance result is added
by this experiment.
