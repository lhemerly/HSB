# Pressure initialization and synthetic coupling follow-up

The original [two-reservoir campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-coupling-plan.md)
remains failed: its 16³, 1452-step case could not initialize because the
archived channel and reservoir pressures differed by about 17.34 µPa, exceeding
the fixed 10 µPa interface tolerance. The f32 D3Q19 weights sum to
`1 + 1.4901161193847656e-8`; expressed in that case's pressure units, this
is 17.344 µPa. The independently calculated seed errors at both boundary nodes
are consistent with that offset and f32 seed rounding. This diagnoses the
initial mismatch, not later numerical behavior.

The [separately planned follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-initialization-followup-plan.md)
corrects `PressureChannelState::initialize` by placing its measured density
residual in the rest population. This keeps momentum and the reference-density
pressure gauge unchanged, while retaining f32 precision limits. Archived
`from_shifted` replays and the previously failed result are not altered.

The new initialization gives a maximum initial pressure discrepancy of
**2.04 nPa** and zero initial velocity over the five saved synthetic states.
Every case completes and passes the original per-step finite, pressure,
probe-transfer and mass checks. The following maxima are normalized by the
initial pressure difference and peak reference phase flow, respectively:

| Grid / steps over 0.2 s | Pressure error | Flow error | CPU elapsed |
| --- | ---: | ---: | ---: |
| 8³ / 91 | 0.2116% | 0.6274% | 0.082 s |
| 16³ / 363 | 0.04829% | 0.1442% | 1.20 s |
| 32³ / 1450 | 0.01194% | 0.03938% | 31.98 s |
| 16³ / 726 | 0.05331% | 0.1605% | 2.43 s |
| 16³ / 1452 | 0.05843% | 0.1825% | 4.83 s |

The joint grid-refinement and fine-grid accuracy gates pass. **The follow-up
campaign fails overall**: at fixed 16³ the normalized final pressure difference
between nominal and 2x steps is `5.0162e-5`, while 2x to 4x is `5.1188e-5`.
The latter is below the absolute 0.02 bound but exceeds the former, failing
the predeclared monotonic sensitivity criterion. The flow-sensitivity criterion
passes. These changes also alter lattice relaxation, so they are not a pure
temporal-order study. No tolerance or failed result was changed, and the cause
of the sensitivity trend remains unproven.

An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-initialization-followup-audit.json)
reproduces all five verdicts, reconstructs the saved endpoint masses, pressures,
and step ledgers, and recomputes the sensitivity failure. A matrix
eigendecomposition independently evaluates the frozen 64-mode reference at
all phase samples; its largest normalized pressure and flow differences from
the reference RK4 values are `1.29e-12` and `1.57e-12`. It verifies the same
finite-mode model rather than an independent physical experiment. The maximum
closed-system mass residual was `8.81e-17` relative to initial mass after the
recorded collision correction, and maximum pressure roundtrip was 1.97 µPa.
The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-initialization-followup.json)
preserves detailed checks, source and binary hashes, comparisons with the four
previously completed cases and resource measurements. Full raw fields and
histories are under `data/direct-flow-validation/pressure-reservoir-initialization-followup-v1`.

The initializer and transactional coupling tests pass on Rust 1.88 and 1.99;
Clippy with warnings denied passes for both affected crates on both toolchains.
The existing hardware Vulkan pressure-channel tests pass with the corrected
initializer. The new reservoir coupling is CPU-only, one-step staggered, and
has neither general interface convergence nor moving-wall support. This result
does not validate 3D/0D/1D coupling, patient anatomy, clinical use, or the
separate failed Beltrami pressure-refinement benchmark.
