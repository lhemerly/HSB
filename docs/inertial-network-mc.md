# Monotonized-central network experiment

The experimental `SpatialScheme::MonotonizedCentral` selects component-wise
monotonized-central MUSCL slopes with the existing limited path's conservative
Rusanov fluxes and SSPRK2 time integration. Both coupled stages use the shared
network boundary mass flux. Reconstructed-state CFL checks, invalid-state
rejection and transactional advancement apply; the maximum allowed configured
CFL is 0.5. Its closed-checkpoint layout is distinct from both minmod and
MacCormack. MacCormack remains the default. Component-wise slope limiting is
not a proof of total-variation diminution or positivity for the nonlinear
system.

**The predeclared comparison failed its endpoint spatial-sensitivity gate.**
Normalized 128→256 and 256→512 endpoint-flow differences were 0.02559 and
0.00151 on the `1e-7 m³/s` scale; the fixed limit was 0.01 for each. The
midpoint differences, 0.00000379 and 0.000000539, passed. All individual
accuracy, refinement-trend, pressure, volume and interface-work checks passed.
The previously failed minmod and MacCormack comparisons remain unchanged; a
current 128-cell minmod replay reproduced the prior trajectory exactly.

| Cells | MC endpoint error | Minmod endpoint error | MacCormack endpoint error | MC midpoint error |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 0.02420 | 0.03557 | 0.02098 | 0.00000931 |
| 256 | 0.001646 | 0.02114 | 0.01214 | 0.00000553 |
| 512 | 0.001075 | 0.007962 | 0.004180 | 0.00000521 |

Errors are maximum normalized errors at the four fixed phases. The MC maximum
endpoint error occurs at 0.045 s for each grid, just before the approximately
0.0460 s wave transit. Improvement on two fine grids does not establish the
required sensitivity across all three grids. See the [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/inertial-network-mc-plan.md),
[campaign audit](../../validation/inertial-network-wavefront-mc-campaign-v2/audit.json),
[manifest](../../validation/inertial-network-wavefront-mc-campaign-v2/run.json)
and [verification](../../validation/inertial-network-wavefront-mc-verification-v2/verification.json).
The independent record reconciliation and repeated audit passed; the scientific
verdict is still failed. An earlier v1 campaign is retained; the v2 rerun after a lint-driven interface refactor reproduced all three case files byte-for-byte.

Tests cover smooth small-wave convergence, equilibrium, closed-network volume,
checkpoint identity and replay, cancellation rollback, CFL limits and energy
reconstruction. The comparison uses a single previously observed synthetic
fixture, a linearized reference and one network substep setting. It does not
independently re-integrate nonlinear vessel stages or recorded source work; the
selected source snapshot is not a full dependency closure. This is not evidence
of general nonlinear, anatomical or clinical accuracy or resolved 3D coupling.
