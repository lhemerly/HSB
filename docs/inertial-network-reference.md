# Linearized reference for the inertial network coupling

The fixed [comparison plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/inertial-network-reference-plan.md) checks the
inertial cavity and existing 0D/1D circulation against a separately coded
linearized vessel, chamber and dynamic-wall reference. The reference uses a
staggered pressure/flow discretization and RK4; it is an approximation to the
linearized equations, not an independent nonlinear vessel solve.

The reference passed its declared qualification checks. Its last
1024-to-2048-cell normalized port-flow difference was `4.68e-5` on the
`1e-7 m³/s` scale, and the 2048-cell half-timestep difference was `6.79e-11`.
Sampled fluid-storage drift remained below `1.03e-20 m³`. A separate scalar
derivative and storage check exercised the equations' indexing and signs.

All four coupled CPU runs met the fixed accuracy, conservation and refinement
gates. The maximum errors below cover both port flows and all four sampled
phases; pressure and wall displacement use 0.5 Pa and `1e-6 m` scales.

| Vessel cells | Pressure error | Port-flow error | Wall-displacement error |
| ---: | ---: | ---: | ---: |
| 16 | `2.99e-6` | `5.43e-4` | `6.20e-6` |
| 32 | `2.74e-6` | `4.48e-4` | `6.20e-6` |
| 64 | `2.71e-6` | `3.48e-4` | `6.20e-6` |
| 128 | `2.70e-6` | `3.40e-4` | `6.20e-6` |

The flow-error trend passes the fixed strictly decreasing gate, but its final
64-to-128 reduction, `7.92e-6`, is smaller than the reference's last spatial
difference. That difference is not a proven error bound, and the fine-grid
trend should not be treated as established physical convergence. The 16-cell
trajectory reproduced the prior saved 24-step result exactly after excluding
the newly recorded endpoint observations.

The first reference preflight overflowed because a wave-only timestep missed
the faster endpoint-resistance relaxation. After adding that stability bound,
the reference passed the unchanged qualification gates. The first production
audit then failed because its endpoint-law guard was stricter than the existing
characteristic solver's `1e-6 Pa` root tolerance. The corrected audit checks
that actual tolerance; both failures and their logs are retained. Four
deliberately corrupted reference or trajectory inputs were rejected.

The [verification record](../../validation/inertial-network-reference-verification-v2/verification.json)
binds the qualified reference, production histories, selected sources,
executable, process records and repeated audit. Selected sources are not the
full dependency closure. The audit reconstructs interface ledgers and compares
saved endpoint observations but does not independently re-integrate the
nonlinear vessel stages or the recorded stage-source work.

The 0.012 s horizon is shorter than the approximately 0.046 s one-way vessel
wave-travel time and the approximately 0.023 s midpoint travel time. This
comparison therefore does not validate a wave crossing the vessel. Longer
wavefront tests, nonlinear and anatomical accuracy, resolved 3D fluid motion,
complete network energy accounting and clinical validation remain open.
