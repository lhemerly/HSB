# Experimental tetrahedral lagged-convection step

`Model::with_mini().with_lagged_convection()` adds the term
`rho * (u_old · grad) u_new` to the bounded tetrahedral MINI momentum solve.
The previous field includes its element bubbles. Element polynomial integrals
are evaluated exactly; the nonsymmetric bubble block is condensed and
recovered, and the resulting state is committed transactionally. This is one
lagged-advection Oseen solve per step: it does not iterate the nonlinear
Navier–Stokes equations or guarantee energy stability. All exterior velocities
remain prescribed, and dense CPU limits remain unchanged.

**The fixed manufactured-flow comparison failed.** Nodal velocity error did
not decrease on every grid, and finest-grid pressure error exceeded the fixed
50% limit. An independently assembled uncondensed system using tetrahedral
quadrature agreed within `5.31e-14` absolute, including the recovered bubble
unknowns. A second-step audit included the previous bubbles and agreed within
`1.38e-14`. Both prior Stokes controls replayed exactly. Agreement with the
discrete equations does not establish their physical accuracy.

| Subdivisions per axis | Velocity nodal L2 error | Pressure nodal L2 error |
| ---: | ---: | ---: |
| 2 | approximately 0% | 374.97% |
| 3 | 14.80% | 311.72% |
| 4 | 9.98% | 226.77% |

The coarsest nodal velocity metric misses the interior pattern and should not
be interpreted as accurate flow. A separate post-hoc volume quadrature,
including the bubble field, found velocity errors of 53.18%, 33.20% and
20.49%, and pressure errors of 218.43%, 156.81% and 106.52%, respectively.
Eight- and twelve-point quadratures agreed within `9.02e-14` in the reported
metrics. These volume figures describe the saved cases and do not replace the
failed nodal gates. The finest volume L2 divergence was `0.112 s⁻¹`; weak
nodal divergence was much smaller and is not a claim of pointwise conservation.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-oseen-plan.md), [campaign audit](../../validation/tetra-oseen-v2/audit.json),
[manifest](../../validation/tetra-oseen-v2/run.json) and
[verification](../../validation/tetra-oseen-verification-v2/verification.json)
retain the original gates and failed verdict. The [volume diagnostic](../../validation/tetra-oseen-volume-v1/result.json)
and [verification](../../validation/tetra-oseen-volume-verification-v1/verification.json)
record the separate post-hoc analysis. The v2 campaign reproduces v1 outputs
byte-for-byte after a lint-only refactor. Selected source snapshots are not a
complete build dependency closure.

These results cover one synthetic, single-step, fully velocity-prescribed
fixture. Pressure/traction outlets, moving geometry, circulation coupling,
scalable or GPU execution, anatomical validity and clinical validation remain
open. The previous successful Stokes fixture and failed equal-order and lattice
pressure results are unchanged.
