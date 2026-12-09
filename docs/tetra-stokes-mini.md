# Tetrahedral MINI transient Stokes experiment

`Model::with_mini()` selects an experimental P1-plus-quartic-bubble velocity
and P1 pressure discretization for the bounded tetrahedral Stokes solver. The
bubble coefficients are condensed during the dense solve, recovered per cell,
and retained in the state for the next step's consistent mass terms. The
velocity sampler includes them; `velocity_m_s()` returns vertex values only.
Initialization sets bubbles to zero. Full exterior velocity boundary
conditions, one pressure gauge, CPU bounds and transactional behavior are the
same as in the [equal-order solver](tetra-stokes.md). The MINI element is a
known mixed Stokes construction; see the [3D formulation and implementation
study](https://www.informatica.vu.lt/journal/INFORMATICA/article/1321/text).
That literature does not validate this code or these inputs.

The predeclared comparison **passed its gates on the previously observed
synthetic manufactured case**. The earlier equal-order pressure-refinement
failure remains failed; its two-subdivision control replayed exactly.

| Subdivisions per axis | MINI velocity nodal L2 error | MINI pressure nodal L2 error | Equal-order pressure error |
| ---: | ---: | ---: | ---: |
| 2 | 2.863% | 37.56% | 46.44% |
| 3 | 1.115% | 14.53% | 48.01% |
| 4 | 0.815% | 8.868% | 36.75% |

The exact pressure gauge is retained. Weak nodal divergence, including bubble
contributions, was at most `3.13e-18 m³/s` in these first steps. This does not
mean pointwise or cellwise divergence vanishes: the reported MINI cell value is
a conservative analytical upper bound, not an attained maximum. The finest
bound was `0.112 s⁻¹`. The nodal errors do not measure interior bubble error.

An independent Python assembly retained all bubble unknowns instead of applying
static condensation. Its largest difference from the first-step solution was
`7.78e-15` across the three cases. A separate N=2 second-step audit included
the previously recovered bubbles and agreed within `9.89e-15`; its weak
nodal divergence was `1.50e-17 m³/s`. The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-stokes-mini-plan.md),
[audit](../../validation/tetra-stokes-mini-v3/audit.json),
[run manifest](../../validation/tetra-stokes-mini-v3/run.json) and
[verification](../../validation/tetra-stokes-mini-verification-v3/verification.json)
preserve the original gates, bounded processes and independent replay. Earlier
v1 and v2 runs remain available. Selected source snapshots are not a complete
build dependency closure.

This result uses the same observed unit-cube fixture and one physical timestep;
the second step checks discrete state handling rather than a continuous-time
accuracy gate. Dense LU remains limited to 192 vertices and is not interruptible
mid-solve. There is no convective inertia, traction or pressure outlet, moving
mesh, circulation coupling, GPU path, anatomical validation or clinical
acceptance. Do not interpret this case as general 3D flow validation.
