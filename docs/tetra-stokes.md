# Experimental tetrahedral transient Stokes reference

The opt-in `tetra-stokes` feature adds a bounded CPU backward-Euler Stokes
solver on admitted tetrahedra. It uses continuous P1 velocity and pressure,
consistent element mass, a vector Laplacian, and a pressure-test stabilization
based on the elementwise P1 momentum residual. Each element uses the caller's
`stabilization_factor * h² / viscosity`, with `h` its longest edge. The solver
prescribes all exterior nodal velocities, requires a compatible net boundary
flux, pins one pressure vertex and solves the assembled system with row-scaled
dense LU. It rejects disconnected meshes, invalid inputs, excessive mesh size
and a failed algebraic residual. A trial retains a separate state until
committed; cancellation is checked around assembly and the solve, but cannot
interrupt the dense LU itself. The hard limit is 192 vertices and 100,000
cells. This is a research reference, not a scalable solver. Related work on
pressure stabilization for transient Stokes is described in [this analysis](https://www.sciencedirect.com/science/article/abs/pii/S0045782507003234);
it does not validate this implementation or the selected parameter.

**The fixed non-affine manufactured comparison failed its pressure-refinement
gate.** It uses one backward-Euler step on a unit cube with a known sinusoidal
velocity, linear pressure and body force. The pressure error increased from
N=2 to N=3 before decreasing at N=4; the plan required a strict decrease at
each grid. The finer error limits and velocity-refinement checks passed, but
they do not override that failure.

| Subdivisions per axis | Velocity relative nodal L2 error | Pressure relative nodal L2 error | Maximum cell divergence (s⁻¹) |
| ---: | ---: | ---: | ---: |
| 2 | 15.31% | 46.44% | 0.05248 |
| 3 | 14.64% | 48.01% | 0.04917 |
| 4 | 11.06% | 36.75% | 0.05276 |

The stabilized weak equation does not enforce zero divergence in each cell.
The pressure gauge is applied at the origin and errors use the prescribed
absolute gauge; no offset is removed after the run. An independent Python
assembly and dense solve matched all saved unknowns within `2.25e-14` absolute.
That checks the implementation against the same discrete formulation; it does
not establish the accuracy or stability of the formulation. The
[fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-stokes-plan.md), [audit](../../validation/tetra-stokes-manufactured-v2/audit.json),
[run record](../../validation/tetra-stokes-manufactured-v2/run.json), and
[verification](../../validation/tetra-stokes-manufactured-verification-v2/verification.json)
preserve the gates, source snapshots, bounded processes and failed scientific
verdict. The earlier v1 is also retained; v2 reproduces its numerical cases
after a lint-only refactor and added tests. Selected source snapshots do not
capture the complete build dependency closure.

An affine divergence-free transient with a linear pressure and matching body
force is reproduced in the test suite; it also checks changing the pressure
gauge, boundary-flux rejection, invalid input, cancellation and rollback.
Those checks are weaker than the failed non-affine comparison. The model has
no convective inertia, pressure or traction outlets, moving geometry,
circulation coupling, GPU implementation, anatomical validation or clinical
acceptance. A successful algebraic solve or committed trial does not certify
physical accuracy. The previously failed lattice pressure benchmarks remain
unchanged.
