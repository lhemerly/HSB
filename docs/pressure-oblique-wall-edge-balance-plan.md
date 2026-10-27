# One-hop wall correction and edge ledger

The [wall-patch diagnostic](pressure-oblique-wall-patch-balance.md) improves
errors but distributes correction over an entire wall. Test a fixed one-hop
alternative on the same four already observed synthetic cases. This is a
local numerical redistribution diagnostic, not a derived impermeable-wall or
finite-volume method.

For each wall separately, construct an undirected graph of its adjacent fluid
cells. Two cells share an edge exactly when their in-plane lattice coordinates
differ by one D3Q19 lattice direction. Every edge remains on its own wall;
require both graphs to be nonempty, connected, and disjoint. Let `d_i` be the
current interpolated-wall population change at cell `i`, and let `D` be the
largest degree on either wall. Define the directed numerical transfer
`F_ij = (d_i - d_j)/(D+1)` on each edge, with `F_ji = -F_ij`. Set the rest
population adjustment at cell `i` to `-d_i + sum_j F_ij`. This is a symmetric
one-hop averaging of the local correction, preserves each wall's aggregate
mass and immediately adds no momentum. It changes local density; its `F` is a
numerical bookkeeping flux, not the solver's physical lattice momentum flux.
Its graph uses only the explicitly tested static planar geometry, not a
general algorithm for complex anatomy.

Keep the [halfway pressure link](pressure-oblique-halfway-link-plan.md),
wall interpolation, collision correction and initial states unchanged. Run N=8
1x and N=16 1x/2x/4x. Keep the prior <=5% velocity, <=10% pressure and each
port flow, <=1% transverse, <=2% nonincreasing timestep differences, <=1e-8
unsubtracted mass residual and wall/collision source, <=1e-12 collision
balance and every-step finite positive population and Mach <=0.15 limits.
Keep the prior <=1e-12 cell-wall gate without alteration and report it
separately. Also report the maximum edge antisymmetry and per-cell residual
after accounting for the explicit edge transfers, each with a <=1e-12
numerical check, and total transfer magnitude. A residual that closes only
after including `F` is not a demonstration that `F` is physically correct.
The existing strict overall stage still fails if its cell-wall gate fails.
There is no promotion on this experiment, even if all numerical checks pass;
physical transport justification and separate independent challenges remain.

Rebuild graphs and first/final complete 3D updates independently, including
edge fluxes, wall and collision changes, cap ledgers and reference errors.
Recheck the saved patch-balance control and preserve stops, failures, selected
sources and logs. Use one BLAS thread, <=180 s and 2 GiB per case, <=20 MiB
retained and >=8 MiB free workspace. This is not GPU, anatomical, patient or
clinical validation.
