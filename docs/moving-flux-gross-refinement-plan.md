# Temporal refinement of the sign-resolved moving-scalar step

Before running a new fixture, refine the previously observed two-cell moving
mesh and constant physical face rates over the same one-second linear vertex
path. Use 1, 2, 4, 8, 16, 32, 64 and 128 equal substeps. Rebuild the geometric
ledger from each accepted endpoint, preserve ordered face/owner identities,
scale the same physical face rates by the substep duration, and carry the two
cell scalar concentrations forward. Initial concentrations are 1 and 2, and
all boundary inflow concentrations are 3. Check cumulative boundary amount,
cell volumes, gross CFL and the global scalar ledger. Failures remain visible.

Independently reconstruct face orientation and relative flux from the original
geometry, and solve the continuous two-cell upwind amount ODE with explicit RK4
at 16,384 and 32,768 equal steps. Recompute time-varying cell volumes from the
linear vertex paths, use the instantaneous sign for donors, and treat boundary
concentration as constant. Require reference refinement agreement <=1e-8 in each
concentration and independently check total amount plus boundary export <=1e-10.
This reference is an independent time integration of the same piecewise-constant
spatial model, not a general fluid-transport or anatomical reference.

Predeclared acceptance: all eight gross solver refinements complete; mass ledger
error <=1e-12 for each; final scalar is finite and nonnegative; the maximum
absolute final concentration error against the reference decreases on each of
the last three refinements (16,32,64,128), the last two refinement ratios are
at least 1.3, and 128-step error <=0.01. Save all runs, reference refinements,
source and binary hashes, resource use, and failures. Do not change thresholds
if the results fail. This benchmark does not claim general temporal order, exact
sign certification, moving fluid momentum, FSI, or clinical validation.
