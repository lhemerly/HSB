# Wall-patch balance diagnostic

The [local wall correction](pressure-oblique-wall-rest-balance.md) enforces
zero wall-related population change separately at every fluid cell. The
[halfway pressure-link candidate](pressure-oblique-halfway-link.md) retains
that correction and fails its coarse transverse gate. [Yin, Le and Zhang](https://doi.org/10.1103/PhysRevE.86.026701)
report that local wall-node conservation constraints can distort flow and
pressure; this motivates a different correction distribution, not a claim
that their moving-boundary results prove the cause here.

As a diagnostic, keep the halfway-link pressure rule, wall interpolation,
collision correction, geometry, initial conditions and precision unchanged.
Classify each interpolated wall link as lower or upper from its actual first
wall intersection. The two sets of wall-adjacent fluid cells must be nonempty
and disjoint. On each step compute the interpolation's population change
`d(x)` per cell. For each wall separately, subtract `sum(d)/N` from the rest
population of each of its `N` adjacent fluid cells. This has zero net mass
change per wall up to floating-point error and no immediate momentum change;
it moves numerical corrections across cells and is not a derived local
impermeability condition or physical mass flux. No global, per-port or
interior-volume source is hidden or subtracted from the conservation check.

Run N=8 1x and N=16 1x/2x/4x with the existing halfway candidate as the saved
local-correction control. Preserve the <=5% velocity, <=10% pressure and each
port flow, <=1% transverse, <=2% nonincreasing timestep differences, <=1e-8
mass residual without source subtraction, net wall and collision source,
<=1e-12 collision-balance and every-step finite positive population and
Mach <=0.15 checks. Require separate lower/upper net wall population changes
<=1e-12 per step. Also report the prior <=1e-12 per-cell wall-balance gate
without changing its definition: the patch diagnostic is expected to fail it
when local wall changes differ. Do not promote this method even if the other
gates pass; a separately specified physical conservation and wall-accuracy
contract and independent finer/aligned challenges would be required.

Independently rebuild the two wall classifications and the full-3D first and
terminal steps, wall correction, cap exchanges, ledgers and reference metrics.
Save all stopped states, logs and numerical evidence. Use one BLAS thread,
<=180 s and 2 GiB per case, <=20 MiB retained and >=8 MiB free workspace.
This is a reused synthetic diagnostic, not GPU, patient, anatomical or
clinical validation.
