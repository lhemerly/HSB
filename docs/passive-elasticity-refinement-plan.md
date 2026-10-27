# Non-affine static elasticity refinement plan

This plan is fixed before implementation and observation. The earlier affine
patch tests do not establish approximation behavior for non-affine fields.
Use a manufactured static solution on the unit cube with P1 tetrahedra,
E = 1e6 Pa, nu = 0.3, and `u = (k x², 0, 0)` with `k = 0.001 m⁻¹`.
Clamp all components on x = 0. With Lamé constants lambda and mu, the exact
stress is diagonal, `(2k(lambda+2mu)x, 2k lambda x, 2k lambda x)`. Use
body force density `(-2k(lambda+2mu), 0, 0)` N/m³ and exact global traction
`sigma n` on all other faces. Assemble the constant body force exactly as
nodal forces, and the linearly varying traction exactly with the consistent
triangle mass formula. Supply these integrated forces as nodal loads; the
existing constant-face-traction API is not treated as a linear-traction API.

Use conforming cubes with 2, 4, and 8 subdivisions per direction and six
tetrahedra per cube. Compare full-volume L2 displacement and stress against the
analytical fields using an independent integration calculation, with exact
integration of the resulting polynomial errors. Require monotonically
decreasing errors, each observed displacement order at least 1.5 and each
stress order at least 0.8, and finest relative L2 errors <= 0.05 for displacement
and <= 0.2 for stress. Independently reconstruct loads, cell fields, reactions,
free residual and net force, with residual and force-balance norms <= 1e-5 N.
Require nodal load and reaction discrepancies <= 1e-6 N, reported stress
discrepancy <= 1e-5 Pa, support displacement <= 1e-12 m, and independently
reconstructed maximum strain <= 0.05. All cases must finish within
120 s per execution and 2 GiB peak RSS, with no test tolerance changes after
results are observed. Capture fixture source, plan, material, mesh, solution,
load, constraints, iterations, wall time and hashes. Validate Rust 1.88 and
1.99 focused tests and lint; do not count this as FSI, anatomical validation,
clinical validation, or a resolution of the frozen 3D flow failure. Synthetic
data only, no upload.

The [MOOSE manufactured-solution guidance](https://cardinal.cels.anl.gov/python/mms.html)
explains why a spatial solution outside the finite-element approximation space
is useful for refinement verification. The solution and loads above are derived
for this experiment and must be checked independently of the implementation.
