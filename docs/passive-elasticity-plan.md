# Static small-strain tetrahedral elasticity: first verification plan

Fix this plan before implementation and numerical evaluation. Add an isolated
CPU research component for static, homogeneous isotropic linear elasticity on
the existing admitted SI tetrahedral mesh. This is a structural component test,
not moving-wall flow, FSI, active myocardium, nonlinear tissue mechanics, or a
clinical model. The original 3D flow pressure-refinement failure remains failed.

Use P1 displacement fields in the undeformed reference configuration. For
each tetrahedron compute `epsilon=(grad(u)+grad(u)^T)/2` and
`sigma=lambda*trace(epsilon)*I+2*mu*epsilon`, where `lambda` and `mu` follow
Young's modulus and Poisson ratio. The [FEniCS elasticity formulation](https://olddocs.fenicsproject.org/dolfin/dev/python/demos/elastodynamics/demo_elastodynamics.py.html)
states the same constitutive equations. Assemble the linear internal force
`sum_cells volume * sigma * grad(N_i)` matrix-free, using the geometry's
precomputed gradients. Inputs use metres, Pa, and nodal forces in N. Uniform
traction on explicitly selected reference boundary triangles is integrated as
`traction * area/3` at each vertex; it is a vector in global coordinates,
not an inferred pressure or fluid traction. Return nodal displacement, per-cell
small strain/stress, strain energy, constrained reactions and convergence
diagnostics. Loads, constraints, mesh and material remain immutable.

Solve free degrees of freedom with Jacobi-preconditioned conjugate gradients,
using exact elimination of prescribed displacement components. Reject invalid
or duplicate constraints/face loads, nonfinite data, nonpositive modulus,
Poisson ratio outside `(-1,0.49]`, and configurations whose fixed components
do not remove the six rigid modes in every disconnected mesh component. Reject
nonconvergence and nonfinite or nonpositive curvature rather than returning a
successful state. Require a caller-selected positive tolerance, iteration/work
limits and maximum admissible small strain <=0.05. Enforce cancellation and
bounded allocation/work before computation. This first P1 displacement element
may lock near incompressibility; no biological parameter calibration is claimed.

Use predeclared analytical tests on conforming tetrahedral unit cubes at two
resolutions, with E=1e6 Pa, nu=0.3, and uniform 1e3 Pa x-directed tensile
stress. Minimal component constraints remove rigid translation/rotation while
permitting Poisson contraction. Integrate analytical boundary traction using
outward reference normals. Require maximum nodal displacement error <=1e-9 m,
cell stress error <=1e-3 Pa, free residual <=1e-6 N, net force balance <=1e-6 N,
and strain energy agreement with `sigma²*volume/(2E)` within 1e-8 J. Verify
zero-load equilibrium and a separately prescribed affine shear field with
interior degrees of freedom; require displacement error <=1e-9 m and force
balance <=1e-6 N. Check exact handling of nonzero Dirichlet values and that
rigid rotations produce zero strain/stress within roundoff.

Test singular and partially constrained components, disconnected components,
duplicate and invalid boundaries, inconsistent/nonfinite inputs, strain-limit
rejection, cancellation and exhausted work. Enforce solver residual checks
using a fresh final operator application, not only a recursively updated CG
residual. Preserve failed checks. Independent analytical stress and energy
calculations must not use the new element operator. Verify with Rust 1.88 and
1.99, tests and focused Clippy; bound each command to 120 s and 2 GiB RSS.
Record source hashes, exact inputs, outcomes, timings and memory. No upload,
patient data, moving geometry or FSI is authorized by this experiment.
