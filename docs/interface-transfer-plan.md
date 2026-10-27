# Conservative interface transfer: fixed verification plan

Implement an explicit, immutable reference-configuration transfer for a
caller-supplied collection of fluid sample points, each represented by three
structural vertex indices and barycentric weights. Structural displacements or
velocities map to the sample points using the same interpolation matrix `H`;
already-integrated forces acting on the structure map back using `Hᵀ`.
The interface does not compute fluid traction, quadrature, correspondence,
surface membership, normals, moving geometry or fluid motion.

Reject empty, excessive, nonfinite, extrapolated, duplicate-index, degenerate
and geometrically inconsistent mappings. Each point must reproduce its
reference coordinate within a caller-declared distance tolerance. Reject
nonfinite vectors, wrong lengths, and intermediate or accumulated overflow.
Do not mutate the map or input fields on failure. The caller supplies force
sign and SI units explicitly; no hidden action/reaction sign conversion occurs.

Verification before claiming success:

* On a nonmatching multi-triangle fixture, independently calculated weights
  must reproduce a general affine vector field and transfer arbitrary forces.
  Check total force, virtual work and moment about two origins within `1e-12`
  scaled absolute tolerance, for coincident geometries.
* Check virtual work for non-affine nodal displacements; perturbing or reversing
  a load must change its work predictably. For geometries separated by an
  allowed offset, work and resultant force still match, but moment mismatch is
  bounded by the sum of pointwise `distance * force magnitude`, plus rounding.
* Apply a one-point triangular quadrature load through the transfer to an
  actual tetrahedral mechanics solve and compare the resulting nodal forces,
  displacements, reactions and strain energy to the solver's independently
  assembled constant face traction. Require force and displacement agreement
  at `1e-12` absolute and energy agreement at `1e-12` relative.
* Reject wrong lengths, nonfinite fields, overflow, invalid weights and indices,
  degenerate triangles, and points exceeding the geometry tolerance.

Run focused Rust tests, formatting and strict Clippy on the supported Rust 1.88
toolchain and the installed default toolchain. This verifies the transfer
component and a static synthetic integration only; it does not establish
moving-interface volume accounting, full FSI, energy conservation over time,
anatomical surface correspondence, or clinical validity.
